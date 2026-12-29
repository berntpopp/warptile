//! Bit-sliced Harley-Seal CSA sparse upper-triangle LD matrix engine (`r`, `r^2`, `n_obs`) and
//! `TSV` / `COO` / Matrix Market (`MTX`) / `SciPy`-compatible `NumPy` (`NPZ`) exporters.

use std::collections::VecDeque;
use std::fmt::Write as _;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_few_in_order;
use warptile_codec::{harley_seal_and_popcnt, harley_seal_diploid_dot};
use warptile_core::{AlleleUid, ContigId, CoreError, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_blocks::vectorised;
use crate::analytics_loco_memory::half_of_free_memory;
use crate::analytics_prune::SITES_PER_WINDOW;
use crate::analytics_site_planes::{SiteLimits, SitePlan, SitePlanes};

/// Output format for `warptile ld --export-matrix`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum LdMatrixFormat {
    /// Tab-separated annotated upper-triangle pairs (`IDX_A ... R R2 N_OBS`).
    Tsv,
    /// Compact 0-based coordinate triplets (`ROW COL R R2 N_OBS`).
    Coo,
    /// Standard Matrix Market (`%%MatrixMarket matrix coordinate real symmetric`) 1-based format.
    Mtx,
    /// Uncompressed ZIP archive of `NumPy` `.npy` v1.0 arrays (`scipy.sparse.load_npz` compatible).
    Npz,
}

/// Configuration for sparse upper-triangle LD matrix computation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LdMatrixOptions {
    /// Minimum MAF and call-rate thresholds for included autosomal sites.
    pub limits: SiteLimits,
    /// Maximum physical distance (in base pairs) between paired variants.
    pub window_bp: u32,
    /// Minimum squared correlation `r^2` to emit a sparse entry (`0.0` emits all pairs in window).
    pub min_r2: f64,
    /// Whether to include unit diagonal `(i, i, 1.0)` entries in `MTX`/`NPZ` exports.
    pub include_diagonal: bool,
}

/// Metadata for one site indexed in [`LdMatrix`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LdMatrixSite {
    /// 0-based matrix row/column index.
    pub idx: u32,
    /// Contig identifier.
    pub contig: ContigId,
    /// 0-based genomic position.
    pub pos_0based: u32,
    /// Canonical allele identifier.
    pub uid: AlleleUid,
    /// Minor allele frequency in the analyzed cohort.
    pub maf: f64,
    /// Call rate in the analyzed cohort.
    pub call_rate: f64,
}

/// One sparse upper-triangle LD entry (`idx_a < idx_b`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LdMatrixEntry {
    /// 0-based matrix index of the first (left) variant.
    pub idx_a: u32,
    /// 0-based matrix index of the second (right) variant.
    pub idx_b: u32,
    /// Signed unphased diploid Pearson correlation `r` in `[-1.0, 1.0]`.
    pub r: f64,
    /// Squared correlation `r^2` in `[0.0, 1.0]`.
    pub r2: f64,
    /// Number of jointly called samples contributing to this pair.
    pub n_obs: u32,
}

/// Sparse upper-triangle LD correlation matrix over autosomal variants.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LdMatrix {
    /// Ordered variants corresponding to matrix indices `0..sites.len()`.
    pub sites: Vec<LdMatrixSite>,
    /// Upper-triangle sparse correlation entries (`idx_a < idx_b`), sorted by `(idx_a, idx_b)`.
    pub entries: Vec<LdMatrixEntry>,
    /// Total samples in the `SitePlan`.
    pub n_samples: u32,
}

/// Compact bit-sliced diploid representation of one site for exact `r` and `r^2`.
#[derive(Debug, Clone)]
struct LdSite {
    idx: u32,
    pos: u32,
    pairs: Vec<[u64; 2]>,
    missing: Vec<u64>,
    without: i64,
    people: i64,
    sum_x: i64,
    sum_xx: i64,
}

impl LdSite {
    fn from_planes(idx: u32, pos: u32, site: &SitePlanes) -> Self {
        let [het, two, missing] = site.split();
        let [ones, twos, without] = site.counts.map(i64::from);
        let people = i64::from(site.called);
        let hom = people.saturating_sub(ones);
        let mut left = people.saturating_add(without);
        let pairs = het
            .iter()
            .zip(two)
            .zip(missing)
            .map(|((h, t), m)| {
                let used = u32::try_from(left.clamp(0, 64)).unwrap_or(0);
                left = left.saturating_sub(64);
                let mask = u64::MAX.checked_shr(64 - used).unwrap_or(0);
                [mask & !h & !m, *t]
            })
            .collect();
        let missing = if without != 0 {
            missing.to_vec()
        } else {
            Vec::new()
        };
        let sum_x = twos.saturating_mul(2).saturating_sub(hom);
        Self {
            idx,
            pos,
            pairs,
            missing,
            without,
            people,
            sum_x,
            sum_xx: hom,
        }
    }

    fn sums_with(&self, other: &Self) -> (i64, i64, i64) {
        if other.missing.is_empty() {
            return (self.people, self.sum_x, self.sum_xx);
        }
        let (mut hom, mut two) = (0_u64, 0_u64);
        for (&[h, t], &m) in self.pairs.iter().zip(&other.missing) {
            hom = hom.wrapping_add(u64::from((h & m).count_ones()));
            two = two.wrapping_add(u64::from((t & m).count_ones()));
        }
        let both = harley_seal_and_popcnt(&self.missing, &other.missing);
        let [hom, two, both] = [hom, two, both].map(|n| i64::try_from(n).unwrap_or(i64::MAX));
        let dx = two.saturating_mul(2).saturating_sub(hom);
        (
            self.people
                .saturating_sub(other.without.saturating_sub(both)),
            self.sum_x.saturating_sub(dx),
            self.sum_xx.saturating_sub(hom),
        )
    }

    /// Computes exact `(r, r2, n_obs)` with `other` using Harley-Seal CSA diploid dot product.
    fn correlate(&self, other: &Self) -> Option<(f64, f64, u32)> {
        let (both, unlike) = harley_seal_diploid_dot(&self.pairs, &other.pairs);
        let xy = i128::from(both) - 2_i128 * i128::from(unlike);
        let (n_a, sum_a, sq_a) = self.sums_with(other);
        let (_n_b, sum_b, sq_b) = other.sums_with(self);
        if n_a <= 1 {
            return None;
        }
        let n = i128::from(n_a);
        let va = n * i128::from(sq_a) - i128::from(sum_a) * i128::from(sum_a);
        let vb = n * i128::from(sq_b) - i128::from(sum_b) * i128::from(sum_b);
        if va <= 0 || vb <= 0 {
            return None;
        }
        let cov = n * xy - i128::from(sum_a) * i128::from(sum_b);
        let cov_f = i128_to_f64(cov);
        let denom = (i128_to_f64(va) * i128_to_f64(vb)).sqrt();
        if !denom.is_finite() || denom <= 0.0 {
            return None;
        }
        let r = (cov_f / denom).clamp(-1.0, 1.0);
        let r2 = (r * r).clamp(0.0, 1.0);
        let n_obs = u32::try_from(n_a).unwrap_or(u32::MAX);
        Some((r, r2, n_obs))
    }
}

fn i128_to_f64(v: i128) -> f64 {
    let neg = v < 0;
    let abs = v.unsigned_abs();
    let hi = u64::try_from(abs >> 64).unwrap_or(u64::MAX);
    let lo = u64::try_from(abs & u128::from(u64::MAX)).unwrap_or(u64::MAX);
    let mag = u64_to_f64(hi) * 18_446_744_073_709_551_616.0 + u64_to_f64(lo);
    if neg { -mag } else { mag }
}

/// Computes the sparse upper-triangle LD correlation matrix over autosomal sites in `plan`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on invalid options or propagates `.wtl` storage/decoding errors.
#[expect(
    clippy::too_many_lines,
    reason = "sliding-window per-contig LD matrix accumulation with Rayon dispatch"
)]
pub(crate) fn compute_ld_matrix(
    engine: &WarptileEngine,
    plan: &SitePlan,
    options: &LdMatrixOptions,
) -> Result<LdMatrix, CoreError> {
    if !(0.0..=1.0).contains(&options.min_r2) {
        return Err(CoreError::Codec(
            "LD matrix min_r2 must be within [0.0, 1.0]".to_owned(),
        ));
    }
    let windows = crate::analytics_site_planes::common_windows(engine, plan)?;
    let people = plan.subjects().len();
    let n_samples = u32::try_from(people).unwrap_or(u32::MAX);
    if windows.is_empty() || people <= 1 {
        return Ok(LdMatrix {
            sites: Vec::new(),
            entries: Vec::new(),
            n_samples,
        });
    }

    let groups: Vec<&[WindowId]> = windows.chunk_by(|a, b| a.contig == b.contig).collect();
    let memory = half_of_free_memory();
    let ahead = plan.windows_ahead(memory / 4, SITES_PER_WINDOW).max(1);
    let people_f = f64::from(n_samples).max(1.0);

    let mut out = LdMatrix {
        sites: Vec::new(),
        entries: Vec::new(),
        n_samples,
    };

    for cw in groups {
        let Some(contig) = cw.first().map(|w| w.contig) else {
            continue;
        };
        let mut active: VecDeque<LdSite> = VecDeque::new();
        map_few_in_order(
            cw,
            ahead,
            |&w| {
                crate::analytics_site_planes::common_sites(engine, plan, w, |site| {
                    let planes = SitePlanes::within(options.limits, site, people)?;
                    Some((site.pos, site.uid?, planes))
                })
            },
            |loaded| {
                for (pos, uid, planes) in loaded {
                    let idx =
                        u32::try_from(out.sites.len()).map_err(|_| CoreError::IntegerOverflow {
                            context: "LD matrix site index",
                        })?;
                    let maf = planes.frequency.min(1.0 - planes.frequency);
                    let call_rate = f64::from(planes.called) / people_f;
                    out.sites.push(LdMatrixSite {
                        idx,
                        contig,
                        pos_0based: pos,
                        uid,
                        maf,
                        call_rate,
                    });
                    let cur = LdSite::from_planes(idx, pos, &planes);
                    while let Some(front) = active.front() {
                        if pos.saturating_sub(front.pos) > options.window_bp {
                            let _ = active.pop_front();
                        } else {
                            break;
                        }
                    }
                    let slice = active.make_contiguous();
                    let min_r2 = options.min_r2;
                    let found: Vec<LdMatrixEntry> = if slice.len() >= 128 {
                        slice
                            .par_iter()
                            .filter_map(|prev| {
                                vectorised(|| {
                                    let (r, r2, n_obs) = prev.correlate(&cur)?;
                                    (r2 >= min_r2).then_some(LdMatrixEntry {
                                        idx_a: prev.idx,
                                        idx_b: cur.idx,
                                        r,
                                        r2,
                                        n_obs,
                                    })
                                })
                            })
                            .collect()
                    } else {
                        vectorised(|| {
                            slice
                                .iter()
                                .filter_map(|prev| {
                                    let (r, r2, n_obs) = prev.correlate(&cur)?;
                                    (r2 >= min_r2).then_some(LdMatrixEntry {
                                        idx_a: prev.idx,
                                        idx_b: cur.idx,
                                        r,
                                        r2,
                                        n_obs,
                                    })
                                })
                                .collect()
                        })
                    };
                    out.entries.extend(found);
                    active.push_back(cur);
                }
                Ok(())
            },
        )?;
    }

    out.entries.sort_unstable_by_key(|e| (e.idx_a, e.idx_b));
    Ok(out)
}

/// Formats an [`LdMatrix`] as an annotated sparse upper-triangle `TSV` table.
///
/// `labels` maps each `idx` in `0..matrix.sites.len()` to `"CHROM\tPOS\tREF\tALT"`.
#[must_use]
pub fn format_ld_matrix_tsv(matrix: &LdMatrix, labels: &[String]) -> String {
    let mut out = String::from(
        "IDX_A\tCHROM_A\tPOS_A\tREF_A\tALT_A\tIDX_B\tCHROM_B\tPOS_B\tREF_B\tALT_B\tR\tR2\tN_OBS\n",
    );
    for e in &matrix.entries {
        let la = labels
            .get(usize::try_from(e.idx_a).unwrap_or(usize::MAX))
            .map_or(".\t0\t.\t.", String::as_str);
        let lb = labels
            .get(usize::try_from(e.idx_b).unwrap_or(usize::MAX))
            .map_or(".\t0\t.\t.", String::as_str);
        let _ = writeln!(
            out,
            "{}\t{la}\t{}\t{lb}\t{:.6}\t{:.6}\t{}",
            e.idx_a, e.idx_b, e.r, e.r2, e.n_obs
        );
    }
    out
}

/// Formats an [`LdMatrix`] as a compact 0-based `COO` text table (`ROW\tCOL\tR\tR2\tN_OBS`).
#[must_use]
pub fn format_ld_matrix_coo(matrix: &LdMatrix) -> String {
    let mut out = format!(
        "#sites={}\tsamples={}\tentries={}\nROW\tCOL\tR\tR2\tN_OBS\n",
        matrix.sites.len(),
        matrix.n_samples,
        matrix.entries.len()
    );
    for e in &matrix.entries {
        let _ = writeln!(
            out,
            "{}\t{}\t{:.6}\t{:.6}\t{}",
            e.idx_a, e.idx_b, e.r, e.r2, e.n_obs
        );
    }
    out
}

/// Formats an [`LdMatrix`] in standard Matrix Market symmetric coordinate format (`MTX`, 1-based).
///
/// Entries are emitted in the lower triangle `(idx_b + 1, idx_a + 1, r)` per the Matrix Market
/// symmetric specification (plus `(i + 1, i + 1, 1.0)` when `include_diagonal` is `true`).
#[must_use]
pub fn format_ld_matrix_mtx(matrix: &LdMatrix, include_diagonal: bool) -> String {
    let n = matrix.sites.len();
    let nnz = matrix
        .entries
        .len()
        .saturating_add(if include_diagonal { n } else { 0 });
    let mut out = format!(
        "%%MatrixMarket matrix coordinate real symmetric\n\
         % Warptile sparse diploid LD correlation matrix (samples={})\n\
         {n} {n} {nnz}\n",
        matrix.n_samples
    );
    if include_diagonal {
        for i in 1..=n {
            let _ = writeln!(out, "{i} {i} 1.000000");
        }
    }
    for e in &matrix.entries {
        let row = u64::from(e.idx_b).saturating_add(1);
        let col = u64::from(e.idx_a).saturating_add(1);
        let _ = writeln!(out, "{row} {col} {:.6}", e.r);
    }
    out
}

/// Encodes an [`LdMatrix`] into an uncompressed `.npz` archive (ZIP store + `NumPy` `.npy` v1.0
/// arrays: `format.npy`, `shape.npy`, `row.npy`, `col.npy`, `data.npy`, `r2.npy`, `n_obs.npy`)
/// directly loadable by `scipy.sparse.load_npz` and `numpy.load`.
///
/// # Errors
/// Returns [`CoreError::IntegerOverflow`] if array dimensions exceed 32-bit ZIP/COO bounds.
pub fn encode_ld_matrix_npz(
    matrix: &LdMatrix,
    include_diagonal: bool,
) -> Result<Vec<u8>, CoreError> {
    let n = i64::try_from(matrix.sites.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "NPZ matrix dimension",
    })?;
    let extra = if include_diagonal {
        matrix.sites.len()
    } else {
        0
    };
    let cap = matrix.entries.len().saturating_add(extra);
    let mut rows: Vec<i32> = Vec::with_capacity(cap);
    let mut cols: Vec<i32> = Vec::with_capacity(cap);
    let mut data: Vec<f64> = Vec::with_capacity(cap);
    let mut r2s: Vec<f64> = Vec::with_capacity(cap);
    let mut n_obs: Vec<u32> = Vec::with_capacity(cap);

    if include_diagonal {
        for i in 0..matrix.sites.len() {
            let idx = i32::try_from(i).map_err(|_| CoreError::IntegerOverflow {
                context: "NPZ diagonal index",
            })?;
            rows.push(idx);
            cols.push(idx);
            data.push(1.0);
            r2s.push(1.0);
            n_obs.push(matrix.n_samples);
        }
    }
    for e in &matrix.entries {
        let ra = i32::try_from(e.idx_a).map_err(|_| CoreError::IntegerOverflow {
            context: "NPZ row index",
        })?;
        let cb = i32::try_from(e.idx_b).map_err(|_| CoreError::IntegerOverflow {
            context: "NPZ col index",
        })?;
        rows.push(ra);
        cols.push(cb);
        data.push(e.r);
        r2s.push(e.r2);
        n_obs.push(e.n_obs);
    }

    let npy_format = make_npy("|S3", "()", b"coo");
    let mut shape_bytes = Vec::with_capacity(16);
    shape_bytes.extend_from_slice(&n.to_le_bytes());
    shape_bytes.extend_from_slice(&n.to_le_bytes());
    let npy_shape = make_npy("<i8", "(2,)", &shape_bytes);

    let shape_1d = format!("({},)", rows.len());
    let row_bytes: Vec<u8> = rows.iter().flat_map(|v| v.to_le_bytes()).collect();
    let col_bytes: Vec<u8> = cols.iter().flat_map(|v| v.to_le_bytes()).collect();
    let data_bytes: Vec<u8> = data.iter().flat_map(|v| v.to_le_bytes()).collect();
    let r2_bytes: Vec<u8> = r2s.iter().flat_map(|v| v.to_le_bytes()).collect();
    let obs_bytes: Vec<u8> = n_obs.iter().flat_map(|v| v.to_le_bytes()).collect();

    let files: [(&str, Vec<u8>); 7] = [
        ("format.npy", npy_format),
        ("shape.npy", npy_shape),
        ("row.npy", make_npy("<i4", &shape_1d, &row_bytes)),
        ("col.npy", make_npy("<i4", &shape_1d, &col_bytes)),
        ("data.npy", make_npy("<f8", &shape_1d, &data_bytes)),
        ("r2.npy", make_npy("<f8", &shape_1d, &r2_bytes)),
        ("n_obs.npy", make_npy("<u4", &shape_1d, &obs_bytes)),
    ];
    build_stored_zip(&files)
}

/// Encodes one `NumPy` `.npy` v1.0 array buffer (64-byte aligned header).
fn make_npy(descr: &str, shape: &str, payload: &[u8]) -> Vec<u8> {
    let mut header = format!("{{'descr': '{descr}', 'fortran_order': False, 'shape': {shape}, }}");
    // Total header prefix = 10 bytes (`\x93NUMPY\x01\x00` + u16 header_len) + header + `\n`.
    let rem = (10 + header.len() + 1) % 64;
    if rem != 0 {
        for _ in 0..(64 - rem) {
            header.push(' ');
        }
    }
    header.push('\n');
    let hlen = u16::try_from(header.len()).unwrap_or(u16::MAX);
    let mut out = Vec::with_capacity(10 + header.len() + payload.len());
    out.extend_from_slice(b"\x93NUMPY\x01\x00");
    out.extend_from_slice(&hlen.to_le_bytes());
    out.extend_from_slice(header.as_bytes());
    out.extend_from_slice(payload);
    out
}

/// Packages named byte slices into a standard uncompressed (method 0 = STORE) ZIP archive.
fn build_stored_zip(entries: &[(&str, Vec<u8>)]) -> Result<Vec<u8>, CoreError> {
    let mut archive = Vec::new();
    let mut central = Vec::new();
    for (name, data) in entries {
        let offset = u32::try_from(archive.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "NPZ ZIP offset",
        })?;
        let size = u32::try_from(data.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "NPZ ZIP entry size",
        })?;
        let name_len = u16::try_from(name.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "NPZ entry name length",
        })?;
        let crc = crc32fast::hash(data);
        // Local file header
        archive.extend_from_slice(&0x0403_4B50_u32.to_le_bytes());
        archive.extend_from_slice(&20_u16.to_le_bytes()); // version needed
        archive.extend_from_slice(&0_u16.to_le_bytes()); // flags
        archive.extend_from_slice(&0_u16.to_le_bytes()); // method = STORE
        archive.extend_from_slice(&0_u16.to_le_bytes()); // mod time
        archive.extend_from_slice(&0_u16.to_le_bytes()); // mod date
        archive.extend_from_slice(&crc.to_le_bytes());
        archive.extend_from_slice(&size.to_le_bytes());
        archive.extend_from_slice(&size.to_le_bytes());
        archive.extend_from_slice(&name_len.to_le_bytes());
        archive.extend_from_slice(&0_u16.to_le_bytes()); // extra len
        archive.extend_from_slice(name.as_bytes());
        archive.extend_from_slice(data);

        // Central directory header
        central.extend_from_slice(&0x0201_4B50_u32.to_le_bytes());
        central.extend_from_slice(&20_u16.to_le_bytes()); // version made by
        central.extend_from_slice(&20_u16.to_le_bytes()); // version needed
        central.extend_from_slice(&0_u16.to_le_bytes()); // flags
        central.extend_from_slice(&0_u16.to_le_bytes()); // method = STORE
        central.extend_from_slice(&0_u16.to_le_bytes()); // mod time
        central.extend_from_slice(&0_u16.to_le_bytes()); // mod date
        central.extend_from_slice(&crc.to_le_bytes());
        central.extend_from_slice(&size.to_le_bytes());
        central.extend_from_slice(&size.to_le_bytes());
        central.extend_from_slice(&name_len.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes()); // extra len
        central.extend_from_slice(&0_u16.to_le_bytes()); // comment len
        central.extend_from_slice(&0_u16.to_le_bytes()); // disk start
        central.extend_from_slice(&0_u16.to_le_bytes()); // internal attr
        central.extend_from_slice(&0_u32.to_le_bytes()); // external attr
        central.extend_from_slice(&offset.to_le_bytes());
        central.extend_from_slice(name.as_bytes());
    }
    let cd_offset = u32::try_from(archive.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "NPZ central dir offset",
    })?;
    let cd_size = u32::try_from(central.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "NPZ central dir size",
    })?;
    let count = u16::try_from(entries.len()).unwrap_or(u16::MAX);
    archive.extend_from_slice(&central);
    // End of central directory record
    archive.extend_from_slice(&0x0605_4B50_u32.to_le_bytes());
    archive.extend_from_slice(&0_u16.to_le_bytes());
    archive.extend_from_slice(&0_u16.to_le_bytes());
    archive.extend_from_slice(&count.to_le_bytes());
    archive.extend_from_slice(&count.to_le_bytes());
    archive.extend_from_slice(&cd_size.to_le_bytes());
    archive.extend_from_slice(&cd_offset.to_le_bytes());
    archive.extend_from_slice(&0_u16.to_le_bytes());
    Ok(archive)
}
