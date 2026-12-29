//! Genotypes of many people at many loci, for matrix exports.
//!
//! A window is decoded once, however many batches its loci are split into, and its loci are divided
//! among the threads. Without that, a cohort of `n` people needs work of order `n` for each of the
//! `~ n` batches that its genotypes fill.

use rayon::prelude::*;
use warptile_core::{AlleleUid, CoreError, ModalitySlot, WINDOW_SIZE_BP, WindowId};

use crate::facts::allele_linear_locus;
use crate::model::LocusQuery;
use crate::query::QueryContext;
use crate::query_bits::Bits;
use crate::query_genotypes::{CohortColumns, GenotypeCell, StripeColumns};
use crate::query_phase::CellPhase;
use crate::query_stripe::{ScanRequest, StripeScan};

/// Fewest loci for which a thread gets its own cursors.
const MIN_SEGMENT: usize = 8;

/// Bounds on the number of windows open at once when a batch lies in few of them. One thread
/// decodes most of a window with many people, so the next ones are decoded beside it.
const MIN_WINDOWS_AHEAD: usize = 4;
const MAX_WINDOWS_AHEAD: usize = 16;

/// One stripe scan moves forward through one window with one modality precedence.
type ScanKey = (WindowId, [u8; 8]);

/// Genotypes of all columns at one allele, one bit per column. A column in none of
/// [`Self::hom_ref`], [`Self::het`], [`Self::hom_alt`] and [`Self::one_copy`] has no genotype with
/// a base; that includes `*/*`.
#[derive(Debug, Clone, Default)]
pub struct GenotypePlanes {
    /// Two called copies, none of the allele.
    pub hom_ref: Vec<u64>,
    /// Two called copies, one of the allele.
    pub het: Vec<u64>,
    /// Two copies of the allele.
    pub hom_alt: Vec<u64>,
    /// Columns with a phased genotype of two copies or a phased no-call.
    pub phased: Vec<u64>,
    /// Those of [`Self::het`] that write the allele first.
    pub allele_first: Vec<u64>,
    /// Columns with a single called copy; quality and filter are not filled in.
    pub one_copy: Vec<(u32, GenotypeCell)>,
    /// Whether somebody has a `*`.
    pub has_star: bool,
    /// Whether the calls of all carriers pass their filters.
    pub all_pass: bool,
}

impl GenotypePlanes {
    /// Planes of `columns` people without genotypes.
    #[must_use]
    pub fn empty(columns: usize) -> Self {
        let empty = || vec![0; columns.div_ceil(64)];
        Self {
            hom_ref: empty(),
            het: empty(),
            hom_alt: empty(),
            phased: empty(),
            allele_first: empty(),
            one_copy: Vec::new(),
            has_star: false,
            all_pass: true,
        }
    }

    /// Counts the single copy of `column` as a whole genotype: `alt` or not.
    pub fn set_haploid(&mut self, column: u32, alt: bool) {
        let plane = if alt {
            &mut self.hom_alt
        } else {
            &mut self.hom_ref
        };
        let word = usize::try_from(column / 64).ok();
        if let Some(word) = word.and_then(|w| plane.get_mut(w)) {
            *word |= 1 << (column % 64);
        }
    }

    fn clear(&mut self) {
        for plane in [
            &mut self.hom_ref,
            &mut self.het,
            &mut self.hom_alt,
            &mut self.phased,
            &mut self.allele_first,
        ] {
            plane.fill(0);
        }
        self.one_copy.clear();
        (self.has_star, self.all_pass) = (false, true);
    }

    /// Adds the genotypes at the position of `scan`.
    fn add(&mut self, scan: &StripeScan<'_>, columns: &StripeColumns, tmp: &mut Bits) {
        let (state, dose) = (&scan.state, &scan.dose);
        tmp.copy_from(&state.dip);
        if state.has_star {
            tmp.andnot(&state.star_two);
        }
        self.has_star |= state.star_ac > 0;
        let mut set = dose.one.clone();
        set.or(&dose.two);
        set.andnot(&dose.pass);
        self.all_pass &= !set.iter().any(|local| columns.column_of(local).is_some());
        if let Some(phase) = &scan.phase {
            phase.genotypes_with_phase(dose, &state.dip, &mut set);
            columns.spread(&set, &mut self.phased);
        }
        set.copy_from(tmp);
        set.and(&dose.two);
        columns.spread(&set, &mut self.hom_alt);
        tmp.andnot(&dose.two);
        set.copy_from(tmp);
        set.and(&dose.one);
        if !set.is_empty() {
            columns.spread(&set, &mut self.het);
            if let Some(phase) = &scan.phase {
                set.and(phase.first_carriers());
                columns.spread(&set, &mut self.allele_first);
            }
        }
        tmp.andnot(&dose.one);
        columns.spread(tmp, &mut self.hom_ref);
        if state.has_hap {
            let cells = state.hap.iter().filter_map(|local| {
                let column = columns.column_of(local)?;
                Some((column, cell_of(scan, local.0, 1)))
            });
            self.one_copy.extend(cells);
        }
    }
}

/// Decoded stripes of one window, before any locus.
struct OpenWindow<'a> {
    key: ScanKey,
    quality: bool,
    stripes: Vec<(StripeScan<'a>, &'a StripeColumns)>,
}

/// Reads genotypes at ascending loci, keeping the last window decoded between calls.
pub struct GenotypeScanner<'a> {
    ctx: QueryContext<'a>,
    columns: &'a CohortColumns,
    /// The last window read, and some after it.
    open: Vec<OpenWindow<'a>>,
    /// First locus of every window that will be read, in order.
    expected: Vec<LocusQuery>,
    /// Whether windows are opened with exact qualities.
    quality: bool,
}

/// Input index and query of a locus.
type IndexedLocus<'q> = (usize, &'q LocusQuery);

/// How to read a row: what it needs decoded, and how a stripe enters it.
struct RowKind<N, F> {
    quality: bool,
    new: N,
    fill: F,
}

impl<'a> GenotypeScanner<'a> {
    pub(crate) const fn new(ctx: QueryContext<'a>, columns: &'a CohortColumns) -> Self {
        Self {
            ctx,
            columns,
            open: Vec::new(),
            expected: Vec::new(),
            quality: false,
        }
    }

    /// Tells the loci that will be read, in their order, so that windows can be decoded ahead.
    #[must_use]
    pub fn expecting(mut self, loci: impl Iterator<Item = LocusQuery>) -> Self {
        for locus in loci {
            let last = self.expected.last();
            if last.is_none_or(|last| scan_key(last) != scan_key(&locus)) {
                self.expected.push(locus);
            }
        }
        self
    }

    /// Opens the windows of `groups` together with those expected after them, unless a batch has
    /// enough windows for all threads anyway.
    fn open_ahead(&mut self, groups: &[&[IndexedLocus<'_>]]) -> Result<(), CoreError> {
        let quality = self.quality;
        self.open.retain(|open| open.quality == quality);
        let threads = rayon::current_num_threads();
        let ahead = threads
            .clamp(MIN_WINDOWS_AHEAD, MAX_WINDOWS_AHEAD)
            .min(threads);
        let firsts = groups.iter().filter_map(|group| Some(group.first()?.1));
        let mut wanted: Vec<&LocusQuery> = firsts.collect();
        let is_open = |q: &&LocusQuery| self.open.iter().any(|open| open.key == scan_key(q));
        if wanted.len() >= ahead || wanted.iter().all(is_open) {
            return Ok(());
        }
        let last = wanted.last().map(|q| scan_key(q));
        let at = self.expected.iter().position(|q| Some(scan_key(q)) == last);
        let later = at.map_or(self.expected.len(), |at| at.saturating_add(1));
        wanted.extend(self.expected.iter().skip(later));
        wanted.truncate(ahead);
        wanted.retain(|q| !is_open(q));
        let (ctx, columns) = (self.ctx, self.columns);
        let opened = wanted.into_par_iter();
        let opened = opened.map(|first| open_window(ctx, first, columns, quality));
        let opened = opened.collect::<Result<Vec<_>, _>>()?;
        self.open.extend(opened);
        Ok(())
    }

    /// Resolves every column at each locus, returning one row of cells per locus. Each locus must
    /// name its allele.
    ///
    /// Memory is `loci.len() * columns.len()` cells, so callers batch large regions.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] for a locus whose allele is absent or anchored
    /// elsewhere, or `.wtl` storage and decoding errors.
    pub fn cells(&mut self, loci: &[LocusQuery]) -> Result<Vec<Vec<GenotypeCell>>, CoreError> {
        let len = self.columns.len();
        let kind = RowKind {
            quality: true,
            new: Vec::new,
            fill: |scan: &StripeScan<'_>, uid, columns: &StripeColumns, row: &mut Vec<_>| {
                fill_cells(scan, uid, columns, row);
            },
        };
        let start = |row: &mut Vec<GenotypeCell>| row.resize(len, GenotypeCell::default());
        self.scan(loci, &kind, start, |_, row| Ok(std::mem::take(row)))
    }

    /// Passes the genotypes at each locus to `make`, with the index of the locus, and returns what
    /// it makes of them. Only one row per thread is held in memory.
    ///
    /// # Errors
    /// As [`Self::cells`], or the first error of `make`.
    pub fn planes<T: Send>(
        &mut self,
        loci: &[LocusQuery],
        make: impl Fn(usize, &mut GenotypePlanes) -> Result<T, CoreError> + Sync,
    ) -> Result<Vec<T>, CoreError> {
        let len = self.columns.len();
        let kind = RowKind {
            quality: false,
            new: || (GenotypePlanes::empty(len), Bits::new(0)),
            fill: |scan: &StripeScan<'_>, _, columns: &StripeColumns, row: &mut (_, Bits)| {
                GenotypePlanes::add(&mut row.0, scan, columns, &mut row.1);
            },
        };
        self.scan(
            loci,
            &kind,
            |row| row.0.clear(),
            |i, row| make(i, &mut row.0),
        )
    }

    fn scan<R, T: Send>(
        &mut self,
        loci: &[LocusQuery],
        kind: &RowKind<
            impl Fn() -> R + Sync,
            impl Fn(&StripeScan<'_>, AlleleUid, &StripeColumns, &mut R) + Sync,
        >,
        start: impl Fn(&mut R) + Sync,
        make: impl Fn(usize, &mut R) -> Result<T, CoreError> + Sync,
    ) -> Result<Vec<T>, CoreError> {
        self.ctx.ensure_hydrated()?;
        let mut sorted = loci
            .iter()
            .enumerate()
            .map(|(index, query)| checked(query).map(|()| (index, query)))
            .collect::<Result<Vec<IndexedLocus<'_>>, _>>()?;
        sorted.sort_by_key(|&(_, q)| (scan_key(q), q.pos_0based));
        let groups: Vec<&[IndexedLocus<'_>]> = sorted
            .chunk_by(|a, b| scan_key(a.1) == scan_key(b.1))
            .collect();
        let share = rayon::current_num_threads().saturating_mul(2).max(1);
        let segment = loci.len().div_ceil(share).max(MIN_SEGMENT);
        // Batches may alternate between planes and cells.
        self.quality |= kind.quality;
        let quality = self.quality;
        self.open_ahead(&groups)?;
        let kept = std::mem::take(&mut self.open);
        let (ctx, columns) = (self.ctx, self.columns);
        let last = groups.len().saturating_sub(1);
        let scanned = groups
            .par_iter()
            .enumerate()
            .map(|(index, group)| {
                let Some(&(_, first)) = group.first() else {
                    return Ok((Vec::new(), None));
                };
                let opened;
                let is_kept = kept.iter().find(|open| open.key == scan_key(first));
                let window = if let Some(window) = is_kept {
                    window
                } else {
                    opened = open_window(ctx, first, columns, quality)?;
                    &opened
                };
                let rows = group
                    .par_chunks(segment)
                    .map(|part| scan_segment(window, part, kind, &start, &make))
                    .collect::<Result<Vec<_>, _>>()?;
                let keep = (index == last && is_kept.is_none()).then(|| OpenWindow {
                    key: window.key,
                    quality: window.quality,
                    stripes: window.stripes.clone(),
                });
                Ok((rows, keep))
            })
            .collect::<Result<Vec<_>, CoreError>>()?;
        let mut rows = Vec::with_capacity(loci.len());
        self.open = kept;
        for (part, keep) in scanned {
            rows.extend(part.into_iter().flatten());
            self.open.extend(keep);
        }
        // Loci ascend, so windows before the last one are not needed again.
        let newest = groups.last().and_then(|group| group.first());
        if let Some(newest) = newest.map(|(_, first)| scan_key(first)) {
            self.open.retain(|open| open.key.0 >= newest.0);
        }
        rows.sort_unstable_by_key(|&(index, _)| index);
        Ok(rows.into_iter().map(|(_, row)| row).collect())
    }
}

fn checked(query: &LocusQuery) -> Result<(), CoreError> {
    let locus = query.allele.as_ref().and_then(allele_linear_locus);
    if locus.is_some_and(|(c, p, _)| c == query.contig && p == query.pos_0based) {
        return Ok(());
    }
    Err(CoreError::InvalidAllele(format!(
        "genotype scan needs an allele anchored at {}:{}",
        query.contig.0, query.pos_0based
    )))
}

fn scan_key(query: &LocusQuery) -> ScanKey {
    (
        WindowId::from_linear_pos(query.contig, query.pos_0based).0,
        query.order().0.map(ModalitySlot::as_u8),
    )
}

/// Decodes the window of `locus` for the stripes of `columns`.
fn open_window<'a>(
    ctx: QueryContext<'a>,
    locus: &LocusQuery,
    columns: &'a CohortColumns,
    quality: bool,
) -> Result<OpenWindow<'a>, CoreError> {
    ctx.ensure_hydrated()?;
    let key = scan_key(locus);
    let start = u32::try_from(key.0.start_pos_0based()).unwrap_or(u32::MAX);
    let request = ScanRequest {
        contig: locus.contig,
        range: start..start.saturating_add(WINDOW_SIZE_BP),
        order: locus.order(),
        only: None,
        phase: true,
        positions: None,
    };
    let stripes: Vec<_> = ctx
        .stripes_in_window(key.0)
        .into_iter()
        .filter_map(|stripe| Some((stripe, columns.stripe(stripe)?)))
        .collect();
    let stripes = stripes
        .into_par_iter()
        .map(|(stripe, columns)| {
            let Some(mut scan) = StripeScan::load(ctx, key.0, stripe, &request)? else {
                return Ok(None);
            };
            if quality {
                scan.load_exact_quality()?;
            }
            Ok(Some((scan, columns)))
        })
        .collect::<Result<Vec<_>, CoreError>>()?;
    Ok(OpenWindow {
        key,
        quality,
        stripes: stripes.into_iter().flatten().collect(),
    })
}

/// Reads ascending loci of `window` with cursors of its own.
fn scan_segment<R, T>(
    window: &OpenWindow<'_>,
    loci: &[IndexedLocus<'_>],
    kind: &RowKind<impl Fn() -> R, impl Fn(&StripeScan<'_>, AlleleUid, &StripeColumns, &mut R)>,
    start: impl Fn(&mut R),
    make: impl Fn(usize, &mut R) -> Result<T, CoreError>,
) -> Result<Vec<(usize, T)>, CoreError> {
    let mut stripes = window.stripes.clone();
    let mut row = (kind.new)();
    let mut indices: Vec<u32> = Vec::new();
    let mut out = Vec::with_capacity(loci.len());
    for &(index, query) in loci {
        start(&mut row);
        let Some(uid) = query.allele else {
            continue;
        };
        for (scan, columns) in &mut stripes {
            indices.clear();
            let mut target = None;
            if let Some(view) = &scan.view {
                for (idx, allele) in view.alleles_at_pos(query.pos_0based)? {
                    indices.push(idx);
                    if allele.uid == uid {
                        target = Some(idx);
                    }
                }
            }
            scan.seek(query.pos_0based, &indices)?;
            scan.load_dose(target, &uid);
            scan.load_order(target, &uid);
            (kind.fill)(scan, uid, columns, &mut row);
        }
        out.push((index, make(index, &mut row)?));
    }
    Ok(out)
}

/// Genotype of a called subject, without quality and filter.
fn cell_of(scan: &StripeScan<'_>, local: u16, ploidy: u8) -> GenotypeCell {
    let dosage = scan.dose.dosage_of(local);
    let phase = scan.phase.as_ref();
    GenotypeCell {
        ploidy,
        star: scan.state.star_of(local),
        dosage,
        phase: phase.map_or_else(CellPhase::default, |p| p.cell(local, ploidy, dosage > 0)),
        ..GenotypeCell::default()
    }
}

/// Writes the genotypes at the scan's position into the columns of its stripe.
fn fill_cells(
    scan: &StripeScan<'_>,
    uid: AlleleUid,
    columns: &StripeColumns,
    row: &mut [GenotypeCell],
) {
    let state = &scan.state;
    let haploid = state
        .has_hap
        .then(|| state.hap.iter())
        .into_iter()
        .flatten();
    let called = state
        .dip
        .iter()
        .map(|l| (l, 2))
        .chain(haploid.map(|l| (l, 1)));
    let index_of = |local| usize::try_from(columns.column_of(local)?).ok();
    for (local, ploidy) in called {
        if let Some(cell) = index_of(local).and_then(|c| row.get_mut(c)) {
            *cell = cell_of(scan, local.0, ploidy);
        }
    }
    let no_calls = scan.phase.iter().flat_map(|p| p.phased_no_calls().iter());
    for local in no_calls {
        if let Some(cell) = index_of(local).and_then(|c| row.get_mut(c)) {
            cell.phase = CellPhase::default().with_phased(true);
        }
    }
    scan.stripe_locus(Some(uid))
        .for_each_call(state, |_, local, gq, pass| {
            if let Some(cell) = index_of(local).and_then(|c| row.get_mut(c))
                && cell.dosage > 0
            {
                cell.gq = gq;
                cell.pass = pass;
            }
        });
}
