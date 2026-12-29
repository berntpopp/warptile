//! Spec-exact upstream VG / `GBWTGraph` `.gbz` binary encoder (versions `1..=4`) for round-trip
//! testing and interoperability verification of `warptile_io::decode_vg_gbz`.

use std::collections::BTreeMap;

use warptile_core::CoreError;
use warptile_io::{
    GbzGraph, VG_GBWT_MAGIC_U32, VG_GBZ_MAGIC_U32, VG_GRAPH_MAGIC_U32, VG_META_MAGIC_U32,
};

/// Simple-SDS little-endian 64-bit element writer.
struct SdsWriter {
    buf: Vec<u8>,
}

impl SdsWriter {
    fn new() -> Self {
        Self {
            buf: Vec::with_capacity(1024),
        }
    }

    fn write_u32(&mut self, v: u32) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }

    fn write_u64(&mut self, v: u64) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }

    fn write_u64_vec(&mut self, items: &[u64]) {
        self.write_u64(u64::try_from(items.len()).unwrap_or(0));
        for &x in items {
            self.write_u64(x);
        }
    }

    fn write_byte_vec(&mut self, bytes: &[u8]) {
        self.write_u64(u64::try_from(bytes.len()).unwrap_or(0));
        self.buf.extend_from_slice(bytes);
        let pad = (8 - (bytes.len() % 8)) % 8;
        self.buf.resize(self.buf.len().saturating_add(pad), 0);
    }

    fn write_raw_vector(&mut self, bit_len: u64, words: &[u64]) {
        self.write_u64(bit_len);
        self.write_u64_vec(words);
    }

    fn write_int_vector(&mut self, values: &[u64], width: u32) {
        let width = width.clamp(1, 64);
        let len = u64::try_from(values.len()).unwrap_or(0);
        let bit_len = len.saturating_mul(u64::from(width));
        let word_ct = usize::try_from(bit_len.div_ceil(64)).unwrap_or(0);
        let mut words = vec![0_u64; word_ct];
        let mask = if width >= 64 {
            u64::MAX
        } else {
            (1_u64 << width) - 1
        };
        for (i, &val) in values.iter().enumerate() {
            let bit_off = u64::try_from(i)
                .unwrap_or(0)
                .saturating_mul(u64::from(width));
            let w_idx = usize::try_from(bit_off / 64).unwrap_or(0);
            let shift = u32::try_from(bit_off % 64).unwrap_or(0);
            let v = val & mask;
            if let Some(w) = words.get_mut(w_idx) {
                *w |= v << shift;
            }
            if shift + width > 64
                && let Some(w) = words.get_mut(w_idx.saturating_add(1))
            {
                *w |= v >> (64 - shift);
            }
        }
        self.write_u64(len);
        self.write_u64(u64::from(width));
        self.write_raw_vector(bit_len, &words);
    }

    fn write_bit_vector(&mut self, bit_len: u64, set_positions: &[u64]) {
        let word_ct = usize::try_from(bit_len.div_ceil(64)).unwrap_or(0);
        let mut words = vec![0_u64; word_ct];
        for &p in set_positions {
            if p < bit_len
                && let Some(w) = words.get_mut(usize::try_from(p / 64).unwrap_or(0))
            {
                *w |= 1_u64 << (p % 64);
            }
        }
        self.write_u64(u64::try_from(set_positions.len()).unwrap_or(0));
        self.write_raw_vector(bit_len, &words);
        // Three absent optional support structures (rank, select_one, select_zero).
        self.write_u64(0);
        self.write_u64(0);
        self.write_u64(0);
    }

    fn write_sparse_vector(&mut self, universe_len: u64, sorted_values: &[u64]) {
        let m = u64::try_from(sorted_values.len()).unwrap_or(0);
        let low_width = if m == 0 || universe_len <= m {
            1_u32
        } else {
            let ratio = universe_len / m;
            (64 - ratio.leading_zeros()).saturating_sub(1).clamp(1, 63)
        };
        let low_mask = (1_u64 << low_width) - 1;
        let mut low_vals = Vec::with_capacity(sorted_values.len());
        let mut high_ones = Vec::with_capacity(sorted_values.len());
        let max_high = universe_len >> low_width;
        for (i, &val) in sorted_values.iter().enumerate() {
            low_vals.push(val & low_mask);
            let h = val >> low_width;
            high_ones.push(h.saturating_add(u64::try_from(i).unwrap_or(0)));
        }
        let high_bit_len = max_high.saturating_add(m).saturating_add(1);
        self.write_u64(universe_len);
        self.write_bit_vector(high_bit_len, &high_ones);
        self.write_int_vector(&low_vals, low_width);
    }

    fn write_string_array(&mut self, items: &[&[u8]]) {
        let mut concat = Vec::new();
        let mut offsets = Vec::with_capacity(items.len());
        let mut present = [false; 256];
        for item in items {
            offsets.push(u64::try_from(concat.len()).unwrap_or(0));
            for &b in *item {
                if let Some(slot) = present.get_mut(usize::from(b)) {
                    *slot = true;
                }
                concat.push(b);
            }
        }
        let mut alphabet = Vec::new();
        let mut byte_to_code = [0_u64; 256];
        for (b, &seen) in present.iter().enumerate() {
            if seen {
                if let Some(slot) = byte_to_code.get_mut(b) {
                    *slot = u64::try_from(alphabet.len()).unwrap_or(0);
                }
                alphabet.push(u8::try_from(b).unwrap_or(0));
            }
        }
        let width = if alphabet.len() <= 1 {
            1
        } else {
            64 - u64::try_from(alphabet.len() - 1)
                .unwrap_or(1)
                .leading_zeros()
        };
        let codes: Vec<u64> = concat
            .iter()
            .map(|&b| byte_to_code.get(usize::from(b)).copied().unwrap_or(0))
            .collect();
        let universe = u64::try_from(concat.len()).unwrap_or(0).saturating_add(1);
        self.write_sparse_vector(universe, &offsets);
        self.write_byte_vec(&alphabet);
        self.write_int_vector(&codes, width);
    }

    fn write_compressed_string_array(&mut self, items: &[&[u8]]) -> Result<(), CoreError> {
        let mut concat = Vec::new();
        let mut offsets = Vec::with_capacity(items.len());
        for item in items {
            offsets.push(u64::try_from(concat.len()).unwrap_or(0));
            concat.extend_from_slice(item);
        }
        let universe = u64::try_from(concat.len()).unwrap_or(0).saturating_add(1);
        self.write_sparse_vector(universe, &offsets);
        self.write_u64(u64::try_from(concat.len()).unwrap_or(0));
        let compressed = if concat.is_empty() {
            Vec::new()
        } else {
            zstd::bulk::compress(&concat, 3)
                .map_err(|e| CoreError::Codec(format!("compress VG CSA: {e}")))?
        };
        self.write_byte_vec(&compressed);
        Ok(())
    }

    fn write_dedup_string_array(&mut self, items: &[&[u8]]) -> Result<(), CoreError> {
        let mut data = Vec::new();
        let mut offsets = Vec::with_capacity(items.len().saturating_add(1));
        let mut lengths = Vec::with_capacity(items.len());
        for item in items {
            offsets.push(u64::try_from(data.len()).unwrap_or(0));
            lengths.push(u64::try_from(item.len()).unwrap_or(0));
            data.extend_from_slice(item);
        }
        let total = u64::try_from(data.len()).unwrap_or(0);
        offsets.push(total);
        let max_off = total.max(1);
        let off_width = (64 - max_off.leading_zeros()).max(1);
        let max_len = lengths.iter().copied().max().unwrap_or(1).max(1);
        let len_width = (64 - max_len.leading_zeros()).max(1);
        self.write_u64(total);
        self.write_u64(total);
        self.write_u64(total);
        self.write_u64(1); // reverse complements flag
        self.write_int_vector(&offsets, off_width);
        self.write_int_vector(&lengths, len_width);
        let compressed = if data.is_empty() {
            Vec::new()
        } else {
            zstd::bulk::compress(&data, 3)
                .map_err(|e| CoreError::Codec(format!("compress VG DSA: {e}")))?
        };
        self.write_byte_vec(&compressed);
        Ok(())
    }

    fn write_dictionary(&mut self, items: &[String]) {
        let refs: Vec<&[u8]> = items.iter().map(String::as_bytes).collect();
        self.write_string_array(&refs);
        let mut sorted: Vec<u64> = (0..u64::try_from(items.len()).unwrap_or(0)).collect();
        sorted.sort_by(|&a, &b| {
            let sa = items
                .get(usize::try_from(a).unwrap_or(usize::MAX))
                .map_or("", String::as_str);
            let sb = items
                .get(usize::try_from(b).unwrap_or(usize::MAX))
                .map_or("", String::as_str);
            sa.cmp(sb)
        });
        let max_id = u64::try_from(items.len()).unwrap_or(1).max(1);
        let width = (64 - max_id.leading_zeros()).max(1);
        self.write_int_vector(&sorted, width);
    }

    fn write_tags(&mut self, tags: &[(String, String)]) {
        let mut flat: Vec<&[u8]> = Vec::with_capacity(tags.len().saturating_mul(2));
        for (k, v) in tags {
            flat.push(k.as_bytes());
            flat.push(v.as_bytes());
        }
        self.write_string_array(&flat);
    }
}

fn write_bytecode(out: &mut Vec<u8>, mut v: u64) {
    loop {
        let byte = u8::try_from(v & 0x7F).unwrap_or(0);
        v >>= 7;
        if v == 0 {
            out.push(byte);
            break;
        }
        out.push(byte | 0x80);
    }
}

fn encode_bwt_record(out: &mut Vec<u8>, edges: &[(u64, u64)], seq_edge_indices: &[usize]) {
    let sigma = u64::try_from(edges.len()).unwrap_or(0);
    write_bytecode(out, sigma);
    if sigma == 0 {
        return;
    }
    let mut prev = 0_u64;
    for &(dest, rank) in edges {
        write_bytecode(out, dest.saturating_sub(prev));
        write_bytecode(out, rank);
        prev = dest;
    }
    let mut i = 0_usize;
    while let Some(&cur) = seq_edge_indices.get(i) {
        let val = u64::try_from(cur).unwrap_or(0);
        let mut run = 1_u64;
        while seq_edge_indices
            .get(i.saturating_add(usize::try_from(run).unwrap_or(usize::MAX)))
            .copied()
            == Some(cur)
        {
            run = run.saturating_add(1);
        }
        if sigma < 255 {
            let threshold = 256 / sigma;
            if run < threshold {
                let code = val + sigma * (run - 1);
                out.push(u8::try_from(code).unwrap_or(0));
            } else {
                let code = val + sigma * (threshold - 1);
                out.push(u8::try_from(code).unwrap_or(0));
                write_bytecode(out, run - threshold);
            }
        } else {
            write_bytecode(out, val);
            write_bytecode(out, run - 1);
        }
        i = i.saturating_add(usize::try_from(run).unwrap_or(1));
    }
}

/// Exact LF-consistent GBWT node visit entry: `(prev_node, prev_off, sid, step_idx, next_node)`.
type VisitEntry = (u64, usize, usize, usize, u64);

/// Encodes a [`GbzGraph`] into an upstream-compatible native VG / `GBWTGraph` binary `.gbz` buffer
/// of the requested `gbz_version` (`1`, `2`, `3`, or `4`).
///
/// # Errors
/// Returns [`CoreError::Codec`] on unsupported version, empty node set, or compression errors.
#[expect(
    clippy::too_many_lines,
    reason = "builds bidirectional GBWT records, metadata dictionaries, and GBWTGraph sections"
)]
pub fn encode_vg_gbz(graph: &GbzGraph, gbz_version: u32) -> Result<Vec<u8>, CoreError> {
    let (gbwt_ver, graph_ver) = match gbz_version {
        1 => (5_u32, 3_u32),
        2 => (5_u32, 4_u32),
        3 => (6_u32, 4_u32),
        4 => (6_u32, 5_u32),
        other => {
            return Err(CoreError::Codec(format!(
                "unsupported VG .gbz version {other} (expected 1..=4)"
            )));
        }
    };
    let min_node = graph.nodes.keys().next().copied().unwrap_or(1);
    let max_node = graph.nodes.keys().next_back().copied().unwrap_or(1);
    if min_node == 0 {
        return Err(CoreError::Codec(
            "VG .gbz node IDs must be >= 1 (0 is reserved for endmarker)".to_owned(),
        ));
    }
    let offset = (min_node - 1).saturating_mul(2);
    let alphabet_size = max_node.saturating_mul(2).saturating_add(2);
    let eff_len = usize::try_from(alphabet_size.saturating_sub(offset)).map_err(|_| {
        CoreError::IntegerOverflow {
            context: "VG eff_len",
        }
    })?;

    // Build bidirectional sequences: 2 * i = forward walk, 2 * i + 1 = reverse complement walk.
    let mut seqs: Vec<Vec<u64>> = Vec::with_capacity(graph.walks.len().saturating_mul(2));
    for walk in &graph.walks {
        let fwd: Vec<u64> = walk
            .steps
            .iter()
            .map(|s| s.node_id.saturating_mul(2) | u64::from(s.reverse))
            .collect();
        let rev: Vec<u64> = walk
            .steps
            .iter()
            .rev()
            .map(|s| s.node_id.saturating_mul(2) | u64::from(!s.reverse))
            .collect();
        seqs.push(fwd);
        seqs.push(rev);
    }

    // Build exact GBWT multi-string BWT per node `v` (`0` = endmarker, `1..eff_len` = nodes).
    // For each sequence `p`, visits are `(prev_node, cur_node, next_node, seq_idx, step_idx)`.
    // For small/medium test graphs we construct valid LF-consistent node visit arrays directly:
    // Endmarker visits at index `p` go to `seqs[p][0]` (or `0` if empty).
    let total_size: u64 = seqs
        .iter()
        .map(|s| u64::try_from(s.len()).unwrap_or(0).saturating_add(1))
        .sum();

    // Transitions per node `v`: `next_nodes[eff(v)]` ordered by `(prev_node, rank_in_prev)`.
    // For exact GBWT construction, group by `(cur_node, prev_node)` iteratively by step order.
    let eff_of = |node: u64| -> usize {
        if node == 0 {
            0
        } else {
            usize::try_from(node - offset).unwrap_or(0)
        }
    };
    let mut node_visits: Vec<Vec<VisitEntry>> = vec![Vec::new(); eff_len];
    let mut visit_offset: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let max_len = seqs.iter().map(Vec::len).max().unwrap_or(0);
    for step_idx in 0..max_len {
        for (sid, seq) in seqs.iter().enumerate() {
            if let Some(&node) = seq.get(step_idx) {
                let prev = if step_idx == 0 {
                    0_u64
                } else {
                    seq.get(step_idx - 1).copied().unwrap_or(0)
                };
                let prev_off = if step_idx == 0 {
                    sid
                } else {
                    visit_offset
                        .get(&(sid, step_idx - 1))
                        .copied()
                        .unwrap_or(sid)
                };
                let next = seq.get(step_idx + 1).copied().unwrap_or(0);
                if let Some(bucket) = node_visits.get_mut(eff_of(node)) {
                    bucket.push((prev, prev_off, sid, step_idx, next));
                }
            }
        }
        // Re-sort all buckets and refresh offsets to maintain LF consistency even with repeated visits.
        for _ in 0..=step_idx.min(4) {
            for bucket in &mut node_visits {
                for entry in bucket.iter_mut() {
                    if entry.3 > 0
                        && let Some(&updated) = visit_offset.get(&(entry.2, entry.3 - 1))
                    {
                        entry.1 = updated;
                    }
                }
                bucket.sort_unstable_by_key(|&(prev, prev_off, sid, st, _)| {
                    (prev, prev_off, sid, st)
                });
            }
            for bucket in node_visits.iter().skip(1) {
                for (pos_in_node, &(_, _, sid, st, _)) in bucket.iter().enumerate() {
                    visit_offset.insert((sid, st), pos_in_node);
                }
            }
        }
    }

    // Build final outgoing sequence per effective node.
    let mut node_nexts: Vec<Vec<u64>> = vec![Vec::new(); eff_len];
    if let Some(end_slot) = node_nexts.get_mut(0) {
        for seq in &seqs {
            end_slot.push(seq.first().copied().unwrap_or(0));
        }
    }
    for eff_idx in 1..eff_len {
        if let (Some(src), Some(dst)) = (node_visits.get(eff_idx), node_nexts.get_mut(eff_idx)) {
            for &(_, _, _, _, next) in src {
                dst.push(next);
            }
        }
    }

    // Compute cumulative `rank(v, w)` across records `v = 0..eff_len`.
    let mut cum_rank: BTreeMap<u64, u64> = BTreeMap::new();
    let mut bwt_bytes = Vec::new();
    let mut bwt_offsets = Vec::with_capacity(eff_len);
    for nexts in &node_nexts {
        bwt_offsets.push(u64::try_from(bwt_bytes.len()).unwrap_or(0));
        if nexts.is_empty() {
            encode_bwt_record(&mut bwt_bytes, &[], &[]);
            continue;
        }
        let mut unique_dests: Vec<u64> = nexts.clone();
        unique_dests.sort_unstable();
        unique_dests.dedup();
        let edges: Vec<(u64, u64)> = unique_dests
            .iter()
            .map(|&w| (w, cum_rank.get(&w).copied().unwrap_or(0)))
            .collect();
        let edge_indices: Vec<usize> = nexts
            .iter()
            .map(|w| unique_dests.binary_search(w).unwrap_or(0))
            .collect();
        encode_bwt_record(&mut bwt_bytes, &edges, &edge_indices);
        for &w in nexts {
            *cum_rank.entry(w).or_insert(0) += 1;
        }
    }

    // Build Metadata dictionaries.
    let mut sample_names: Vec<String> = Vec::new();
    let mut contig_names: Vec<String> = Vec::new();
    let mut path_names: Vec<(u32, u32, u32, u32)> = Vec::with_capacity(graph.walks.len());
    for walk in &graph.walks {
        let s_id = if let Some(pos) = sample_names.iter().position(|s| s == &walk.sample) {
            u32::try_from(pos).unwrap_or(0)
        } else {
            let id = u32::try_from(sample_names.len()).unwrap_or(0);
            sample_names.push(walk.sample.clone());
            id
        };
        let c_id = if let Some(pos) = contig_names.iter().position(|c| c == &walk.seq_id) {
            u32::try_from(pos).unwrap_or(0)
        } else {
            let id = u32::try_from(contig_names.len()).unwrap_or(0);
            contig_names.push(walk.seq_id.clone());
            id
        };
        let frag = u32::try_from(walk.seq_start.unwrap_or(0)).unwrap_or(0);
        path_names.push((s_id, c_id, u32::from(walk.hap_index), frag));
    }

    let mut w = SdsWriter::new();
    // 1. GBZ header
    w.write_u32(VG_GBZ_MAGIC_U32);
    w.write_u32(gbz_version);
    w.write_u64(0);
    // 2. GBZ tags
    let mut gbz_tags: Vec<(String, String)> = vec![("source".to_owned(), "warptile".to_owned())];
    for t in &graph.tags {
        if !t.key.eq_ignore_ascii_case("source") {
            gbz_tags.push((t.key.clone(), t.value.clone()));
        }
    }
    w.write_tags(&gbz_tags);

    // 3. GBWT
    w.write_u32(VG_GBWT_MAGIC_U32);
    w.write_u32(gbwt_ver);
    w.write_u64(u64::try_from(seqs.len()).unwrap_or(0));
    w.write_u64(total_size);
    w.write_u64(offset);
    w.write_u64(alphabet_size);
    w.write_u64(0x0001 | 0x0002 | 0x0004); // bidirectional | metadata | simple-sds
    w.write_tags(&gbz_tags);
    // BWT (uncompressed v5 or Zstd-compressed v6)
    let bwt_len = u64::try_from(bwt_bytes.len()).unwrap_or(0);
    w.write_sparse_vector(bwt_len, &bwt_offsets);
    if gbwt_ver >= 6 {
        let comp = if bwt_bytes.is_empty() {
            Vec::new()
        } else {
            zstd::bulk::compress(&bwt_bytes, 3)
                .map_err(|e| CoreError::Codec(format!("compress VG BWT: {e}")))?
        };
        w.write_byte_vec(&comp);
    } else {
        w.write_byte_vec(&bwt_bytes);
    }
    // Optional document array samples (absent)
    w.write_u64(0);
    // Optional GBWT Metadata (Simple-SDS optional structure: `u64` word count + payload).
    let mut mw = SdsWriter::new();
    mw.write_u32(VG_META_MAGIC_U32);
    mw.write_u32(2);
    mw.write_u64(u64::try_from(sample_names.len()).unwrap_or(0));
    mw.write_u64(u64::try_from(graph.walks.len()).unwrap_or(0));
    mw.write_u64(u64::try_from(contig_names.len()).unwrap_or(0));
    mw.write_u64(0x0001 | 0x0002 | 0x0004);
    mw.write_u64(u64::try_from(path_names.len()).unwrap_or(0));
    for (s, c, p, f) in path_names {
        mw.write_u32(s);
        mw.write_u32(c);
        mw.write_u32(p);
        mw.write_u32(f);
    }
    mw.write_dictionary(&sample_names);
    mw.write_dictionary(&contig_names);
    assert!(mw.buf.len().is_multiple_of(8));
    w.write_u64(u64::try_from(mw.buf.len() / 8).unwrap_or(0));
    w.buf.extend_from_slice(&mw.buf);

    // 4. GBWTGraph
    w.write_u32(VG_GRAPH_MAGIC_U32);
    w.write_u32(graph_ver);
    w.write_u64(u64::try_from(graph.nodes.len()).unwrap_or(0));
    w.write_u64(0x0002); // Simple-SDS, no translation
    let num_slots =
        usize::try_from(max_node.saturating_sub(min_node).saturating_add(1)).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "VG node slots",
            }
        })?;
    let mut seq_slices: Vec<&[u8]> = Vec::with_capacity(num_slots);
    for idx in 0..num_slots {
        let nid = min_node.saturating_add(u64::try_from(idx).unwrap_or(0));
        let slice = graph.nodes.get(&nid).map_or(&[][..], Vec::as_slice);
        seq_slices.push(slice);
    }
    match graph_ver {
        3 => w.write_string_array(&seq_slices),
        4 => w.write_compressed_string_array(&seq_slices)?,
        5 => w.write_dedup_string_array(&seq_slices)?,
        _ => {
            return Err(CoreError::Codec(format!(
                "unsupported GBWTGraph version {graph_ver}"
            )));
        }
    }
    // Empty translation structure
    w.write_string_array(&[]);
    w.write_sparse_vector(0, &[]);

    Ok(w.buf)
}
