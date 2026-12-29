use super::{GbzGraph, MAGIC_WARP_GBZ_V1, VG_GBZ_MAGIC_U32};
use crate::rgfa::{RgfaGraph, RgfaLink};

#[test]
fn wgbz_roundtrips_hashed_64bit_nodes_sr0_metadata_and_rejects_vg_magic() {
    // Explicit VG/GBWTGraph magic is rejected cleanly before CRC.
    let mut fake_vg = Vec::from(VG_GBZ_MAGIC_U32.to_le_bytes());
    fake_vg.extend_from_slice(&[0_u8; 64]);
    let err = GbzGraph::decode(&fake_vg).unwrap_err();
    assert!(err.to_string().contains("vg view -g"));

    // Non-numeric segment names produce full 64-bit hashed node IDs (including bit 63 set!)
    // plus rGFA SN:Z:/SO:i:/SR:i: metadata AND H RS:Z: reference header.
    let gfa = "\
H\tVN:Z:1.1\tRS:Z:GRCh38
S\tnode_alpha\tACGT\tSN:Z:chr1\tSO:i:0\tSR:i:0
S\tnode_ref_mid\tTTTT\tSN:Z:chr1\tSO:i:4\tSR:i:0
S\tnode_alt_mid\tCCCC\tSN:Z:chr1\tSO:i:4\tSR:i:1
S\tnode_omega\tGGGG\tSN:Z:chr1\tSO:i:8\tSR:i:0
L\tnode_alpha\t+\tnode_ref_mid\t+\t0M
L\tnode_alpha\t+\tnode_alt_mid\t+\t0M
L\tnode_ref_mid\t+\tnode_omega\t+\t0M
L\tnode_alt_mid\t+\tnode_omega\t+\t0M
W\tGRCh38\t0\tchr1\t0\t12\t>node_alpha>node_ref_mid>node_omega
W\tHG002\t1\tchr1\t0\t12\t>node_alpha>node_alt_mid>node_omega
";
    let rgfa = RgfaGraph::parse_str(gfa, "HPRC-v1.1").unwrap();
    let gbz = GbzGraph::from_rgfa(&rgfa, None);
    let wire = gbz.encode().unwrap();
    assert!(wire.starts_with(&MAGIC_WARP_GBZ_V1));

    let decoded = GbzGraph::decode(&wire).unwrap();
    assert_eq!(decoded.nodes, gbz.nodes);
    assert_eq!(decoded.walks, gbz.walks);
    let restored = decoded.to_rgfa();
    assert_eq!(restored.reference_samples, vec!["GRCh38".to_owned()]);
    for (id, orig) in &rgfa.segments {
        let got = restored.segments.get(id).unwrap();
        assert_eq!(got.name, orig.name);
        assert_eq!(got.stable_name, orig.stable_name);
        assert_eq!(got.stable_offset, orig.stable_offset);
        assert_eq!(got.stable_rank, orig.stable_rank);
    }
    assert_eq!(decoded.detect_snarls().len(), 1);

    // Encode-time referential integrity: dangling link node must be rejected BEFORE encoding!
    let mut bad_gbz = gbz;
    bad_gbz.links.push(RgfaLink {
        from_node: 999_999_999,
        from_reverse: false,
        to_node: 1,
        to_reverse: false,
        overlap: "0M".to_owned(),
    });
    assert!(bad_gbz.encode().is_err());
}
