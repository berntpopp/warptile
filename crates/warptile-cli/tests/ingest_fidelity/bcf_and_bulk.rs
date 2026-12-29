use super::*;

/// A multi-site callset mixing float `GQ` (`35.4`) and integer `GQ` (`99`, `20` including ref
/// calls/blocks) exports valid BCF and round-trips cleanly.
#[test]
fn mixed_integer_and_float_gq_roundtrips_through_bcf() {
    let rows = [
        "chr1 100 . A C . PASS . GT:GQ:DP 0/1:35.4:30",
        "chr1 200 . A G . PASS . GT:GQ:DP 0/1:99:30",
        "chr1 300 . A T . PASS . GT:GQ:DP 0/0:20:30",
    ]
    .map(str::to_owned);
    let float_hdr = HEADER.replace("ID=GQ,Number=1,Type=Integer", "ID=GQ,Number=1,Type=Float");
    let text = vcf(1, &rows).replace(HEADER, &float_hdr);
    for mode in [&[][..], &["--collapse-hom-ref"]] {
        let store = Store::init(&["--plaintext"]);
        load(&store, &text, mode);
        let want_vcf = exported(&store, &["--callset-id", "1"]);
        let bcf = store.path("mixed_gq.bcf");
        store.run(
            "export",
            &["--format", "bcf", "--callset-id", "1", "--output", &bcf],
        );
        let copy = Store::init(&["--plaintext"]);
        copy.run(
            "ingest",
            &["--input", &bcf, "--subject-id", "1", "--callset-id", "1"],
        );
        let got_vcf = exported(&copy, &["--callset-id", "1"]);
        assert_eq!(got_vcf, want_vcf, "{mode:?}");
    }
}

/// `FORMAT` fields declared `Type=Float` (`DP`, `GP`) that hold integers or integer-valued arrays
/// at some sites and fractional values at others export valid BCF and round-trip cleanly.
#[test]
fn float_declared_dp_and_gp_array_roundtrip_through_bcf() {
    let rows = [
        "chr1 100 . A C . PASS . GT:GQ:DP:GP 0/1:40:30:1,0,0",
        "chr1 200 . A G . PASS . GT:GQ:DP:GP 0/1:50:25:0.9,0.1,0",
        "chr1 300 . A T . PASS . GT:GQ:DP:GP 0/0:20:15:1,0,0",
    ]
    .map(str::to_owned);
    let float_hdr = format!(
        "{}##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype posterior probabilities\">\n",
        HEADER.replace("ID=DP,Number=1,Type=Integer", "ID=DP,Number=1,Type=Float"),
    );
    let text = vcf(1, &rows).replace(HEADER, &float_hdr);
    for mode in [&[][..], &["--collapse-hom-ref"], &["--bulk-load"]] {
        let store = Store::init(&["--plaintext"]);
        load(&store, &text, mode);
        let want_vcf = exported(&store, &["--callset-id", "1"]);
        let bcf = store.path("float_dp_gp.bcf");
        store.run(
            "export",
            &["--format", "bcf", "--callset-id", "1", "--output", &bcf],
        );
        let copy = Store::init(&["--plaintext"]);
        copy.run(
            "ingest",
            &["--input", &bcf, "--subject-id", "1", "--callset-id", "1"],
        );
        let got_vcf = exported(&copy, &["--callset-id", "1"]);
        assert_eq!(got_vcf, want_vcf, "{mode:?}");
    }
}

#[test]
fn default_ingest_above_and_below_bulk_threshold_match_with_existing_and_deleted_callsets() {
    let mk = |names: &[String], rows: &[(&str, &[&str])]| {
        let mut s = format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}",
            names.join("\t")
        );
        for (head, calls) in rows {
            let _ = write!(s, "\n{}\t{}", head.replace(' ', "\t"), calls.join("\t"));
        }
        s + "\n"
    };
    let ingest = |st: &Store, file, txt: &str, id| {
        let p = st.write(file, txt);
        let args = ["--input", &p, "--subject-id", id, "--callset-id", id];
        st.run("ingest", &args)
    };
    let (h0, h1) = (
        "chr1 100 . A C . PASS . GT:GQ:DP",
        "chr1 70000 rs7 T G . PASS . GT:GQ:DP",
    );
    let init = vcf(
        2,
        &[
            "chr1 100 rs1 A C . PASS . GT:GQ:DP 0/1:50:20 0/0:40:25".to_owned(),
            "chr1 200 . G T . PASS . GT:GQ:DP 0/0:30:15 1/1:60:30".to_owned(),
        ],
    )
    .replace("\tS1\tS2", "\tI1\tI2");
    let names: Vec<String> = (1..=17).map(|i| format!("S{i}")).collect();
    let gts = [
        "0/1:45:20",
        "0/0:35:18",
        "1/1:70:28",
        "./.:.:.",
        "0|1:55:22",
    ];
    let r0: Vec<&str> = (0..17).map(|i| gts[i % 5]).collect();
    let r1: Vec<&str> = (0..17).map(|i| gts[(i + 2) % 5]).collect();
    let (a, b) = (Store::init(&["--plaintext"]), Store::init(&["--plaintext"]));
    for st in [&a, &b] {
        ingest(st, "init.vcf", &init, "1");
        st.run("delete", &["--callset-id", "1"]);
    }
    let ra = ingest(&a, "all.vcf", &mk(&names, &[(h0, &r0), (h1, &r1)]), "3");
    let p9 = mk(&names[..9], &[(h0, &r0[..9]), (h1, &r1[..9])]);
    let p8 = mk(&names[9..], &[(h0, &r0[9..]), (h1, &r1[9..])]);
    let rb1 = ingest(&b, "p9.vcf", &p9, "3");
    let rb2 = ingest(&b, "p8.vcf", &p8, "12");
    let ca = ra["callsets"].as_array().unwrap();
    let mut cb = rb1["callsets"].as_array().unwrap().clone();
    cb.extend_from_slice(rb2["callsets"].as_array().unwrap());
    assert_eq!(ca.len(), 17);
    assert!(ca.iter().all(|c| c["added_events"].as_u64().unwrap() > 0));
    assert_eq!(ca, &cb);
    let cat = |st: &Store, args: &[&str]| {
        let fields = "subject_id sample callset_id technology partition status replaces label";
        st.run("callsets", args)["callsets"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| fields.split(' ').map(|k| r[k].clone()).collect::<Vec<_>>())
            .collect::<Vec<_>>()
    };
    assert_eq!(cat(&a, &["--json"]), cat(&b, &["--json"]));
    assert_eq!(cat(&a, &["--all", "--json"]), cat(&b, &["--all", "--json"]));
    for args in [&[][..], &["--callset-id", "3"], &["--callset-id", "19"]] {
        assert_eq!(exported(&a, args), exported(&b, args));
    }
    let (ba, bb) = (a.path("out.bcf"), b.path("out.bcf"));
    a.run("export", &["--format", "bcf", "--output", &ba]);
    b.run("export", &["--format", "bcf", "--output", &bb]);
    assert_eq!(fs::read(&ba).unwrap(), fs::read(&bb).unwrap());
}
