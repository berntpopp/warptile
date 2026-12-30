use warptile_core::SexKaryotype;

use super::*;

/// `samples.json` as written by older releases.
fn older(samples: &[(u64, &str)]) -> String {
    let rows = samples.iter().map(|(id, name)| {
        serde_json::json!({
            "subject_id": id,
            "sample_name": name,
            "karyotype": "XX",
            "attributes": {"batch": "b1"},
        })
    });
    serde_json::to_string_pretty(&rows.collect::<Vec<_>>()).unwrap()
}

/// Sets name, karyotype and batch of a subject.
fn set(table: &mut SampleTable, id: u64, name: &str) {
    table.set(id, name, SexKaryotype::XX).unwrap();
    table.set_attribute(id, "batch", Some("b1")).unwrap();
}

fn is_complete(table: &SampleTable, id: u64, name: &str) -> bool {
    table.get(id).is_some_and(|s| {
        let found = (s.name(), s.karyotype(), s.attribute("batch"));
        found == (name, SexKaryotype::XX, Some("b1"))
    })
}

/// Table with the subjects 1, 2, 70,000 and 200,000 in three files.
fn table(root: &Path) -> SampleTable {
    let mut table = SampleTable::new(root);
    table.open().unwrap();
    for (id, name) in [
        (1, "anna"),
        (2, "bert"),
        (70_000, "carl"),
        (200_000, "anna"),
    ] {
        set(&mut table, id, name);
    }
    table.save().unwrap();
    table
}

fn files(root: &Path) -> BTreeSet<String> {
    let entries = fs::read_dir(root.join(SHARDS_DIR)).unwrap();
    entries
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect()
}

fn opened(root: &Path) -> SampleTable {
    let mut table = SampleTable::new(root);
    table.open().unwrap();
    table
}

fn read(table: &SampleTable) -> Vec<(u64, &str)> {
    let all = table.iter();
    all.map(|(id, s)| (id, s.name())).collect()
}

#[test]
fn a_change_reads_and_writes_one_file() {
    let dir = tempfile::tempdir().unwrap();
    table(dir.path());
    let before = files(dir.path());
    assert_eq!(before.len(), 3);

    let mut table = opened(dir.path());
    assert_eq!(table.len(), 4);
    table.load_subjects([2]).unwrap();
    assert_eq!(read(&table), [(1, "anna"), (2, "bert")]);
    set(&mut table, 3, "dora");
    assert_eq!(table.len(), 5);
    table.save().unwrap();

    let after = files(dir.path());
    assert_eq!(after.len(), 3);
    assert_eq!(before.intersection(&after).count(), 2);
    let mut table = opened(dir.path());
    table.load_all().unwrap();
    let expected = [
        (1, "anna"),
        (2, "bert"),
        (3, "dora"),
        (70_000, "carl"),
        (200_000, "anna"),
    ];
    assert_eq!(read(&table), expected);
    assert!(is_complete(&table, 3, "dora"));
}

#[test]
fn a_name_is_found_in_all_files_that_have_it() {
    let dir = tempfile::tempdir().unwrap();
    table(dir.path());
    for (name, expected) in [
        ("anna", vec![(1, "anna"), (2, "bert"), (200_000, "anna")]),
        ("carl", vec![(70_000, "carl")]),
        ("zoe", vec![]),
    ] {
        let mut table = opened(dir.path());
        table.load_names(&[name].into()).unwrap();
        assert_eq!(read(&table), expected);
    }
}

#[test]
fn a_store_of_an_older_release_is_converted_when_it_changes() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(DIRECTORY_FILE);
    let text = older(&[(1, "anna"), (70_000, "carl")]);
    fs::write(&path, &text).unwrap();
    let mut table = opened(dir.path());
    table.load_all().unwrap();
    assert_eq!(read(&table), [(1, "anna"), (70_000, "carl")]);
    assert!(is_complete(&table, 1, "anna"));
    assert_eq!(fs::read_to_string(&path).unwrap(), text);

    table.remove(1);
    table.save().unwrap();
    assert_eq!(files(dir.path()).len(), 1);
    let mut table = opened(dir.path());
    table.load_all().unwrap();
    assert_eq!(read(&table), [(70_000, "carl")]);

    // What an older release says when it reads the new file.
    let text = fs::read_to_string(&path).unwrap();
    let error = decode_samples_json(&text).unwrap_err().to_string();
    assert!(error.contains("written by a newer Warptile"), "{error}");
}

#[test]
fn a_newer_directory_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(DIRECTORY_FILE);
    fs::write(&path, "\"newer\"\n{\"format\":3,\"x\":[]}\n").unwrap();
    let error = SampleTable::new(dir.path()).open().unwrap_err().to_string();
    assert!(error.contains("newer Warptile"), "{error}");
}

#[test]
fn nothing_of_a_removed_sample_stays() {
    let dir = tempfile::tempdir().unwrap();
    let mut table = table(dir.path());
    assert!(table.remove(2));
    assert!(table.was_removed(2));
    table.remove(70_000);
    table.save().unwrap();
    let files = files(dir.path());
    assert_eq!(files.len(), 2);
    for file in &files {
        let bytes = fs::read(dir.path().join(SHARDS_DIR).join(file)).unwrap();
        let shard: u64 = file.get(1..11).unwrap().parse().unwrap();
        let samples = sample_shard::decode(shard, &bytes).unwrap();
        assert!(samples.iter().all(|(_, s)| s.name() == "anna"));
    }
    let directory = fs::read_to_string(dir.path().join(DIRECTORY_FILE)).unwrap();
    assert!(!directory.contains("bert") && !directory.contains("carl"));
}

#[test]
fn leftovers_of_an_interrupted_change_are_ignored_and_deleted() {
    let dir = tempfile::tempdir().unwrap();
    table(dir.path());
    let before = files(dir.path());
    for name in ["s0000000000-left.wsmp", ".tmpAbCdEf"] {
        fs::write(dir.path().join(SHARDS_DIR).join(name), "x").unwrap();
    }
    let mut table = opened(dir.path());
    table.load_all().unwrap();
    assert_eq!(table.len(), 4);
    table.save().unwrap();
    assert_eq!(files(dir.path()), before);
}

#[test]
fn a_reader_follows_a_writer_that_replaces_its_files() {
    let dir = tempfile::tempdir().unwrap();
    let mut writer = table(dir.path());
    let mut reader = opened(dir.path());
    reader.load_subjects([1]).unwrap();
    writer.remove(1);
    set(&mut writer, 1, "emma");
    writer.remove(70_000);
    set(&mut writer, 70_000, "fritz");
    writer.save().unwrap();
    // The reader never mixes the states before and after.
    reader.load_subjects([70_000]).unwrap();
    assert_eq!(read(&reader), [(1, "emma"), (2, "bert"), (70_000, "fritz")]);
}

#[test]
fn a_damaged_file_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    table(dir.path());
    let file = files(dir.path()).into_iter().next().unwrap();
    let path = dir.path().join(SHARDS_DIR).join(file);
    let mut bytes = fs::read(&path).unwrap();
    if let Some(byte) = bytes.last_mut() {
        *byte ^= 1;
    }
    fs::write(&path, bytes).unwrap();
    assert!(opened(dir.path()).load_all().is_err());
}
