//! Pre-flight validation and incremental compatibility checks for `warptile annotate --vep`.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fs::{self, File};
use std::path::{Path, PathBuf};

use serde_json::Value;
use warptile_core::CoreError;

use crate::annotation_layer::LayerHeader;
use crate::annotation_rules::NumberRule;
use crate::annotation_run::VepCommand;
use crate::annotation_run::cache::{VEP_PARSER_VERSION, fingerprint_vep_args};
use crate::annotation_source::{ImportPlan, merged_field_sets};

/// Merged-only variant columns carried forward during incremental `--vep`.
#[derive(Debug, Clone, Default)]
pub(crate) struct PreservedMerged {
    pub fields: Vec<String>,
    pub rules: Vec<NumberRule>,
    pub text_fields: Vec<String>,
    pub origin: Option<Value>,
}

impl PreservedMerged {
    pub(crate) fn is_empty(&self) -> bool {
        self.fields.is_empty() && self.text_fields.is_empty() && self.origin.is_none()
    }
}

/// Validates VEP executable, `--custom` files + tabix/CSI indices, and plugin paths in <10ms
/// before spooling alleles to temporary VCF files.
pub(crate) fn preflight_validate_vep(vep: &VepCommand) -> Result<(), CoreError> {
    validate_executable(&vep.program)?;
    let mut i = 0_usize;
    while let Some(arg) = vep.arguments.get(i) {
        let s = arg.as_str();
        if let Some(spec) = s.strip_prefix("--custom=") {
            validate_custom_spec(spec)?;
        } else if s == "--custom" {
            let spec = vep.arguments.get(i.saturating_add(1)).ok_or_else(|| {
                CoreError::Codec("--custom requires a file specification argument".to_owned())
            })?;
            validate_custom_spec(spec)?;
            i = i.saturating_add(1);
        } else if let Some(dir) = s
            .strip_prefix("--dir_plugins=")
            .or_else(|| s.strip_prefix("--dir-plugins="))
        {
            validate_plugin_dir(dir)?;
        } else if matches!(s, "--dir_plugins" | "--dir-plugins") {
            let dir = vep.arguments.get(i.saturating_add(1)).ok_or_else(|| {
                CoreError::Codec(format!("{s} requires a directory path argument"))
            })?;
            validate_plugin_dir(dir)?;
            i = i.saturating_add(1);
        } else if let Some(spec) = s.strip_prefix("--plugin=") {
            validate_plugin_spec(spec)?;
        } else if s == "--plugin" {
            let spec = vep.arguments.get(i.saturating_add(1)).ok_or_else(|| {
                CoreError::Codec("--plugin requires a plugin specification argument".to_owned())
            })?;
            validate_plugin_spec(spec)?;
            i = i.saturating_add(1);
        }
        i = i.saturating_add(1);
    }
    Ok(())
}

fn validate_executable(program: &Path) -> Result<(), CoreError> {
    let err = |reason: &str| {
        CoreError::Storage(format!("{} cannot be started: {reason}", program.display()))
    };
    if program.is_absolute() || program.components().count() > 1 {
        let meta = fs::metadata(program)
            .map_err(|e| err(&format!("executable not found or unreadable ({e})")))?;
        if meta.is_dir() {
            return Err(err("path is a directory"));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            if meta.permissions().mode() & 0o111 == 0 {
                return Err(err("permission denied (not executable)"));
            }
        }
        return Ok(());
    }
    if let Some(path_env) = std::env::var_os("PATH") {
        for dir in std::env::split_paths(&path_env) {
            let candidate = dir.join(program);
            if is_executable_file(&candidate) {
                return Ok(());
            }
        }
    }
    Err(err("executable not found in PATH"))
}

fn is_executable_file(path: &Path) -> bool {
    let Ok(meta) = fs::metadata(path) else {
        return false;
    };
    if !meta.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        meta.permissions().mode() & 0o111 != 0
    }
    #[cfg(not(unix))]
    {
        true
    }
}

fn is_remote_url(value: &str) -> bool {
    let lower = value.to_ascii_lowercase();
    ["http://", "https://", "ftp://", "gs://", "s3://"]
        .iter()
        .any(|prefix| lower.starts_with(prefix))
}

fn validate_custom_spec(spec: &str) -> Result<(), CoreError> {
    let tokens: Vec<&str> = spec.split(',').collect();
    let mut file_str: Option<&str> = None;
    let mut format_str: Option<&str> = None;
    for tok in &tokens {
        if let Some(val) = tok.strip_prefix("file=") {
            file_str = Some(val);
        } else if let Some(val) = tok.strip_prefix("format=") {
            format_str = Some(val);
        }
    }
    let file_str = file_str
        .or_else(|| tokens.first().copied())
        .filter(|s| !s.is_empty())
        .ok_or_else(|| {
            CoreError::Codec(format!("--custom specification {spec:?} has no file path"))
        })?;
    if format_str.is_none() && !tokens.iter().any(|t| t.contains('=')) {
        format_str = tokens.get(2).copied();
    }
    if is_remote_url(file_str) || file_str.contains("###CHR###") {
        return Ok(());
    }
    let path = Path::new(file_str);
    File::open(path).map_err(|e| {
        CoreError::NotFound(format!(
            "--custom file {} does not exist or is not readable: {e}",
            path.display()
        ))
    })?;
    if custom_requires_tabix(file_str, format_str) {
        require_tabix_or_csi(path, "--custom")?;
    }
    Ok(())
}

fn custom_requires_tabix(file_str: &str, format: Option<&str>) -> bool {
    let is_ext = |ext: &str| {
        Path::new(file_str)
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case(ext))
    };
    if is_ext("bw") || is_ext("bigwig") {
        return false;
    }
    let lower = file_str.to_ascii_lowercase();
    if is_ext("bcf")
        || [
            ".vcf.gz", ".vcf.bgz", ".bed.gz", ".bed.bgz", ".gff.gz", ".gff3.gz", ".gtf.gz",
            ".tsv.gz", ".tsv.bgz",
        ]
        .iter()
        .any(|ext| lower.ends_with(ext))
    {
        return true;
    }
    format.is_some_and(|fmt| {
        matches!(
            fmt.to_ascii_lowercase().as_str(),
            "vcf" | "bed" | "gff" | "gtf"
        )
    })
}

fn require_tabix_or_csi(path: &Path, flag: &str) -> Result<(), CoreError> {
    let with_suffix = |suffix: &str| {
        let mut s = OsString::from(path.as_os_str());
        s.push(suffix);
        PathBuf::from(s)
    };
    let tbi = with_suffix(".tbi");
    let csi = with_suffix(".csi");
    if File::open(&tbi).is_ok() || File::open(&csi).is_ok() {
        return Ok(());
    }
    Err(CoreError::NotFound(format!(
        "{flag} file {} is missing a readable tabix/CSI index ({} or {})",
        path.display(),
        tbi.display(),
        csi.display()
    )))
}

fn validate_plugin_dir(dir: &str) -> Result<(), CoreError> {
    if is_remote_url(dir) {
        return Ok(());
    }
    let path = Path::new(dir);
    if !path.is_dir() {
        return Err(CoreError::NotFound(format!(
            "--dir_plugins directory {} does not exist",
            path.display()
        )));
    }
    Ok(())
}

fn strip_plugin_arg_key(tok: &str) -> &str {
    let trimmed = tok.trim();
    if is_remote_url(trimmed) {
        return trimmed;
    }
    if let Some((_, v)) = trimmed.split_once('=') {
        return v.trim();
    }
    if let Some((k, v)) = trimmed.split_once(':')
        && k.len() > 1
        && !k.contains('/')
        && !k.contains(std::path::MAIN_SEPARATOR)
        && !v.starts_with("//")
    {
        return v.trim();
    }
    trimmed
}

fn validate_plugin_spec(spec: &str) -> Result<(), CoreError> {
    let mut parts = spec.split(',');
    let plugin_name = parts.next().unwrap_or("");
    for tok in parts {
        let val = strip_plugin_arg_key(tok);
        if val.is_empty() || is_remote_url(val) || val.contains("###CHR###") {
            continue;
        }
        if !val.contains('/') && !val.contains(std::path::MAIN_SEPARATOR) {
            continue;
        }
        let path = Path::new(val);
        let meta = fs::metadata(path).map_err(|e| {
            CoreError::NotFound(format!(
                "--plugin {plugin_name} path {} does not exist or is not readable: {e}",
                path.display()
            ))
        })?;
        if meta.is_file() {
            File::open(path).map_err(|e| {
                CoreError::NotFound(format!(
                    "--plugin {plugin_name} file {} is not readable: {e}",
                    path.display()
                ))
            })?;
            let lower = val.to_ascii_lowercase();
            let is_bcf = path
                .extension()
                .is_some_and(|ext| ext.eq_ignore_ascii_case("bcf"));
            if lower.ends_with(".vcf.gz") || lower.ends_with(".vcf.bgz") || is_bcf {
                require_tabix_or_csi(path, &format!("--plugin {plugin_name}"))?;
            }
        }
    }
    Ok(())
}

/// Extracts merged-only variant columns from `existing` that should be preserved across
/// incremental `--vep` runs (while leaving them missing on newly annotated alleles).
pub(crate) fn extract_preserved_merged(
    existing: &LayerHeader,
    plan: &ImportPlan,
) -> PreservedMerged {
    let Some(merged_origin) = existing.origin.get("merged").cloned() else {
        return PreservedMerged::default();
    };
    let (merged_nums, merged_txts) = merged_field_sets(existing);
    let plan_nums: BTreeSet<&str> = plan.fields.iter().map(String::as_str).collect();
    let plan_txts: BTreeSet<&str> = plan.text_fields.iter().map(String::as_str).collect();
    let mut fields = Vec::new();
    let mut rules = Vec::new();
    for (idx, name) in existing.variant_fields().iter().enumerate() {
        if merged_nums.contains(name.as_str()) && !plan_nums.contains(name.as_str()) {
            fields.push(name.clone());
            rules.push(existing.rule(idx));
        }
    }
    let text_fields = existing
        .variant_text_fields()
        .iter()
        .map(|f| &f.name)
        .filter(|name| merged_txts.contains(name.as_str()) && !plan_txts.contains(name.as_str()))
        .cloned()
        .collect();
    PreservedMerged {
        fields,
        rules,
        text_fields,
        origin: Some(merged_origin),
    }
}

/// Returns `Some(reason)` when an existing VEP layer cannot be incrementally updated by `vep` +
/// `plan`, explaining which parameter changed so the caller can refuse silent full-refresh.
pub(crate) fn vep_incompatibility_reason(
    existing: &LayerHeader,
    plan: &ImportPlan,
    vep: &VepCommand,
) -> Option<String> {
    if existing.has_united_numbers {
        return Some("existing layer uses legacy v1 united numbers".to_owned());
    }
    if existing.ignores_rules {
        return Some("existing layer was written without numeric aggregation rules".to_owned());
    }
    if let Some(reason) = vep_origin_mismatch(&existing.origin, vep) {
        return Some(reason);
    }
    let (merged_nums, merged_txts) = merged_field_sets(existing);
    let mut base_fields = Vec::new();
    let mut base_rules = Vec::new();
    for (idx, name) in existing.variant_fields().iter().enumerate() {
        if !merged_nums.contains(name.as_str()) {
            base_fields.push(name.as_str());
            base_rules.push(existing.rule(idx));
        }
    }
    let plan_fields: Vec<&str> = plan.fields.iter().map(String::as_str).collect();
    if base_fields != plan_fields {
        return Some(format!(
            "--fields changed (existing: [{}], requested: [{}])",
            base_fields.join(", "),
            plan_fields.join(", ")
        ));
    }
    if base_rules != plan.rules {
        return Some("numeric aggregation rules in --fields changed".to_owned());
    }
    let base_texts: Vec<&str> = existing
        .variant_text_fields()
        .iter()
        .map(|f| f.name.as_str())
        .filter(|name| !merged_txts.contains(name))
        .collect();
    let plan_texts: Vec<&str> = plan.text_fields.iter().map(String::as_str).collect();
    if base_texts != plan_texts {
        return Some(format!(
            "--text-fields changed (existing: [{}], requested: [{}])",
            base_texts.join(", "),
            plan_texts.join(", ")
        ));
    }
    let existing_tx = existing
        .origin
        .get("transcripts_with")
        .and_then(Value::as_str);
    if existing_tx != plan.transcripts_with.as_deref() {
        return Some(format!(
            "--transcripts-with changed ({existing_tx:?} -> {:?})",
            plan.transcripts_with.as_deref()
        ));
    }
    None
}

fn vep_origin_mismatch(existing_origin: &Value, vep: &VepCommand) -> Option<String> {
    let existing_vep = existing_origin.get("vep")?;
    let parser_version = existing_vep
        .get("parser_version")
        .and_then(Value::as_u64)
        .unwrap_or(0);
    if parser_version < VEP_PARSER_VERSION {
        return Some(format!(
            "VEP parser version upgraded ({parser_version} -> {VEP_PARSER_VERSION})"
        ));
    }
    let existing_prog = existing_vep.get("program").and_then(Value::as_str);
    let requested_prog = vep.program.to_string_lossy();
    if existing_prog != Some(&*requested_prog) {
        return Some(format!(
            "VEP program changed ({} -> {})",
            existing_prog.unwrap_or("<none>"),
            requested_prog
        ));
    }
    let existing_args: Vec<String> = existing_vep
        .get("arguments")
        .and_then(Value::as_array)
        .and_then(|arr| {
            arr.iter()
                .map(|v| v.as_str().map(str::to_owned))
                .collect::<Option<Vec<String>>>()
        })
        .unwrap_or_default();
    let old_fp = fingerprint_vep_args(&existing_args);
    let new_fp = fingerprint_vep_args(&vep.arguments);
    if old_fp == new_fp {
        return None;
    }
    let removed: Vec<&str> = old_fp
        .iter()
        .copied()
        .filter(|a| !new_fp.contains(a))
        .collect();
    let added: Vec<&str> = new_fp
        .iter()
        .copied()
        .filter(|a| !old_fp.contains(a))
        .collect();
    let mut parts = Vec::new();
    if !removed.is_empty() {
        parts.push(format!("removed: {}", removed.join(" ")));
    }
    if !added.is_empty() {
        parts.push(format!("added: {}", added.join(" ")));
    }
    if parts.is_empty() {
        parts.push("argument order changed".to_owned());
    }
    Some(format!("VEP arguments changed ({})", parts.join("; ")))
}
