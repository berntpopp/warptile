"""Runs `warptile`: builds the store of a cohort and evaluates expressions.

`command` is the only place that knows how `warptile` is called.
"""
import json, os, subprocess

REGION_SETS = (("exome_v8", "exome.bed"), ("panel", "panel.bed"))
NUMERIC_FIELDS = ["gnomADe_AF", "CADD_PHRED", "REVEL", "GERP++_RS"]
TEXT_FIELDS = ["CLIN_SIG"]


def command(action, store, **o):
    """Arguments of `warptile` for `action`. Files are named relative to the directory of the cohort."""
    base = {
        "init": lambda: ["init", "--profile", o["profile"]],
        "ingest": lambda: ["ingest", "--input", o["vcf"], "--samples", o["map"], "--modality", o["technology"],
                           "--callset-id", str(o["callset"])] + (["--bulk-load"] if o["bulk"] else []),
        "samples": lambda: ["samples", "--input", o["table"]],
        "annotate": lambda: ["annotate", "--input", o["vcf"], "--fields", ",".join(NUMERIC_FIELDS), "--text-fields", ",".join(TEXT_FIELDS)],
        "coverage": lambda: ["coverage", "--list", o["list"], "--levels", o["levels"]]
        + (["--targets"] if o["targets"] else []),
        "summary": lambda: ["query", "--mode", "summary", "--contig", o["contig"], "--out", o["out"],
                            "--annotation", "default"],
        "regions": lambda: ["regions", "--add", f"{o['name']}={o['bed']}"],
        "fields": lambda: ["fields", "--stats", "--json"],
        "callsets": lambda: ["callsets"],
        "gwas": lambda: ["gwas", "--out", o["out"]] + o["options"],
        "where": lambda: ["query", "--annotation", "default", "--where", o["expression"], "--out", o["out"]]
        + [a for text in o["groups"] for a in ("--group", text)]
        + [a for text in o["definitions"] for a in ("--define", text)]
        + [a for path in o["definition_files"] for a in ("--definitions", path)],
    }[action]()
    return base[:1] + ["--store", store, "--plaintext"] + base[1:]


class Failed(Exception):
    """`warptile` refused a command."""


class Store:
    def __init__(self, binary, cohort, path):
        self.binary, self.cohort, self.path = os.path.abspath(binary), os.path.abspath(cohort), path

    def run(self, action, **options):
        args = [self.binary] + command(action, self.path, **options)
        done = subprocess.run(args, cwd=self.cohort, capture_output=True, text=True)
        if done.returncode < 0 or "panicked at" in done.stderr:
            raise RuntimeError(f"{action} crashed: {done.stderr.strip()}")
        if done.returncode:
            raise Failed(done.stderr.strip() or f"exit code {done.returncode}")
        try:
            return json.loads(done.stdout)
        except ValueError:
            return {"text": done.stdout}

    def build(self, bulk=True, profile="clinical-dual"):
        """Imports everything. Returns what could not be stored as {action: message}."""
        self.run("init", profile=profile)
        for callset, name in ((1, "wgs"), (1001, "wes")):
            self.run("ingest", vcf=f"{name}.vcf", map=f"{name}.map.tsv", technology=f"srs-{name}",
                     callset=callset, bulk=bulk)
        self.run("samples", table="samples.tsv")
        self.run("annotate", vcf="annotation.vcf")
        self.run("coverage", list="coverage.tsv", levels="10,20", targets=False)
        self.run("coverage", list="coarse.tsv", levels="10", targets=False)
        self.run("coverage", list="targets.tsv", levels="10,20", targets=True)
        failures = {}
        for name, bed in REGION_SETS:
            try:
                self.run("regions", name=name, bed=bed)
            except Failed as e:
                failures["regions"] = str(e)
        for action in ("fields", "callsets"):
            try:
                self.run(action)
            except Failed as e:
                failures[action] = str(e)
        return failures


def read_table(path):
    """Rows of a TSV as dictionaries."""
    with open(path) as lines:
        header = next(lines).rstrip("\n").lstrip("#").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in lines]
