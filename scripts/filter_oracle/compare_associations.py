#!/usr/bin/env python3
"""Compare `gwas` with a filter, chosen people and rejected genotypes with a slow calculation.

Usage: compare_associations.py WARPTILE [--seed N] [--random N] [--ingest bulk|default]
                               [--profile PROFILE] [--work DIR] [--show N]

Makes a cohort like compare.py and draws combinations of `--keep`, `--samples`, `--genotypes`, `--where`
(also about the tested people), `--covariates`, `--modality` and `--case-control`. The oracle chooses people,
genotypes and alleles, and solves the normal equations of each regression. Compared are the alleles, N, AC,
AN, BETA, SE and T_STAT, and for cases and controls the counts of each group. Exit code 1 if anything differs.
"""
import argparse, os, sys, tempfile

import make_cohort
from language import FilterError, Language, Parser, Samples, kleene, possible
from model import load
from oracle import Oracle, genotype_holds
from random_expressions import Generator
from store import Failed, Store, read_table

READS = ("dp >= 10", "dp >= 20", "0.25 <= ab <= 0.75", "ab >= 0.3", "ad >= 5", "ad > 2", "missing(dp)")
KINDS = ("het", "hom", "pass", "carrier")
PEOPLE = ("sex == 1", "sex == 2", "batch == 3", "batch != 1", "batch in (1, 2)", "mean_depth >= 31.2", "cases",
          "30 <= mean_depth < 40", "kit == v8", "kit != v8", "controls", "missing(mean_depth)", "role == child")
# Largest variance inflation factor of an allele or a covariate, as in PLINK 2.
LARGEST_INFLATION = 50


class Test:
    """One combination of options."""

    def __init__(self, cohort, generator, rng, files):
        chance, self.files = rng.chance, files
        self.case_control = chance(30)
        self.keep, self.covariates = chance(30), chance(40)
        self.samples = generator.combine(lambda: rng.pick(PEOPLE), rng.pick((0, 0, 1))) if chance(60) else None
        self.technology = rng.pick(("srs-wgs", "srs-wes")) if chance(25) else None
        self.genotypes = None
        if chance(60) and cohort.profile != "locus-gt":
            quality = [f"gq {op} {level}" for op in (">=", "<") for level in (20, 30)]
            atoms = quality + list(KINDS) + (list(READS) if cohort.profile.endswith("dual") else [])
            self.genotypes = generator.combine(lambda: rng.pick(atoms), rng.pick((0, 0, 1, 1, 2)))
        tested = ("tested", "tested_cases", "tested_controls") if self.case_control else ("tested",)

        def number():
            function, limits = rng.pick((("af", ("0", "0.01", "0.05", "0.3")), ("callrate", ("0.5", "0.9", "1")),
                                         ("hwe", ("0.001", "0.05", "0.7")), ("ac", ("1", "2", "5")), ("an", ("20", "60"))))
            return f"{function}({rng.pick(tested)}) {rng.pick(('>=', '<', '<=', '>'))} {rng.pick(limits)}"

        def atom():
            return number() if chance(60) else generator.valid()
        self.where = generator.combine(atom, rng.pick((0, 1, 1))) if chance(70) else None

    def options(self):
        out = ["--phenotypes", self.files["status" if self.case_control else "traits"]]
        out += ["--case-control"] if self.case_control else []
        out += ["--keep", self.files["keep"]] if self.keep else []
        out += ["--covariates", self.files["covariates"]] if self.covariates else []
        for name, value in (("samples", self.samples), ("modality", self.technology),
                            ("genotypes", self.genotypes), ("where", self.where)):
            out += [f"--{name}", value] if value else []
        out += ["--annotation", "default"] if self.where else []
        return out


def write_files(cohort, directory, rng):
    """Values by file and sample, `None` if missing."""
    def value():
        return None if rng.chance(10) else (rng.below(20001) - 10000) / 1000
    values = {
        "traits": {n: [value(), value()] for n in cohort.samples},
        "covariates": {n: [value(), value()] for n in cohort.samples},
        "status": {n: [None if rng.chance(10) else rng.below(2)] for n in cohort.samples},
        "keep": {n: [] for n in cohort.samples if rng.chance(80)},
    }
    files = {}
    for name, rows in values.items():
        files[name] = os.path.abspath(os.path.join(directory, f"association.{name}"))
        width = len(next(iter(rows.values())))
        with open(files[name], "w") as out:
            if width:
                print("SAMPLE", *(f"{name}{i}" for i in range(width)), sep="\t", file=out)
            for sample, row in rows.items():
                print(sample, *("NA" if v is None else v for v in row), sep="\t", file=out)
    return files, values


def solve(rows):
    """Solution of linear equations given as rows with the right side last; `None` if there is no single one."""
    rows = [list(row) for row in rows]
    size = len(rows)
    for i in range(size):
        best = max(range(i, size), key=lambda r: abs(rows[r][i]))
        rows[i], rows[best] = rows[best], rows[i]
        if abs(rows[i][i]) < 1e-9:
            return None
        for r in range(size):
            if r != i:
                factor = rows[r][i] / rows[i][i]
                rows[r] = [a - factor * b for a, b in zip(rows[r], rows[i])]
    return [rows[i][-1] / rows[i][i] for i in range(size)]


def residuals(values, predictors):
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))
    solution = solve([[dot(p, q) for q in predictors] + [dot(p, values)] for p in predictors])
    if solution is None:
        return None
    return [v - sum(b * p[i] for b, p in zip(solution, predictors)) for i, v in enumerate(values)]


def regression(dosages, trait, covariates):
    """BETA, SE and T, or `None` if they are not defined."""
    freedom = len(trait) - 2 - len(covariates)
    if freedom < 1 or len(set(dosages)) < 2 or len(set(trait)) < 2:
        return None
    predictors = [[1.0] * len(trait)] + covariates
    x, y = residuals(dosages, predictors), residuals(trait, predictors)
    if x is None or y is None:
        return None
    for i, values in enumerate([dosages] + covariates):
        others = [[1.0] * len(trait)] + [v for j, v in enumerate([dosages] + covariates) if j != i]
        rest, mean = residuals(values, others), sum(values) / len(values)
        if rest is None or sum(v * v for v in rest) * LARGEST_INFLATION < sum((v - mean) ** 2 for v in values):
            return None
    own = sum(v * v for v in x)
    beta = sum(a * b for a, b in zip(x, y)) / own
    error = sum((b - beta * a) ** 2 for a, b in zip(x, y))
    se = (error / freedom / own) ** 0.5
    return beta, se, beta / se if se else None


def expected(test, cohort, values, cache):
    """People of each trait, and genotypes and alleles, by the oracle."""
    language = Language(cohort)
    people = list(cohort.samples)
    if test.keep:
        people = [n for n in people if n in values["keep"]]
    if test.samples:
        people = [n for n in language.where(Parser(language, test.samples, "attribute").whole()) if n in people]
    if test.technology:
        people = [n for n in people if n in cohort.technologies[test.technology]]
    if test.covariates:
        people = [n for n in people if None not in values["covariates"][n]]
    traits = values["status" if test.case_control else "traits"]
    people = [n for n in people if any(v is not None for v in traits[n])]
    groups = {"tested": people}
    if test.case_control:
        groups["tested_controls"], groups["tested_cases"] = ([n for n in people if traits[n][0] == s] for s in (0, 1))
    if test.genotypes:
        if test.genotypes not in cache:
            parser = Parser(language, test.genotypes, "genotype")
            condition = ("and", [("flag", "carrier"), parser.whole()])
            parser.check_condition(Samples(cohort.samples, condition, None), (None, None, 0))

            def holds(call):
                return kleene(condition, lambda atom: genotype_holds(atom, call, (), None, cohort)) is True

            def can_hold(call):
                """Whether other values of what belongs to one allele could make the condition true."""
                of_call = lambda atom: atom[1] in ("gq", "dp", "carrier", "noncarrier", "called", "nocall")
                return True in possible(condition, lambda atom: {genotype_holds(atom, call, (), None, cohort)}
                                        if of_call(atom) else {True, False, None})
            cache[test.genotypes] = cohort.without(holds, can_hold)
        cohort = cache[test.genotypes]
    alleles = cohort.alleles
    if test.where:
        # The groups of the test are those of the genotypes of `--modality`.
        where = test.where
        for name in groups:
            where = where.replace(f"({name})", f"({name}, {test.technology})") if test.technology else where
        selected, _ = Oracle(cohort, tested=groups).select(where)
        alleles = {k: alleles[k] for k in selected}
    return groups, alleles, cohort, traits


def compare_test(test, cohort, values, store, out, cache):
    """Texts about differences, and the number of compared results. `None` if the options are refused."""
    groups = {}
    try:
        groups, alleles, seen, traits = expected(test, cohort, values, cache)
        error = None if all(groups.values()) else "nobody is left"
    except FilterError as e:
        error = str(e)
    try:
        status = store.run("gwas", options=test.options(), out=out)
    except Failed as e:
        message = str(e).splitlines()[-1]
        few = len(groups["tested"]) < 8 or not all(groups.values()) if groups else True
        few = few or "separate cases from controls" in message
        return (None, 0) if error or few else ([f"refused, but valid: {message}"], 0)
    if error:
        return (None, 0) if error == "nobody is left" else ([f"accepted, but must be refused: {error}"], 0)
    found, rows = [], {}
    for row in read_table(out):
        rows.setdefault((row["CHROM"], int(row["POS"]), row["REF"], row["ALT"]), []).append(row)
    if test.samples and status["people"]["tested"] != len(groups["tested"]):
        found.append(f"{status['people']['tested']} people instead of {len(groups['tested'])}")
    if test.genotypes and not test.where and status["calls_set_missing"] != len(seen.rejected):
        found.append(f"{status['calls_set_missing']} rejected genotypes instead of {len(seen.rejected)}")
    extra = [k for k in rows if k not in alleles]
    if extra:
        found.append(f"{len(extra)} alleles that are not selected, such as {extra[0]}")
    count = 0
    for key, allele in alleles.items():
        calls = {n: allele.resolved[n] if test.technology is None else seen.call_of(allele, n, test.technology)
                 for n in groups["tested"]}
        if key not in rows:
            if any(c.own for c in calls.values()):
                found.append(f"{key} is not in the table")
            continue
        for i, row in enumerate(rows[key]):
            count += 1
            has = lambda n, s: traits[n][i] is not None if s is None else traits[n][i] == s
            if test.case_control:
                for state, name in ((1, "CASES"), (0, "CONTROLS")):
                    own = [c for n, c in calls.items() if has(n, state)]
                    called = [c for c in own if c.called]
                    wanted = [len(called), sum(c.own for c in called), sum(c.own + c.other for c in called),
                              len(own) - len(called)]
                    if [int(row[f"{c}_{name}"]) for c in ("N", "AC", "AN", "MISSING")] != wanted:
                        found.append(f"{key} {name}: {row} instead of {wanted}")
                continue
            used = [n for n, c in calls.items() if c.called and has(n, None)]
            wanted = [len(used), sum(calls[n].own for n in used), sum(calls[n].own + calls[n].other for n in used)]
            if [int(row[c]) for c in ("N", "AC", "AN")] != wanted:
                found.append(f"{key} {row['TRAIT']}: {row} instead of {wanted}")
                continue
            covariates = [[values["covariates"][n][k] for n in used] for k in (0, 1)] if test.covariates else []
            covariates = [c for c in covariates if len(set(c)) > 1]
            result = regression([float(calls[n].own) for n in used], [traits[n][i] for n in used], covariates)
            own = [None if row[c] == "NA" else float(row[c]) for c in ("BETA", "SE", "T_STAT")]
            if result is None or None in own or None in result:
                if (result is None) != (own[0] is None):
                    found.append(f"{key} {row['TRAIT']}: {row} instead of {result}")
            elif any(abs(a - b) > 1e-6 * max(abs(b), result[1] if k < 2 else 1) for k, (a, b) in enumerate(zip(own, result))):
                found.append(f"{key} {row['TRAIT']}: {row} instead of {result}")
    return found, count


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("warptile")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--random", type=int, default=60)
    parser.add_argument("--ingest", choices=("bulk", "default"), default="bulk")
    parser.add_argument("--profile", default="clinical-dual")
    parser.add_argument("--work")
    parser.add_argument("--show", type=int, default=10)
    args = parser.parse_args()
    bad = refused = compared = 0
    with tempfile.TemporaryDirectory(dir=args.work) as work:
        directory = os.path.join(work, "cohort")
        make_cohort.create(directory, seed=args.seed, sites=1200, samples=70)
        cohort = load(directory)
        cohort.profile, cohort.bulk, cohort.rejected = args.profile, args.ingest == "bulk", ()
        store = Store(args.warptile, directory, os.path.join(work, "store"))
        store.build(cohort.bulk, args.profile)
        rng = make_cohort.Lcg(0xA5 + args.seed)
        files, values = write_files(cohort, directory, rng)
        generator, cache = Generator(cohort, rng), {}
        for _ in range(args.random):
            test = Test(cohort, generator, rng, files)
            found, count = compare_test(test, cohort, values, store, os.path.join(work, "out.tsv"), cache)
            compared += count
            refused += found is None
            cache.clear()
            if found:
                bad += 1
                if bad <= args.show:
                    print(" ".join(map(repr, test.options())))
                    for text in found[:3]:
                        print(f"  {text}")
                    print(f"  {len(found)} differences")
    print(f"{args.random} tests with {compared} results, {refused} refused by both, {bad} differ")
    if bad:
        sys.exit("DIFFERENT")
    print("EQUAL")


if __name__ == "__main__":
    main()
