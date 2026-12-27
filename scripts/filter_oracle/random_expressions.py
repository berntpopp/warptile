#!/usr/bin/env python3
"""Print random valid expressions for a cohort of make_cohort.py, one per line.

Usage: random_expressions.py COHORT_DIR [--count N] [--seed N]

The limits are taken from the data, so that `<` and `<=` differ. Every line was checked with the parser
of the oracle; candidates that it refuses, such as those with an empty group, are drawn again.
"""
import argparse, re

from language import FLAGS, GQ_LEVELS, VALUES, FilterError, Language
from make_cohort import Lcg
from model import load

OPS = ("==", "!=", "<", "<=", ">", ">=")
QUALITY = re.compile(r"\b(gq|pass|dp|ad|ab)\b")
DECIMALS = ("0", "0.001", "0.005", "0.01", "0.02", "0.05", "0.1", "0.25", "0.5", "1", "1e-4", "2.5e-2")


class Generator:
    def __init__(self, cohort, rng):
        self.cohort, self.rng = cohort, rng
        self.language = Language(cohort)
        self.alleles = [a for a in cohort.alleles.values() if a.entries]
        for allele in self.alleles:
            calls = [c for own in allele.calls.values() for c in own.values()]
            allele.calls_with_reads = [c for c in calls if c.called and c.dp is not None and c.ad is not None]
        self.with_wes = sorted(cohort.technologies.get("srs-wes", ()))

    def pick(self, *items):
        return self.rng.pick(items)

    def quote(self, text):
        """The value, sometimes in quotes."""
        return self.pick(text, text, text, f'"{text}"', f"'{text}'")

    def valid(self):
        while True:
            text = self.site(self.pick(0, 1, 1, 2, 2, 3))
            try:
                self.language.parse(text)
            except FilterError:
                continue
            return text

    def combine(self, make, depth):
        """`and`, `or`, `not` and parentheses over what `make` draws."""
        if depth == 0:
            return ("not " if self.rng.chance(15) else "") + make()
        parts = [self.combine(make, depth - 1) for _ in range(self.pick(2, 2, 3))]
        text = f" {self.pick('and', 'or')} ".join(parts)
        if self.rng.chance(70):
            text = f"({text})"
            return "not " + text if self.rng.chance(30) else text
        return text

    def site(self, depth):
        return self.combine(self.atom, depth)

    def atom(self):
        return self.pick(self.number, self.number, self.text, self.text, self.ordered, self.effect, self.absent,
                         self.samples, self.samples, self.samples, self.samples, self.regions)()

    def compared(self, name, value, ops=OPS):
        """A comparison, a chain or a list."""
        kind = self.rng.below(10)
        if kind == 0:
            values = ", ".join(value() for _ in range(1 + self.rng.below(3)))
            return f"{name} {self.pick('in', 'not in')} ({values})"
        if kind == 1:
            return f"{value()} {self.pick('<', '<=')} {name} {self.pick('<', '<=')} {value()}"
        if kind == 2:
            return f"{value()} {self.pick('>', '>=')} {name} {self.pick('>', '>=')} {value()}"
        return f"{name} {self.rng.pick(ops)} {value()}"

    def number(self):
        name = self.pick("pos", "ac", "an", "af", "af", "carriers", "hets", "homs", "hwe",
                         *sorted(self.cohort.numeric_fields))
        if name == "af":
            value = lambda: self.rng.pick(DECIMALS)
        elif name == "hwe":
            value = lambda: self.pick("0.0001", "0.01", "0.05", "0.3", "0.71")
        elif name == "pos":
            value = lambda: str(self.rng.pick(self.alleles).pos)
        elif name in self.cohort.numeric_fields:
            value = lambda: self.annotated_number(name)
        else:
            value = lambda: str(self.rng.pick(self.alleles).stats[name])
        if name in ("af", *self.cohort.numeric_fields) and self.rng.chance(25):
            return f"rare({self.spelled(name)}, {value()})"
        return self.compared(self.spelled(name), value)

    def annotated_number(self, name):
        for _ in range(50):
            entry = self.rng.pick(self.rng.pick(self.alleles).entries)
            if name in entry.numbers:
                return f"{float(entry.numbers[name]):.6g}"
        return "0"

    @staticmethod
    def spelled(name):
        return f"`{name}`" if "+" in name else name

    def text(self):
        name = self.pick("chrom", "ref", "alt", "gene", "gene", "gene_id", "type", *sorted(
            self.cohort.text_fields - {"Feature"}))

        def value():
            allele = self.rng.pick(self.alleles)
            entry = self.rng.pick(allele.entries)
            if name == "chrom":
                return self.pick(allele.chrom, allele.chrom[3:])
            if name == "type":
                return self.rng.pick(VALUES["type"])
            if name in ("ref", "alt"):
                return self.quote(getattr(allele, name))
            if name in ("gene", "gene_id"):
                # An identifier that no gene has is an error.
                known = (getattr(e, name) for a in self.alleles for e in a.entries)
                return self.quote(getattr(entry, name) or next(filter(None, known)))
            return self.quote(self.rng.pick(sorted(entry.texts.get(name) or {"benign"})))
        if name == "gene" and self.rng.chance(15):
            return f"gene {self.pick('in', 'not in')} @genes.txt"
        if self.rng.chance(30):
            values = ", ".join(value() for _ in range(1 + self.rng.below(4)))
            return f"{name} {self.pick('in', 'not in')} ({values})"
        return f"{name} {self.pick('==', '==', '!=')} {value()}"

    def ordered(self):
        name = self.pick("impact", "impact", "lof")
        return self.compared(name, lambda: self.rng.pick(VALUES[name]))

    def effect(self):
        value = lambda: self.rng.pick(sorted(self.rng.pick(self.rng.pick(self.alleles).entries).effect))
        if self.rng.chance(40):
            values = ", ".join(value() for _ in range(1 + self.rng.below(3)))
            return f"effect {self.pick('in', 'not in')} ({values})"
        return f"effect {self.pick('==', '!=')} {value()}"

    def absent(self):
        names = ["af", "hwe", "gene", "gene_id", "impact", "lof", "effect", *sorted(self.cohort.numeric_fields)]
        return f"missing({self.spelled(self.rng.pick(names))})"

    def regions(self):
        regions = self.pick("exome_v8", "panel", "@exome.bed", "@panel.bed")
        return f"in_bed({regions}{self.pick('', '', f', {self.rng.below(30)}')})"

    # Samples

    def samples(self):
        technology = self.pick("", "", "", ", srs-wgs", ", srs-wes")
        group = self.group(technology)
        arguments = f"{group}, {self.genotype(group)}{technology}"
        if self.rng.chance(25):
            function = self.pick("ac", "an", "af", "hwe", "callrate")
            limits = ("0", "1", "3", "20", "60", "100") if function in ("ac", "an") else (*DECIMALS, "0.9", "0.98")
            return f"{function}({group}{technology}) {self.rng.pick(OPS)} {self.rng.pick(limits)}"
        function = self.pick("count", "count", "frac", "any", "all", "none")
        if function == "count":
            return f"count({arguments}) {self.rng.pick(OPS)} {self.pick(0, 1, 1, 2, 3, 5, 10, 20)}"
        if function == "frac":
            return f"frac({arguments}) {self.rng.pick(OPS)} {self.pick('0', '0.05', '0.1', '0.5', '0.9', '1')}"
        return f"{function}({arguments})"

    def group(self, technology):
        if self.rng.chance(25):
            names = self.with_wes if technology.endswith("wes") else self.cohort.samples
            return f'"{self.rng.pick(names)}"'
        return self.pick("everyone", "everyone", "cases", "controls", "batch == 3", "batch != 1", "batch in (1, 2)",
                         "sex == 1", "sex == 2", "kit == v8", "kit != v8", "mean_depth >= 31.2", "role == child",
                         "30 <= mean_depth < 40", "status == case")

    def genotype(self, group):
        def atom():
            if self.rng.chance(12):
                return "depth >= " + ("10" if group == "everyone" else self.pick("10", "20"))
            if self.rng.chance(35):
                return self.reads()
            if self.rng.chance(25):
                return f"gq {self.pick('>=', '<')} {self.rng.pick(GQ_LEVELS)}"
            return self.rng.pick(FLAGS)
        text = self.combine(atom, self.pick(0, 0, 1, 1, 2))
        # `gq` and `pass` are only valid next to `carrier`, the reads also for others.
        if QUALITY.search(text) and not re.search(r"\b(gq|pass)\b", text) and self.rng.chance(60):
            return self.pick(text, f"noncarrier and ({text})", f"carrier or {text}")
        return f"{self.pick('carrier', 'het', 'hom')} and ({text})" if QUALITY.search(text) else text


    def reads(self):
        """A condition on dp, ad or ab, whose limits are often values of the data."""
        name = self.pick("dp", "ad", "ab", "ab")

        def value():
            if name == "ab":
                return self.pick("0", "0.1", "0.2", "0.25", "0.3", "0.5", "0.5", "0.75", "0.8", "0.35714", "1")
            call = self.rng.pick(self.rng.pick(self.alleles).calls_with_reads or [None])
            number = getattr(call, name, None)
            return self.pick("0", "2", "5", "10", "20", "254", "255") if number is None else str(number)
        if self.rng.chance(12):
            return f"missing({name})"
        if self.rng.chance(12):
            return f"rare({name}, {value()})"
        if self.rng.chance(20):
            return f"{value()} {self.pick('<', '<=')} {name} {self.pick('<', '<=')} {value()}"
        return f"{name} {self.pick('>=', '>=', '<', '<', '<=', '>', '==', '!=')} {value()}"


def generate(cohort, count, seed):
    generator = Generator(cohort, Lcg(0xE8 + seed))
    return [generator.valid() for _ in range(count)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cohort")
    parser.add_argument("--count", type=int, default=200)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    print("\n".join(generate(load(args.cohort), args.count, args.seed)))


if __name__ == "__main__":
    main()
