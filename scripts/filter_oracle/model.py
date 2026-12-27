"""Reads the input files of a cohort into plain Python objects, for oracle.py.

Nothing here comes from the code of Warptile. Decisions that the specification leaves open are marked
with `READING` and are listed by `oracle.py --readings`.
"""
import bisect, copy, os
from fractions import Fraction

IMPACTS = ["MODIFIER", "LOW", "MODERATE", "HIGH"]
LOFS = ["LC", "HC"]
# Order in which Warptile resolves the technologies of one person, for small variants.
TECHNOLOGIES = ["hifi-wgs", "de-novo-assembly", "srs-wgs", "graph-giraffe", "ont-wgs", "srs-wes",
                "targeted-amplicon", "snp-array"]
PAR_X = ((10_000, 2_781_479), (155_701_382, 156_030_895))  # GRCh38, 0-based half-open
MISSING_CELLS = ("", "NA", "nan", ".")
BASE_FIELDS = {"Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "ALLELE_NUM", "LoF"}

READINGS = {}


def reading(name, text):
    """Notes how the oracle reads a rule that the specification leaves open."""
    READINGS[name] = text


reading("half-call", "`./1` is `carrier` but neither `het` (no other allele is known) nor `hom` (not only this "
        "allele is known); `./0` is `noncarrier`. It counts in ac and an with its called allele, not in hwe.")
reading("unanchored", "`A>TA` is `ins`: REF is a prefix or a suffix of ALT. Such records are only written "
        "with make_cohort.py --ambiguous.")
reading("no-gene-entry", "An allele that the annotator describes without a gene (intergenic) is evaluated once "
        "with its impact, effect and numbers; only gene and gene_id are missing. An allele with genes that "
        "also has an entry without one is evaluated for that entry too.")
reading("symbol", "A gene without symbol has its identifier as `gene`, as the import stores it.")
reading("numbers", "Numbers are united per allele and gene, not per allele: `values of that gene alone`.")
reading("lof-other", "A LoF value other than HC, as `OS`, counts as LC, as the import stores it.")
reading("no-copy", "Women have no copy of chrY, also in its pseudoautosomal regions. Their calls there count in "
        "ac and an, which come from the genotypes, but meet no genotype condition.")
reading("hwe", "`hwe` covers complete diploid genotypes without `*`, without men on chrX outside the "
        "pseudoautosomal regions, and is missing if there are none.")
reading("hwe-ties", "If other outcomes are exactly as likely as the observed one, `hwe` counts half of all of "
        "them, as `plink2 --hardy midp`.")
reading("technology", "The first technology that has a genotype of the person at the position decides, also for "
        "an allele that only the file of another technology lists: the person is then `noncarrier`.")
reading("symbolic-region", "`in_bed` sees only the bases of REF of `<DEL>` and other symbolic alleles, which is one, "
        "not the region up to END.")
reading("depth-position", "`depth` is read at the first base of REF, as with --min-depth.")


def bare(chrom):
    """Name of a contig without `chr`; MT and M are the same."""
    name = chrom[3:] if chrom[:3].lower() == "chr" else chrom
    return "M" if name == "MT" else name


def normalise(pos, ref, alt):
    """Trims the shared suffix, then the shared prefix, and keeps one base of both."""
    ref, alt = ref.upper(), alt.upper()
    if alt.startswith("<") or "[" in alt or "]" in alt:
        return pos, ref, alt
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    return pos, ref, alt


def variant_type(ref, alt):
    if alt.startswith("<") or "[" in alt or "]" in alt:
        return "symbolic"
    if len(ref) == len(alt):
        return "snv" if len(ref) == 1 else "mnv"
    if len(ref) == 1 and (alt.startswith(ref) or alt.endswith(ref)):
        return "ins"
    if len(alt) == 1 and (ref.startswith(alt) or ref.endswith(alt)):
        return "del"
    return "complex"


def is_witness(dp, ad):
    """Whether reads of an allele that the sample lacks are kept: two of them, or 3 % of all."""
    return ad is not None and (ad >= 2 or bool(dp) and Fraction(ad, dp) >= Fraction(3, 100))


def list_reads(called, reads, alleles):
    """What a bulk load keeps about calls without a witness: for each sample whether it has `AD`, and whether
    also a `DP` above 0. Lines in which many samples lack one are not listed."""
    limit = len(called) // 16 + 2
    has_ad = [len(ad) == alleles and None not in ad for _, ad in reads]
    if sum(c and not own for c, own in zip(called, has_ad)) > limit:
        return [(False, False)] * len(called)
    has_dp = [own and bool(dp) for own, (dp, _) in zip(has_ad, reads)]
    many = sum(c and a and not d for c, a, d in zip(called, has_ad, has_dp)) > limit
    return [(a, d and not many) for a, d in zip(has_ad, has_dp)]


class Call:
    """Genotype of one sample as seen from one allele."""
    __slots__ = ("own", "other", "star", "unknown", "gq", "passed", "dp", "ad", "listed", "fraction")

    def __init__(self, own=0, other=0, star=0, unknown=0, gq=None, passed=False, dp=None, ad=None,
                 listed=(False, False), fraction=False):
        self.own = own          # copies of the allele
        self.other = other      # called copies of any other allele, including `*`
        self.star = star        # copies of `*`
        self.unknown = unknown  # copies that are not called
        self.gq = gq
        self.passed = passed
        self.dp = dp            # reads of the call
        self.ad = ad            # reads of the allele
        self.listed = listed    # what `list_reads` says; None if the file does not name the allele
        self.fraction = fraction  # whether it is stored as heteroplasmy

    @property
    def called(self):
        return self.own + self.other > 0


NO_CALL = Call()


class Entry:
    """What the annotation says about one allele and one gene."""

    def __init__(self, gene=None, gene_id=None):
        self.gene, self.gene_id = gene, gene_id
        self.impact = self.lof = None
        self.effect = set()
        self.numbers = {}
        self.texts = {}


class Allele:
    def __init__(self, chrom, pos, ref, alt):
        self.chrom, self.pos, self.ref, self.alt = chrom, pos, ref, alt
        self.type = variant_type(ref, alt)
        self.calls = {}      # technology -> {sample: Call}
        self.entries = []    # one per gene
        self.resolved = {}   # sample -> Call
        self.stats = {}

    @property
    def key(self):
        return self.chrom, self.pos, self.ref, self.alt


def split_info(text):
    return dict(item.split("=", 1) for item in text.split(";") if "=" in item)


def read_vcf(path):
    """Yields the header line and then every record, split at tabs."""
    with open(path) as lines:
        for line in lines:
            if not line.startswith("##"):
                yield line.rstrip("\r\n").split("\t")


class Cohort:
    """Everything that an expression can refer to."""

    def __init__(self):
        self.samples = []            # names in the order of their subjects
        self.sex = {}                # M, F or unknown
        self.technologies = {}       # name -> set of samples
        self.alleles = {}            # key -> Allele
        self.places = {}             # (technology, chrom, pos) -> calls of every allele there
        self.attributes = {}         # column -> {sample: text}
        self.numeric_fields = set()
        self.text_fields = set()
        self.coverage = {}           # sample -> Track
        self.regions = {}            # name -> Regions
        self.directory = "."         # where `@file` is looked up
        self.profile = "clinical-dual"
        self.bulk = True             # whether the files are loaded with --bulk-load

    @property
    def rounded(self):
        return self.profile == "biobank-dual"

    # Genotypes

    def add_genotypes(self, vcf, sample_map, technology):
        subjects = {}
        with open(sample_map) as lines:
            header = next(lines).rstrip("\n").split("\t")
            for line in lines:
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                subjects[row["sample"]] = (int(row["subject_id"]), row["sex"])
        rows = read_vcf(vcf)
        names = next(rows)[9:]
        assert set(names) == set(subjects), "the sample map must list the samples of the VCF"
        for name in names:
            if name not in self.sex:
                self.samples.append(name)
            if self.sex.get(name, "unknown") == "unknown":
                self.sex[name] = subjects[name][1]
        self.technologies.setdefault(technology, set()).update(names)
        for row in rows:
            self._add_record(row, names, technology)

    def _add_record(self, row, names, technology):
        chrom, pos, _, ref, alts, _, filters = row[:7]
        passed = filters in ("PASS", ".")
        keys = row[8].split(":")
        number_of = lambda text: None if text == "." else int(text)
        genotypes = []
        for cell in row[9:]:
            given = dict(zip(keys, cell.split(":")))  # fields at the end can be left out
            copies = [number_of(c) for c in given["GT"].replace("|", "/").split("/")]
            reads = [number_of(n) for n in given.get("AD", ".").split(",")]
            genotypes.append((copies, number_of(given.get("GQ", ".")), number_of(given.get("DP", ".")), reads))
        alts = alts.split(",")
        listed = list_reads([any(c is not None for c in g[0]) for g in genotypes], [g[2:] for g in genotypes],
                            len(alts) + 1)
        stars = {i for i, alt in enumerate(alts, 1) if alt == "*"}
        for number, alt in enumerate(alts, 1):
            if alt in ("*", "."):
                continue
            key = (chrom, *normalise(int(pos), ref, alt))
            allele = self.alleles.setdefault(key, Allele(*key))
            assert technology not in allele.calls, f"{key} occurs twice in the {technology} file"
            calls = allele.calls[technology] = {}
            # A list does not have all that identifies a symbolic allele.
            of_allele = [(False, False)] * len(genotypes) if allele.type == "symbolic" else listed
            self.places.setdefault((technology, chrom, key[1]), []).append(calls)
            for name, (copies, gq, dp, reads), of_line in zip(names, genotypes, of_allele):
                own = copies.count(number)
                unknown = copies.count(None)
                star = sum(c in stars for c in copies)
                ad = reads[number] if number < len(reads) else None
                calls[name] = Call(own, len(copies) - own - unknown, star, unknown, gq, passed, dp, ad, of_line,
                                   bare(chrom) == "M" and bool(ad and dp))

    def resolve(self):
        """Chooses the call of each person: the first technology that has a genotype there."""
        for allele in self.alleles.values():
            for name in self.samples:
                own = (self.call_of(allele, name, t) for t in TECHNOLOGIES if t in self.technologies)
                allele.resolved[name] = next((c for c in own if c.called), NO_CALL)
            allele.stats = self.statistics(allele, [(name, allele.resolved[name]) for name in self.samples])

    def call_of(self, allele, name, technology):
        """Call of a person by one technology, whose file may list only other alleles at the position."""
        if technology in allele.calls:
            return allele.calls[technology].get(name, NO_CALL)
        best = NO_CALL
        for calls in self.places.get((technology, allele.chrom, allele.pos), ()):
            call = calls.get(name, NO_CALL)
            if call.own + call.other > best.own + best.other:
                best = Call(0, call.own + call.other, call.star, call.unknown, listed=None)
        return best

    def without(self, holds, can_hold):
        """The cohort in which a person has no genotype of a technology for an allele that the person carries
        and for which `holds` is false. If `can_hold` is false too, for the values that all alleles of the call
        share, the genotype is gone for every allele of the position."""
        out, copies = copy.copy(self), {}
        carried = [(place, calls, name) for place, listed in self.places.items() for calls in listed
                   for name, call in calls.items() if call.own and not holds(call)]
        failing = {(id(calls), name) for _, calls, name in carried}
        everywhere = {(place, name) for place, calls, name in carried if not can_hold(calls[name])}
        # The calls at a place tell the genotype for alleles that a file does not list. It is not affected if the
        # call fails for one that it does list.
        out.places = {place: [{n: NO_CALL if (place, n) in everywhere else c for n, c in calls.items()}
                              for calls in listed] for place, listed in self.places.items()}
        for place, listed in self.places.items():
            for before, after in zip(listed, out.places[place]):
                copies[id(before)] = {n: NO_CALL if (id(before), n) in failing else c for n, c in after.items()}
        out.alleles = {}
        for key, allele in self.alleles.items():
            changed = out.alleles[key] = copy.copy(allele)
            changed.calls = {t: copies[id(calls)] for t, calls in allele.calls.items()}
            changed.resolved = {}
            for name in self.samples:
                # The first technology with a genotype decides, also if its genotype is rejected.
                first = (t for t in TECHNOLOGIES if t in self.technologies and self.call_of(allele, name, t).called)
                technology = next(first, None)
                changed.resolved[name] = NO_CALL if technology is None else out.call_of(changed, name, technology)
            changed.stats = self.statistics(allele, list(changed.resolved.items()))
        out.rejected = {(place, name) for place, _, name in carried}
        return out

    def statistics(self, allele, calls):
        """Numbers of an allele among samples, as pairs of a name and a call."""
        ac = sum(c.own for _, c in calls)
        an = sum(c.own + c.other for _, c in calls)
        test = [0, 0, 0]
        for name, call in calls:
            hemizygous = self.sex[name] == "M" and self.haploid_x(allele)
            if call.own + call.other == 2 and not call.star and not call.unknown and not hemizygous:
                test[call.own] += 1
        return {
            "ac": ac, "an": an, "af": Fraction(ac, an) if an else None,
            "carriers": sum(c.own > 0 for _, c in calls),
            "hets": sum(is_het(c) for _, c in calls),
            "homs": sum(is_hom(c) for _, c in calls),
            "hwe": hardy_weinberg_mid_p(*test) if sum(test) else None,
        }

    @staticmethod
    def haploid_x(allele):
        return bare(allele.chrom) == "X" and not any(s < allele.pos <= e for s, e in PAR_X)

    def has_copy(self, name, allele):
        """Whether a person has the chromosome at all."""
        return not (bare(allele.chrom) == "Y" and self.sex[name] == "F")

    # Annotation

    def add_annotation(self, vcf):
        names = None
        with open(vcf) as lines:
            for line in lines:
                if line.startswith("##INFO=<ID=CSQ,"):
                    names = line.split("Format: ")[1].split('"')[0].split("|")
        extra = [n for n in names if n not in BASE_FIELDS]
        described = {}
        rows = read_vcf(vcf)
        next(rows)
        for chrom, pos, _, ref, alts, _, _, info in (row[:8] for row in rows):
            entries = [e.split("|") for e in split_info(info).get("CSQ", "").split(",") if e]
            entries = [dict(zip(names, e)) for e in entries]
            for number, alt in enumerate(alts.split(","), 1):
                key = (chrom, *normalise(int(pos), ref, alt))
                own = [e for e in entries if e["ALLELE_NUM"] == str(number)]
                described.setdefault(key, []).extend(own)
        values = {n: {v for own in described.values() for e in own for v in parts(e.get(n))} for n in extra}
        # A field is numeric if all its values are numbers.
        for name, seen in values.items():
            numeric = seen and all(as_number(v) is not None for v in seen)
            (self.numeric_fields if numeric else self.text_fields).add(name)
        for key, own in described.items():
            if key in self.alleles:
                self.alleles[key].entries = self._unite(own)

    def _unite(self, transcripts):
        genes = {}
        for t in transcripts:
            symbol, identifier = (next(parts(t.get(n)), None) for n in ("SYMBOL", "Gene"))
            entry = genes.setdefault((symbol or identifier, identifier), Entry(symbol or identifier, identifier))
            impact = next(parts(t["IMPACT"]), None)
            entry.impact = highest(IMPACTS, entry.impact, impact)
            lof = next(parts(t["LoF"]), None)
            entry.lof = highest(LOFS, entry.lof, lof if lof in (None, "HC") else "LC")
            entry.effect.update(parts(t["Consequence"]))
            for name in self.numeric_fields:
                found = [as_number(v) for v in parts(t.get(name))]
                found += [entry.numbers[name]] if name in entry.numbers else []
                if found:
                    entry.numbers[name] = max(found)
            for name in self.text_fields:
                entry.texts.setdefault(name, set()).update(parts(t.get(name)))
        return [genes[k] for k in sorted(genes, key=lambda k: (k[0] or "", k[1] or ""))]

    # Attributes, coverage and regions

    def add_attributes(self, table):
        with open(table) as lines:
            header = next(lines).rstrip("\n").split("\t")
            for line in lines:
                name, *cells = line.rstrip("\n").split("\t")
                if name not in self.sex:
                    continue  # only one technology was loaded
                for column, cell in zip(header[1:], cells):
                    if cell not in MISSING_CELLS:
                        self.attributes.setdefault(column, {})[name] = cell

    def attribute(self, column):
        """Values of a column by sample, or `None` if no sample has it."""
        if column == "sex":
            codes = {"M": "1", "F": "2"}
            return {n: codes[s] for n, s in self.sex.items() if s in codes}
        return self.attributes.get(column)

    def add_coverage(self, listing, levels, targets=False):
        tracks = {}  # samples can share a file
        with open(listing) as lines:
            for line in lines:
                name, path = line.rstrip("\n").split("\t")
                path = os.path.join(os.path.dirname(listing), path)
                if path not in tracks:
                    tracks[path] = Track(path, None if targets else levels)
                self.coverage[name] = tracks[path]


def parts(text):
    """The values of an annotation cell, which are separated by `&`."""
    return (v for v in (text or "").split("&") if v not in ("", ".", "-"))


def as_number(text):
    try:
        return Fraction(text)
    except ValueError:
        return None


def highest(order, *values):
    values = [v for v in values if v is not None]
    return max(values, key=order.index) if values else None


def is_het(call):
    return call.own == 1 and call.other > 0


def is_hom(call):
    return call.own > 0 and call.other == 0 and call.unknown == 0


def hardy_weinberg_mid_p(hom_ref, het, hom_alt):
    """Sum of the probabilities of all outcomes that are less likely than the observed one, and half of
    those that are as likely, which includes the observed one."""
    rare = 2 * min(hom_ref, hom_alt) + het
    people = hom_ref + het + hom_alt
    weights = {}
    for hets in range(rare % 2, rare + 1, 2):
        low = (rare - hets) // 2
        high = people - hets - low
        # people! / (low! hets! high!) * 2^hets, with integers only
        weights[hets] = 2**hets * choose(people, low) * choose(people - low, hets) if high >= 0 else 0
    observed = weights[het]
    total = sum(weights.values())
    below = sum(w for w in weights.values() if w < observed)
    ties = sum(w for w in weights.values() if w == observed)
    return Fraction(2 * below + ties, 2 * total)


def choose(n, k):
    out = 1
    for i in range(k):
        out = out * (n - i) // (i + 1)
    return out


class Regions:
    """0-based half-open intervals; they can overlap and need no order."""

    def __init__(self, path):
        self.intervals = {}
        with open(path) as lines:
            for line in lines:
                line = line.rstrip("\r\n")
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                chrom, start, end = line.split("\t")[:3]
                self.intervals.setdefault(bare(chrom), []).append((int(start), int(end)))

    def overlaps(self, chrom, start, end, padding=0):
        own = self.intervals.get(bare(chrom), ())
        return any(s - padding < end and start < e + padding for s, e in own)


class Track:
    """Depth of one sample. `levels` is `None` for target regions, which reach every level."""

    def __init__(self, path, levels):
        self.levels = levels
        self.blocks = {}
        self.known = {}  # answers of `reaches`
        with open(path) as lines:
            for line in lines:
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                cells = line.rstrip("\n").split("\t")
                depth = None if levels is None else int(cells[3].split(":")[0])
                self.blocks.setdefault(bare(cells[0]), []).append((int(cells[1]), int(cells[2]), depth))
        self.starts = {}
        for chrom, blocks in self.blocks.items():
            blocks.sort()
            self.starts[chrom] = [b[0] for b in blocks]

    def reaches(self, chrom, pos, level):
        """Whether the base at the 1-based position has at least the depth `level`."""
        key = (chrom, pos, level)
        if key not in self.known:
            self.known[key] = self._reaches(*key)
        return self.known[key]

    def _reaches(self, chrom, pos, level):
        chrom, at = bare(chrom), pos - 1
        if self.levels is None:
            return any(s <= at < e for s, e, _ in self.blocks.get(chrom, ()))
        index = bisect.bisect_right(self.starts.get(chrom, []), at) - 1
        if index < 0:
            return False
        _, end, depth = self.blocks[chrom][index]
        return at < end and depth >= level


def load(directory, technologies=("wgs", "wes")):
    """The cohort that make_cohort.py wrote to `directory`."""
    at = lambda name: os.path.join(directory, name)
    cohort = Cohort()
    cohort.directory = directory
    for name in technologies:
        cohort.add_genotypes(at(f"{name}.vcf"), at(f"{name}.map.tsv"), f"srs-{name}")
    cohort.resolve()
    cohort.add_annotation(at("annotation.vcf"))
    cohort.add_attributes(at("samples.tsv"))
    cohort.add_coverage(at("coverage.tsv"), (10, 20))
    cohort.add_coverage(at("coarse.tsv"), (10,))
    cohort.add_coverage(at("targets.tsv"), None, targets=True)
    for name in ("exome", "panel"):
        cohort.regions["exome_v8" if name == "exome" else name] = Regions(at(f"{name}.bed"))
    return cohort
