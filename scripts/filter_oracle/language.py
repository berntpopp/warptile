"""Reads expressions of the filter language (docs/spec/filter-language.md) and checks them.

The result is a tree of tuples whose first item is the kind of the node:

("and", nodes) ("or", nodes) ("not", node)
("is", field, op, value)          value: Fraction for numbers, rank for ordered lists, otherwise text
("in", field, values)
("missing", field)
("flag", name)                    genotype flags
("bed", Regions, padding)
("samples", function, Samples, op, number)
"""
import os, re
from fractions import Fraction
from itertools import product

from model import IMPACTS, LOFS, TECHNOLOGIES, Regions, bare, reading

NUMBER, TEXT, ORDERED, FIXED, SET, CHROM = "number", "text", "ordered list", "fixed list", "set", "contig"
SITE_FIELDS = {"chrom": CHROM, "ref": TEXT, "alt": TEXT, "pos": NUMBER, "type": FIXED, "ac": NUMBER, "an": NUMBER,
               "af": NUMBER, "carriers": NUMBER, "hets": NUMBER, "homs": NUMBER, "hwe": NUMBER, "gene": TEXT,
               "gene_id": TEXT, "impact": ORDERED, "lof": ORDERED, "effect": SET}
VALUES = {"type": ["snv", "mnv", "ins", "del", "complex", "symbolic"], "impact": IMPACTS, "lof": LOFS}
FLAGS = ("carrier", "het", "hom", "noncarrier", "called", "nocall", "pass")
GENOTYPE_FIELDS = ("gq", "depth", "dp", "ad", "ab")
LARGEST_DEPTH = 255  # what the profile biobank-dual stores for this and every larger DP
GQ_LEVELS = (5, 10, 15, 20, 25, 30, 40, 50, 60)
CALLS = ("missing", "rare", "in_bed", "any", "all", "none")
COUNTS = ("count", "frac")
NUMBERS = ("ac", "an", "af", "hwe", "callrate")  # of a group; most are fields, too
GROUPS = ("everyone", "cases", "controls", "tested", "tested_cases", "tested_controls")
WORDS = {"and", "or", "not", "in", "callrate", *CALLS, *COUNTS}
FLIPPED = {"<": ">", "<=": ">=", ">": "<", ">=": "<=", "==": "==", "!=": "!="}
# Terms that VEP and SnpEff write; those of the loaded annotation are accepted as well.
EFFECTS = set("""transcript_ablation splice_acceptor_variant splice_donor_variant stop_gained frameshift_variant
stop_lost start_lost transcript_amplification feature_elongation feature_truncation inframe_insertion
inframe_deletion missense_variant protein_altering_variant splice_donor_5th_base_variant splice_region_variant
splice_donor_region_variant splice_polypyrimidine_tract_variant incomplete_terminal_codon_variant
start_retained_variant stop_retained_variant synonymous_variant coding_sequence_variant mature_miRNA_variant
5_prime_UTR_variant 3_prime_UTR_variant non_coding_transcript_exon_variant intron_variant
NMD_transcript_variant non_coding_transcript_variant coding_transcript_variant upstream_gene_variant
downstream_gene_variant TFBS_ablation TFBS_amplification TF_binding_site_variant regulatory_region_ablation
regulatory_region_amplification regulatory_region_variant intergenic_variant sequence_variant""".split())
NUMBER_TEXT = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?\Z")
TOKEN = re.compile(r"""\s+ | \#[^\n]* | (?P<string>"[^"\n]*"|'[^'\n]*') | `(?P<quoted>[^`\n]+)`
    | @(?P<file>"[^"\n]+"|'[^'\n]+'|[^\s(),"'`@#]+) | (?P<op>==|!=|<=|>=|<|>)
    | (?P<mark>[(),]) | (?P<word>[A-Za-z0-9_.:\-]+)""", re.X)
HINTS = {"&": "and", "|": "or", "!": "not", "=": "=="}

reading("quality-alone", "`count(cases, gq >= 20)` is an error like `not (gq < 20)`, which means the same: both need "
        "the quality of samples without the allele. A condition is refused if it can hold or not for a genotype "
        "without the allele, depending on gq or pass there.")
reading("effect-names", "`effect` takes the terms of VEP and those of the annotation; others are errors.")
reading("missing-genotype-fields", "`missing(gq)` and `rare(gq, L)` are accepted together with `carrier`; "
        "`missing(depth)` holds for samples without coverage data.")
reading("sex", "The attribute `sex` is 1 for men and 2 for women, as in the sample table of `gwas`.")
reading("attributes", "An attribute is a number if all its values are, and text otherwise. Text has no order.")
reading("technology-size", "`frac` and `all` with a technology still divide by all samples of the group with a "
        "copy of the locus, as samples without the technology `have no call`.")
reading("empty-all", "`all` is unknown, like `frac`, if no sample of the group has a copy of the locus.")


class FilterError(Exception):
    """The expression is not valid."""

    def __init__(self, message, position=None):
        super().__init__(message if position is None else f"at {position + 1}: {message}")


class Samples:
    """The arguments of `count` and its relatives."""

    def __init__(self, names, condition, technology):
        self.names, self.condition, self.technology = names, condition, technology
        self.levels = sorted({n[3] for n in walk(condition) if n[:2] == ("is", "depth")})
        self.uses_depth = any(n[0] in ("is", "missing") and n[1] == "depth" for n in walk(condition))
        self.memo = {}


def walk(node):
    yield node
    if node[0] in ("and", "or"):
        for part in node[1]:
            yield from walk(part)
    elif node[0] == "not":
        yield from walk(node[1])


def tokens_of(text):
    out, at = [], 0
    while at < len(text):
        found = TOKEN.match(text, at)
        if not found:
            char = text[at]
            hint = f"; write `{HINTS[char]}`" if char in HINTS else ""
            raise FilterError(f"unexpected {char!r}{hint}", at)
        if found.lastgroup:
            value = found[found.lastgroup]
            if found.lastgroup == "string" or (found.lastgroup == "file" and value[0] in "'\""):
                value = value[1:-1]
            out.append((found.lastgroup, value, at))
        at = found.end()
    out.append(("end", "", len(text)))
    return out


def split_definition(text):
    """NAME and EXPR of `NAME=EXPR`."""
    name, sep, body = text.partition("=")
    name = name.strip()
    if not sep or not re.fullmatch(r"[A-Za-z0-9_.:\-]+", name) or NUMBER_TEXT.match(name) or not body.strip():
        raise FilterError(f"{text!r} is not NAME=EXPR")
    return name, body


def read_definitions(path):
    """`NAME = EXPR` per line; an indented line continues the previous one."""
    found = []
    with open(path) as lines:
        for line in lines:
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            if line[0].isspace() and found:
                found[-1] += "\n" + line
            else:
                found.append(line)
    return found


class Language:
    """The names that an expression can use: fields of a cohort, groups and definitions."""

    def __init__(self, cohort, groups=(), definitions=(), tested=None):
        """`tested` has the names of the groups about an association test and their samples."""
        self.cohort, self.tested = cohort, tested or {}
        self.fields = dict(SITE_FIELDS)
        for names, kind in ((cohort.numeric_fields, NUMBER), (cohort.text_fields, SET)):
            for name in names:
                self.fields.setdefault(name, kind)
        self.effects = EFFECTS | {t for a in cohort.alleles.values() for e in a.entries for t in e.effect}
        self.definitions = {}
        for name, body in map(split_definition, definitions):
            if name in SITE_FIELDS or name in FLAGS or name in GENOTYPE_FIELDS or name in WORDS:
                raise FilterError(f"a definition cannot have the name {name!r}")
            if name in self.definitions:
                raise FilterError(f"{name!r} is defined twice")
            self.definitions[name] = body
        for name in self.definitions:
            self.check_cycles(name, ())
        self.groups = {}
        for name, body in map(split_definition, groups):
            if name in GROUPS or name in self.groups:
                raise FilterError(f"the group {name!r} exists already")
            self.groups[name] = Parser(self, body, "attribute").whole()

    def where(self, node):
        return [s for s in self.cohort.samples if self.attribute_holds(node, s) is True]

    def check_cycles(self, name, above):
        if name in above:
            raise FilterError(f"the definition {name!r} refers to itself")
        for kind, word, _ in tokens_of(self.definitions[name]):
            if kind == "word" and word in self.definitions:
                self.check_cycles(word, above + (name,))

    def parse(self, text):
        return Parser(self, text, "site").whole()

    # Groups

    def attribute_kind(self, name):
        values = self.cohort.attribute(name)
        if values is None:
            return None
        return NUMBER if all(NUMBER_TEXT.match(v) for v in values.values()) else TEXT

    def attribute_holds(self, node, sample):
        def atom(node):
            if node[0] == "group":
                return self.belongs(node[1], sample)
            cell = self.cohort.attribute(node[1]).get(sample)
            if node[0] == "missing":
                return cell is None
            if cell is None:
                return None
            if self.attribute_kind(node[1]) == NUMBER:
                cell = Fraction(cell)
            return compare(cell, node[2], node[3]) if node[0] == "is" else cell in node[2]
        return kleene(node, atom)

    def belongs(self, name, sample):
        """Whether a sample is in a group; `None` if that is not known."""
        if name in self.groups:
            return self.attribute_holds(self.groups[name], sample)
        if name in ("cases", "controls"):
            both = [sample in self.named_group(n, None) for n in ("cases", "controls")]
            return both[name == "controls"] if any(both) else None
        return True

    def named_group(self, name, at):
        if name in self.groups:
            return self.where(self.groups[name])
        if name in self.tested:
            return self.tested[name]
        if name in GROUPS[3:]:
            raise FilterError(f"{name} is about an association test", at)
        if name == "everyone":
            return list(self.cohort.samples)
        if name in ("cases", "controls"):
            cells = {s: v.lower() for s, v in (self.cohort.attribute("status") or {}).items()}
            codes = {"case": "1", "control": "0"}
            cells = {s: Fraction(codes.get(v, v)) for s, v in cells.items() if NUMBER_TEXT.match(codes.get(v, v))}
            if not cells:
                raise FilterError("the sample table has no status", at)
            shift = 1 if 2 in cells.values() else 0  # PLINK writes 2 for cases and 1 for controls
            wanted = (1 if name == "cases" else 0) + shift
            return [s for s in self.cohort.samples if cells.get(s) == wanted]
        raise FilterError(f"unknown group {name!r}", at)


def compare_least(least, op, limit):
    """Comparison of a number that is only known to be at least `least`; `None` if this does not decide."""
    if least > limit:
        return op in (">", ">=", "!=")
    return {">=": True, "<": False}.get(op) if least == limit else None


def compare(a, op, b):
    return {"==": a == b, "!=": a != b}[op] if op in ("==", "!=") else \
        {"<": a < b, "<=": a <= b, ">": a > b, ">=": a >= b}[op]


def kleene(node, atom):
    """True, False or None for unknown."""
    if node[0] == "not":
        value = kleene(node[1], atom)
        return None if value is None else not value
    if node[0] in ("and", "or"):
        decisive = node[0] == "or"
        unknown = False
        for part in node[1]:
            value = kleene(part, atom)
            if value is decisive:
                return decisive
            unknown |= value is None
        return None if unknown else not decisive
    return atom(node)


def possible(node, values):
    """All values that a condition can have if each atom has any of its `values`."""
    if node[0] == "not":
        return {None if v is None else not v for v in possible(node[1], values)}
    if node[0] in ("and", "or"):
        found = {node[0] == "and"}
        for part in node[1]:
            own = possible(part, values)
            found = {kleene((node[0], [a, b]), lambda v: v[0]) for a in map(as_atom, found) for b in map(as_atom, own)}
        return found
    return values(node)


def as_atom(value):
    return (value,)


class Parser:
    def __init__(self, language, text, context):
        self.language, self.context = language, context
        self.tokens, self.at = tokens_of(text), 0

    # Tokens

    def peek(self, ahead=0):
        return self.tokens[min(self.at + ahead, len(self.tokens) - 1)]

    def next(self):
        token = self.peek()
        self.at += 1
        return token

    def accept(self, value, kind="mark"):
        if self.peek()[:2] == (kind, value):
            self.at += 1
            return True
        return False

    def expect(self, value):
        if not self.accept(value):
            self.fail(f"expected {value!r}, found {self.peek()[1] or 'the end'!r}")

    def fail(self, message, token=None):
        raise FilterError(message, (token or self.peek())[2])

    # Expressions

    def whole(self):
        node = self.expr()
        if self.peek()[0] != "end":
            self.fail(f"unexpected {self.peek()[1]!r}")
        return node

    def expr(self):
        parts = [self.conjunction()]
        while self.accept("or", "word"):
            parts.append(self.conjunction())
        return parts[0] if len(parts) == 1 else ("or", parts)

    def conjunction(self):
        parts = [self.negation()]
        while self.accept("and", "word"):
            parts.append(self.negation())
        return parts[0] if len(parts) == 1 else ("and", parts)

    def negation(self):
        return ("not", self.primary()) if self.accept("not", "word") else self.primary()

    def kind_of(self, token):
        """Type of the field that a token names, or `None`."""
        kind, name, _ = token
        if kind not in ("word", "quoted"):
            return None
        if self.context == "genotype":
            return NUMBER if name in GENOTYPE_FIELDS else None
        if self.context == "attribute":
            return self.language.attribute_kind(name)
        return self.language.fields.get(name)

    def primary(self):
        token = self.peek()
        kind, word, _ = token
        if self.accept("("):
            node = self.expr()
            self.expect(")")
            return node
        if kind == "word" and (word in WORDS or word in NUMBERS and self.peek(1)[:2] == ("mark", "(")):
            return self.function()
        if self.kind_of(token):
            return self.comparison()
        if kind == "word" and self.context == "genotype" and word in FLAGS:
            self.next()
            return ("flag", word)
        if kind == "word" and self.context != "attribute" and word in self.language.definitions:
            self.next()
            return Parser(self.language, self.language.definitions[word], self.context).whole()
        if kind == "word" and self.context == "attribute" and (word in self.language.groups or word in GROUPS[:3]):
            self.next()
            self.language.named_group(word, token[2])  # which can be an error
            return ("group", word)
        if kind in ("word", "string") and self.peek(1)[0] == "op" and self.kind_of(self.peek(2)):
            return self.chain()
        if kind in ("word", "quoted"):
            self.fail(f"unknown name {word!r}")
        self.fail(f"expected a condition, found {word or 'the end'!r}")

    def function(self):
        token = self.next()
        name = token[1]
        if name not in CALLS and name not in COUNTS and name not in NUMBERS:
            self.fail(f"unexpected {name!r}", token)
        if self.context != "site" and name not in ("missing", "rare"):
            self.fail(f"{name!r} cannot be used here", token)
        self.expect("(")
        if name in ("missing", "rare"):
            field = self.next()
            kind = self.kind_of(field)
            if not kind:
                self.fail(f"unknown field {field[1]!r}", field)
            node = ("missing", field[1])
            if name == "rare":
                self.expect(",")
                limit = self.next()
                node = ("or", [self.check(field, kind, "<", limit), node])
            self.expect(")")
            return node
        if name == "in_bed":
            return self.in_bed()
        samples = self.samples(name in NUMBERS)
        self.expect(")")
        if name in ("any", "all", "none"):
            function, op, number = {"any": ("count", ">=", 1), "none": ("count", "==", 0),
                                    "all": ("frac", "==", 1)}[name]
            return ("samples", function, samples, op, Fraction(number))
        op = self.next()
        if op[0] != "op":
            self.fail(f"{name}(...) must be compared with a number", op)
        return ("samples", name, samples, op[1], self.number(self.next()))

    def in_bed(self):
        token = self.next()
        if token[0] == "file":
            path = os.path.join(self.language.cohort.directory, token[1])
            if not os.path.exists(path):
                self.fail(f"there is no file {token[1]!r}", token)
            regions = Regions(path)
        elif token[0] == "word" and token[1] in self.language.cohort.regions:
            regions = self.language.cohort.regions[token[1]]
        else:
            self.fail(f"unknown region set {token[1]!r}", token)
        padding = 0
        if self.accept(","):
            token = self.next()
            padding = self.number(token)
            if padding < 0 or padding.denominator != 1:
                self.fail("the padding is a whole number of bases", token)
        self.expect(")")
        return ("bed", regions, int(padding))

    def comparison(self):
        field = self.next()
        kind = self.kind_of(field)
        negated = self.accept("not", "word")
        if self.accept("in", "word"):
            node = ("in", field[1], self.values(field, kind))
            return ("not", node) if negated else node
        op = self.next()
        if negated or op[0] != "op":
            self.fail(f"the field {field[1]!r} must be compared with a value", op)
        node = self.check(field, kind, op[1], self.next())
        if self.peek()[0] == "op":
            self.fail("a chain begins with a value, as in 0.001 <= af < 0.01")
        return node

    def chain(self):
        low, first, field, second = (self.next() for _ in range(4))
        if second[0] != "op":
            self.fail(f"write the field first: {field[1]} {FLIPPED[first[1]]} {low[1]}", first)
        if first[1][0] != second[1][0] or first[1] in ("==", "!="):
            self.fail("both comparisons of a chain must have the same direction", second)
        kind = self.kind_of(field)
        return ("and", [self.check(field, kind, FLIPPED[first[1]], low),
                        self.check(field, kind, second[1], self.next())])

    # Values

    def number(self, token):
        if token[0] != "word" or not NUMBER_TEXT.match(token[1]):
            self.fail(f"expected a number, found {token[1] or 'the end'!r}", token)
        return Fraction(token[1])

    def value(self, field, kind, token):
        name = field[1]
        if kind == NUMBER:
            return self.number(token)
        if token[0] not in ("word", "string"):
            self.fail(f"expected a value, found {token[1] or 'the end'!r}", token)
        if token[0] == "word" and token[1] in WORDS:
            self.fail(f"{token[1]!r} is a word of the language; put it in quotes", token)
        if name in VALUES and self.context == "site":
            if token[1] not in VALUES[name]:
                self.fail(f"{name} is one of {', '.join(VALUES[name])}, not {token[1]!r}", token)
            return VALUES[name].index(token[1]) if kind == ORDERED else token[1]
        if name == "effect" and self.context == "site" and token[1] not in self.language.effects:
            self.fail(f"unknown effect {token[1]!r}", token)
        return bare(token[1]) if kind == CHROM else token[1]

    def check(self, field, kind, op, token):
        """A comparison, if the field allows it."""
        name = field[1]
        if kind not in (NUMBER, ORDERED) and op not in ("==", "!="):
            self.fail(f"{name} is a {kind} and has no order", field)
        value = self.value(field, kind, token)
        if self.context == "genotype":
            if name == "gq" and (op not in (">=", "<") or value not in GQ_LEVELS):
                self.fail(f"gq can be compared with >= and < and {', '.join(map(str, GQ_LEVELS))}", field)
            if name == "depth" and op != ">=":
                self.fail("depth can be compared with >= only", field)
            if name == "ab" and not 0 <= value <= 1:
                self.fail("ab is a fraction from 0 to 1", field)
            if name == "dp" and self.language.cohort.rounded and compare_least(LARGEST_DEPTH, op, value) is None:
                self.fail(f"a DP above {LARGEST_DEPTH} is not stored", field)
        return ("is", name, op, value)

    def values(self, field, kind):
        if self.context == "genotype":
            self.fail(f"{field[1]} cannot be compared with a list", field)
        if self.peek()[0] == "file":
            token = self.next()
            path = os.path.join(self.language.cohort.directory, token[1])
            if not os.path.exists(path):
                self.fail(f"there is no file {token[1]!r}", token)
            with open(path) as lines:
                lines = [line.strip() for line in lines]
            found = [("word" if kind == NUMBER else "string", line, token[2])
                     for line in lines if line and not line.startswith("#")]
            if not found:
                self.fail(f"the file {token[1]!r} has no values", token)
        else:
            self.expect("(")
            found = [self.next()]
            while self.accept(","):
                found.append(self.next())
            self.expect(")")
        return {self.value(field, kind, token) for token in found}

    # Samples

    def samples(self, all_called=False):
        """Group, condition and technology. `all_called` is for functions without a condition."""
        token = self.peek()
        cohort = self.language.cohort
        ends = (("mark", ","), ("mark", ")"))
        if token[0] == "string" and self.peek(1)[:2] in ends:
            self.next()
            if token[1] not in cohort.sex:
                self.fail(f"unknown sample {token[1]!r}", token)
            names = [token[1]]
        elif token[0] == "word" and self.peek(1)[:2] in ends:
            self.next()
            names = self.language.named_group(token[1], token[2])
        else:
            self.context, outside = "attribute", self.context
            node = self.comparison() if self.kind_of(token) else self.chain() if self.kind_of(self.peek(2)) \
                else self.fail(f"unknown attribute {token[1]!r}")
            self.context = outside
            names = self.language.where(node)
        if not names:
            self.fail("the group is empty", token)
        start = self.peek()
        condition = ("flag", "called")
        if not all_called:
            self.expect(",")
            start = self.peek()
            self.context, outside = "genotype", self.context
            condition = self.expr()
            self.context = outside
        technology = None
        if self.accept(","):
            word = self.next()
            technology = word[1]
            if technology not in TECHNOLOGIES:
                self.fail(f"unknown technology {technology!r}", word)
            if not cohort.technologies.get(technology, set()) & set(names):
                self.fail(f"no sample of the group has {technology}", word)
        samples = Samples(names, condition, technology)
        self.check_condition(samples, start)
        return samples

    @staticmethod
    def uses_gq(condition, depths):
        """Whether the quality of any carrier changes whether it is counted."""
        for flags in (("called", "carrier", "het"), ("called", "carrier", "hom"), ("called", "carrier")):
            for passed, *chosen in product((True, False), repeat=len(depths) + 1):
                def atom(node, gq):
                    if node[0] == "flag":
                        return passed if node[1] == "pass" else node[1] in flags
                    if node[1] == "gq":
                        if node[0] == "missing":
                            return gq is None
                        return None if gq is None else compare(gq, node[2], node[3])
                    return chosen[depths.index(node)]
                if len({kleene(condition, lambda n: atom(n, gq)) is True for gq in (None, 0, *GQ_LEVELS)}) > 1:
                    return True
        return False

    def check_condition(self, samples, token):
        """Refuses conditions that need values which are not stored."""
        condition, profile = samples.condition, self.language.cohort.profile
        atoms = {n for n in walk(condition) if n[0] in ("is", "missing") and n[1] in ("depth", "dp", "ad", "ab")}
        depths = [n for n in atoms if n[1] == "depth"]
        reads = [n for n in atoms if n[1] != "depth"]
        if reads and profile == "locus-gt":
            self.fail("the profile locus-gt has no dp, ad and ab", token)
        anything = {True, False, None}

        def outcomes(true_flags, given, quality):
            def values(node):
                if node[0] == "flag" and node[1] != "pass":
                    return {node[1] in true_flags}
                return given.get(node, quality)
            return possible(condition, values)

        for flags in (("called", "noncarrier"), ("nocall",)):
            known = reads if flags != ("nocall",) else []
            for chosen in product((True, False), repeat=len(depths) + len(known)):
                given = {n: {None} for n in reads}
                given.update((n, {v}) for n, v in zip(depths + known, chosen))
                found = outcomes(flags, given, anything)
                if True in found and len(found) > 1:
                    self.fail("gq and pass are known for carriers only; add `carrier and`", token)
        if profile == "locus-gt" and self.uses_gq(condition, depths):
            self.fail("the profile locus-gt has no gq of every call", token)
        if profile == "locus-bcf":
            for flags in (("called", "carrier", "het"), ("called", "carrier", "hom")):
                for chosen in product((True, False), repeat=len(depths)):
                    for quality in (True, False):
                        given = {n: anything for n in reads}
                        given.update((n, {v}) for n, v in zip(depths, chosen))
                        found = outcomes(flags, given, {quality})
                        if True in found and len(found) > 1:
                            self.fail("the profile locus-bcf has no dp, ad and ab of carriers", token)
        if samples.uses_depth:
            tracks = [self.language.cohort.coverage[n] for n in samples.names if n in self.language.cohort.coverage]
            if not tracks:
                self.fail("no sample of the group has coverage data", token)
            for level in samples.levels:
                if any(t.levels is not None and level not in t.levels for t in tracks):
                    self.fail(f"the depth {level} is not stored for every sample of the group", token)
