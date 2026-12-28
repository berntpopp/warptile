"""Random phenotypes and covariates: phenotypes.py PEOPLE PREFIX writes PREFIX.{cov,q1,q10,cc,few}."""
import random
import sys

random.seed(3)
people, prefix = int(sys.argv[1]), sys.argv[2]
names = [f"P{i:06d}" for i in range(people)]


def table(suffix, columns, value):
    with open(f"{prefix}.{suffix}", "w") as out:
        out.write("#IID\t" + "\t".join(columns) + "\n")
        for name in names:
            out.write(name + "\t" + "\t".join(value() for _ in columns) + "\n")


def normal():
    return f"{random.gauss(0, 1):.6f}"


table("cov", [f"C{i}" for i in range(10)], normal)
table("q1", ["q0"], normal)
table("q10", [f"q{i}" for i in range(10)], normal)
table("cc", ["b"], lambda: str(int(random.random() < 0.1)))
table("few", ["b"], lambda: str(int(random.random() < 60 / people)))
