"""Tier 3c: private pilot hook. Runs run_all.sh on a real (private) data set and compares its scorecard row to bands.

Skipped unless the environment variable REGSNP_PRIVATE_PILOT names a directory that holds
  pilot.conf   KEY=VALUE lines (# comments): ASSEMBLIES, LIFT, LENS, REGIONS, GFF, FAI_DIR (the arguments of run_all.sh),
               optional SHARING, EXTRA (extra regsnp options), THREADS (default: the suite's), LABEL, OUT_DIR (default: the
               suite's temporary directory)
  bands.tsv    column <TAB> item <TAB> low <TAB> high [<TAB> anything]; column = a scorecard column name, item = which number
               of that cell (0 for the first; cells with several numbers such as ".12/.05 .10/.04" count left to right)
Nothing of the private data set is stored in the repository: inputs, bands and outputs stay in that directory or in
the temporary directory, and only the comparison is printed.
"""
import os, re, unittest
from harness import Base
import toylib


def read_conf(path):
    c = {}
    for l in open(path):
        l = l.split("#", 1)[0].strip()
        if "=" in l:
            k, v = l.split("=", 1); c[k.strip()] = v.strip().strip('"').strip("'")
    return c


def numbers(cell):
    return [float(x) for x in re.findall(r"(?<![\w.])-?(?:\d+\.?\d*|\.\d+)(?:[eE]-?\d+)?", cell)]


def compare(scorecard, bands):
    """(checked, [violations]) of the first data row of a scorecard file against a bands file."""
    x = open(scorecard).read().splitlines(); h = x[0].split("\t"); row = dict(zip(h, x[1].split("\t")))
    n = 0; bad = []
    for l in open(bands):
        f = l.rstrip("\n").split("\t")
        if l.startswith("#") or len(f) < 4 or f[0] == "column": continue
        col, item, lo, hi = f[0], int(f[1]), float(f[2]), float(f[3]); n += 1
        if col not in row: bad.append(f"{col}: no such column"); continue
        v = numbers(row[col])
        if item >= len(v): bad.append(f"{col}[{item}]: no value in '{row[col]}'")
        elif not lo <= v[item] <= hi: bad.append(f"{col}[{item}] = {v[item]:g} outside [{lo:g}, {hi:g}]")
    return n, bad


class PrivatePilot(Base):
    def test_private_pilot_scorecard_in_bands(self):
        d = os.environ.get("REGSNP_PRIVATE_PILOT", "")
        if not d: self.skipTest("REGSNP_PRIVATE_PILOT not set")
        conf, bands = os.path.join(d, "pilot.conf"), os.path.join(d, "bands.tsv")
        if not (os.path.exists(conf) and os.path.exists(bands)): self.skipTest("REGSNP_PRIVATE_PILOT has no pilot.conf + bands.tsv")
        c = read_conf(conf); miss = [k for k in ("ASSEMBLIES", "LIFT", "LENS", "REGIONS", "GFF", "FAI_DIR") if not c.get(k)]
        self.check("pilot.conf names ASSEMBLIES, LIFT, LENS, REGIONS, GFF, FAI_DIR", "missing: " + ", ".join(miss) if miss else "complete", not miss)
        out = c.get("OUT_DIR") or os.path.join(toylib.tmp_root(), "private_pilot")
        cmd = ["bash", os.path.join(toylib.HERE, "..", "run_all.sh"), "-a", c["ASSEMBLIES"], "-L", c["LIFT"], "-l", c["LENS"], "-b", c["REGIONS"], "-g", c["GFF"],
               "-F", c["FAI_DIR"], "-o", out, "-t", c.get("THREADS") or str(toylib.THREADS), "-B", toylib.BIN, "-n", c.get("LABEL", "pilot")]
        if c.get("SHARING"): cmd += ["-s", c["SHARING"]]
        if c.get("EXTRA"): cmd += ["-x", c["EXTRA"]]
        os.makedirs(out, exist_ok=True)
        toylib.sh(cmd, log=os.path.join(out, "run_all.log"))
        n, bad = compare(os.path.join(out, "scorecard.tsv"), bands)
        self.check(f"scorecard row of the private pilot inside its {n} bands", "all inside" if not bad else f"{len(bad)} outside: " + "; ".join(bad), n > 0 and not bad)


if __name__ == "__main__":
    unittest.main()
