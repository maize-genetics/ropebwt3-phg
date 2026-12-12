#!/usr/bin/env python3
"""Test harness: unittest cases that record (expected, measured), and a runner that prints one table.

    harness.py [--fast | --all] [-k SUBSTRING] [--tsv FILE]

--fast  tiers 1 and 2 (unit fixtures, invariants);  --all  adds tier 3 (simulated panel, mutation tests, private pilot).
The modules also run under `python3 -m unittest` or pytest from this directory.
Exit status 1 when a test fails or errors, or when a test marked as a known issue passes (remove the mark then).
"""
import argparse, functools, os, sys, time, unittest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

FAST = ["test_tier1_units", "test_tier2_invariants"]
SLOW = ["test_tier3_sim", "test_tier3_contig", "test_tier3_mutations", "test_tier3_private"]


class Base(unittest.TestCase):
    """One test method = one row of the table. Call self.check(expected, measured, ok) (may be called several times;
    the first failing call, else the last call, is shown)."""
    longMessage = False

    def check(self, expected, measured, ok):
        if not getattr(self, "_failed", False): self._row = (str(expected), str(measured))
        if not ok:
            self._failed = True
            self.fail(f"expected {expected}; measured {measured}")

    def ge(self, what, value, bound, fmt="%.3f"):
        self.check(f"{what} >= {fmt % bound}", fmt % value, value >= bound)

    def le(self, what, value, bound, fmt="%.3f"):
        self.check(f"{what} <= {fmt % bound}", fmt % value, value <= bound)

    def within(self, what, value, lo, hi, fmt="%.3f"):
        self.check(f"{what} in [{fmt % lo}, {fmt % hi}]", fmt % value, lo <= value <= hi)


def known_issue(note):
    """Mark a test that documents a disagreement between the documented behaviour and the code: it is expected to
    fail, the table shows the note, and the suite turns red when it starts passing (so the mark gets removed)."""
    def deco(fn):
        @functools.wraps(fn)
        def wrapper(self, *a, **k):
            self._note = note
            return fn(self, *a, **k)
        return unittest.expectedFailure(wrapper)
    return deco


class TableResult(unittest.TestResult):
    def __init__(self, *a, **k):
        super().__init__(*a, **k); self.rows = []; self.t0 = {}

    def startTest(self, test):
        super().startTest(test); self.t0[test.id()] = time.time()

    def _add(self, test, status, detail=""):
        exp, meas = getattr(test, "_row", ("", ""))
        note = getattr(test, "_note", "")
        if not meas and detail: meas = detail.strip().splitlines()[-1][:200]
        name = test.id().replace("test_", "", 1) if isinstance(test, unittest.TestCase) else str(test)
        self.rows.append((name, exp, meas, status, note, time.time() - self.t0.get(test.id(), time.time())))
        if self.verbose: print(f"  {status:5s} {name}", flush=True)

    def addSuccess(self, test): super().addSuccess(test); self._add(test, "pass")
    def addFailure(self, test, err): super().addFailure(test, err); self._add(test, "FAIL", self.failures[-1][1])
    def addError(self, test, err): super().addError(test, err); self._add(test, "ERROR", self.errors[-1][1])
    def addSkip(self, test, reason): super().addSkip(test, reason); test._row = ("", reason); self._add(test, "skip")
    def addExpectedFailure(self, test, err): super().addExpectedFailure(test, err); self._add(test, "xfail")
    def addUnexpectedSuccess(self, test): super().addUnexpectedSuccess(test); self._add(test, "XPASS")


def print_table(rows, out=sys.stdout):
    def cut(s, n): s = " ".join(str(s).split()); return s if len(s) <= n else s[:n - 1] + "~"
    tab = [("test", "expected", "measured", "result")] + [(cut(n, 62), cut(e, 70), cut(m, 60), s) for n, e, m, s, note, t in rows]
    w = [max(len(r[i]) for r in tab) for i in range(4)]
    for i, r in enumerate(tab):
        out.write("  ".join(c.ljust(w[j]) for j, c in enumerate(r)).rstrip() + "\n")
        if i == 0: out.write("  ".join("-" * x for x in w) + "\n")
    notes = [(n, note) for n, e, m, s, note, t in rows if note]
    if notes:
        out.write("\nKnown issues (tests written from the documented behaviour, expected to fail until the code or the documentation changes):\n")
        for n, note in notes: out.write(f"  {n}: {note}\n")


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(); g.add_argument("--fast", action="store_true"); g.add_argument("--all", action="store_true")
    ap.add_argument("-k", default="", help="only tests whose id contains this"); ap.add_argument("--tsv", default="")
    ap.add_argument("-v", action="store_true", help="print each test as it finishes")
    a = ap.parse_args()
    mods = FAST + (SLOW if a.all else [])
    suite = unittest.TestSuite(); loader = unittest.TestLoader()
    def flat(s):
        for t in s:
            if isinstance(t, unittest.TestSuite): yield from flat(t)
            else: yield t
    for m in mods:
        for t in flat(loader.loadTestsFromName(m)):
            if a.k in t.id(): suite.addTest(t)
    res = TableResult(); res.verbose = a.v; t0 = time.time()
    suite.run(res)
    print_table(res.rows)
    if a.tsv:
        with open(a.tsv, "w") as f:
            f.write("test\texpected\tmeasured\tresult\tnote\tseconds\n")
            for r in res.rows: f.write("\t".join(" ".join(str(x).split()) for x in r[:5]) + f"\t{r[5]:.2f}\n")
    for kind, lst in (("FAIL", res.failures), ("ERROR", res.errors)):
        for t, tb in lst: sys.stderr.write(f"\n{kind} {t.id() if hasattr(t, 'id') else t}\n{tb}")
    c = {}
    for r in res.rows: c[r[3]] = c.get(r[3], 0) + 1
    bad = c.get("FAIL", 0) + c.get("ERROR", 0) + c.get("XPASS", 0)
    print(f"\n{len(res.rows)} tests in {time.time() - t0:.1f} s: " + ", ".join(f"{v} {k}" for k, v in sorted(c.items())) + (" -- RED" if bad else " -- green"))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
