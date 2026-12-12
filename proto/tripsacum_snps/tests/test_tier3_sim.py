"""Tier 3a: the caller on a simulated panel with planted biology (simulate_panel.py), scored by score.py.

truth_* tests compare with the planted truth; bio_* tests compute a biological contrast from the caller's output and the
usual inputs alone. The tier 2 invariants are checked on this run too.
"""
import filecmp, unittest
from harness import Base, known_issue
import toylib, score
from toylib import run_regsnp
from test_tier2_invariants import InvariantMixin

KNOWN = {"truth_indel_mid_size_sensitivity": "indels of 20-45 bp are planted in otherwise ordinary sequence; the caller masks indels of 16-49 bp as "
                                             "diverged blocks (same issue as tier 1 mid_size_indels)"}


class SimPanel(Base):
    @classmethod
    def setUpClass(cls):
        cls.S = toylib.sim()

    def test_simulator_under_a_minute(self):
        t = self.S["seconds"]
        self.check("simulation < 60 s", f"simulate {t['simulate']:.1f} s, index + lift {t['panel']:.1f} s, caller twice {t['caller']:.1f} s", t["simulate"] < 60)

    def test_simulated_gene_models_valid(self):
        """The simulator's own promise: every CDS starts with ATG, ends with a stop, has no stop inside; introns are GT..AG."""
        sim = self.S["sim"]; bad = []; genes = score.read_gff(sim.gff)
        for gid, g in genes.items():
            ref = sim.ref[g["chrom"]]; cds = "".join(ref[s:e] for s, e in g["cds"]); intr = [ref[s:e] for s, e in g["introns"]]
            if g["strand"] == "-": cds = toylib.revcomp(cds); intr = [toylib.revcomp(x) for x in intr]
            aa = "".join(score.CODON[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))
            if len(cds) % 3 or not cds.startswith("ATG") or aa[-1] != "*" or "*" in aa[:-1] or any(x[:2] != "GT" or x[-2:] != "AG" for x in intr): bad.append(gid)
        self.check("160 gene models: ATG ... stop, no stop inside, introns GT..AG", f"{len(genes)} genes, {len(bad)} invalid {bad[:3]}", len(genes) == 160 and not bad)

    def test_div_rows_with_D(self):
        self.check(*score.truth_div_rows(self.S["ctx_div"]))

    def test_deterministic_1_and_8_threads(self):
        d = self.S["dir"]; a = self.S["ctx"].run.prefix; b = run_regsnp(d, "det1", threads=1); c = run_regsnp(d, "det8", threads=8)
        diff = [x + s for x, p in (("1thread", b), ("8threads", c)) for s in (".sites.tsv", ".geno.npy") if not filecmp.cmp(a + s, p + s, shallow=False)]
        self.check("sites and matrix byte-identical: 8 threads twice, 1 thread", "identical" if not diff else f"differ: {diff}", not diff)


def _metric(name):
    def test(self):
        self.check(*score.METRICS[name](self.S["ctx"]))
    test.__doc__ = score.METRICS[name].__doc__
    return known_issue(KNOWN[name])(test) if name in KNOWN else test


for _n in score.METRICS: setattr(SimPanel, "test_" + _n, _metric(_n))


class SimInvariants(InvariantMixin, Base):
    @classmethod
    def load(cls):
        S = toylib.sim()
        return S["ctx"].run, S["regions"], S["asm"]


if __name__ == "__main__":
    unittest.main()
