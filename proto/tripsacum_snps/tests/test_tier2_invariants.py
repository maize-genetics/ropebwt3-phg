"""Tier 2: invariants with zero tolerance (invariants.py) on the tier 1 runs, the self check, determinism.

The same invariants run on the simulated panel in test_tier3_sim.py and can be run on any run directory with
`invariants.py --prefix ...`.
"""
import filecmp, os, unittest
import numpy as np
from harness import Base, known_issue
import toylib, invariants
from toylib import write_fasta, read_fasta, build_panel, run_regsnp, Run, read_bed, read_assemblies


class InvariantMixin:
    """Shared: one test per invariant on the run returned by cls.load() -> (Run, regions, assemblies)."""

    @classmethod
    def setUpClass(cls):
        cls.run_, cls.regions, cls.asm = cls.load()
        cls.res = invariants.all_checks(cls.run_, cls.regions, cls.asm)

    def inv(self, name, what):
        n, bad = self.res[name]
        self.check(f"0 violations ({what})", f"{len(bad)} of {n}" + (f": {bad[0]}" if bad else ""), not bad and n > 0)

    def test_genotype_codes(self): self.inv("codes", "codes in -1, 0, 1, 2; counts agree")
    def test_reference_is_all_zero(self): self.inv("reference", "reference column 0, no calls, fully aligned")
    def test_rows_sorted_no_duplicates(self): self.inv("order", "rows sorted, unique keys")
    def test_rebuild_every_interval(self): self.inv("rebuild", "reference + calls spell the haplotype")
    def test_repeat_one_representation(self): self.inv("repeats", "same sequence, same calls in repeats")
    def test_joint_table_matches_calls(self): self.inv("joint", "joint table = per-haplotype calls + intervals")


class Tier1Run(InvariantMixin, Base):
    @classmethod
    def load(cls):
        T = toylib.tier1(); d = T["dir"]
        return T["run"], read_bed(os.path.join(d, "regions.bed")), read_assemblies(os.path.join(d, "assemblies.tsv"))


class Tier1RunDiv(InvariantMixin, Base):
    @classmethod
    def load(cls):
        T = toylib.tier1(); d = T["dir"]
        return T["run_div"], read_bed(os.path.join(d, "regions.bed")), read_assemblies(os.path.join(d, "assemblies.tsv"))


class SelfAndDeterminism(Base):
    @classmethod
    def setUpClass(cls):
        cls.T = toylib.tier1()

    def test_reference_against_itself(self):
        """A second copy of the reference under another name, in the panel beside one real haplotype."""
        T = self.T; d = os.path.join(toylib.tmp_root(), "selfcheck"); os.makedirs(d, exist_ok=True)
        write_fasta(os.path.join(d, "selfcopy.fa"), "selfcopy", T["ref"])
        with open(os.path.join(d, "assemblies.tsv"), "w") as f:
            f.write(f"{T['refname']}\t{os.path.join(T['dir'], T['refname'] + '.fa')}\nselfcopy\t{os.path.join(d, 'selfcopy.fa')}\nhA\t{os.path.join(T['dir'], 'hA.fa')}\n")
        with open(os.path.join(d, "regions.bed"), "w") as f: f.write(open(os.path.join(T["dir"], "regions.bed")).read())
        build_panel(os.path.join(d, "assemblies.tsv"), d); r = Run(run_regsnp(d, "self"))
        ncall = sum(len(r.calls.get((reg[3], "selfcopy"), [])) for reg in read_bed(os.path.join(d, "regions.bed")))
        g = r.geno[:, r.hidx["selfcopy"]]
        full = all(r.intervals.get((reg[3], "selfcopy")) == [(reg[1], reg[2])] for reg in read_bed(os.path.join(d, "regions.bed")))
        self.check("copy of the reference: 0 calls, all genotypes 0, every region aligned end to end (hA rows > 0 as control)",
                   f"{ncall} calls, {int((g != 0).sum())} non-zero genotypes on {len(r.sites)} hA rows, fully aligned {full}",
                   ncall == 0 and not (g != 0).any() and full and len(r.sites) > 10)

    def test_deterministic_two_runs_and_threads(self):
        d = self.T["dir"]; a = run_regsnp(d, "det_a", threads=8); b = run_regsnp(d, "det_b", threads=8); c = run_regsnp(d, "det_c", threads=1)
        diff = [f"{x}{s}" for x, p in (("run2", b), ("1thread", c)) for s in (".sites.tsv", ".geno.npy", ".calls.tsv", ".intervals.tsv")
                if not filecmp.cmp(a + s, p + s, shallow=False)]
        self.check("sites, matrix, calls, intervals byte-identical: 8 threads twice, 1 thread", "identical" if not diff else f"differ: {diff}", not diff)

    @known_issue("regsnp -J keeps the carriers of a row in a 32-bit mask (rs_joint, `1u << h`): from the 33rd haplotype on, "
                 "carriers are written to the wrong columns of the matrix; per-haplotype calls are right. The 27-haplotype panel is not affected")
    def test_more_than_32_haplotypes(self):
        """40 haplotypes, each with its own SNP: every row has exactly its one carrier."""
        T = self.T; d = os.path.join(toylib.tmp_root(), "hap40"); os.makedirs(d, exist_ok=True)
        ref = {"chr1": T["ref"]["chr1"][:12000]}; write_fasta(os.path.join(d, "ref.fa"), "ref", ref)
        names = ["q%02d" % i for i in range(40)]; comp = {"A": "C", "C": "G", "G": "T", "T": "A"}
        for i, n in enumerate(names):
            p = 5200 + 37 * i; s = ref["chr1"]
            write_fasta(os.path.join(d, n + ".fa"), n, {"chr1": s[:p] + comp[s[p]] + s[p + 1:]})
        with open(os.path.join(d, "assemblies.tsv"), "w") as f: f.write("".join(f"{n}\t{os.path.join(d, n + '.fa')}\n" for n in ["ref"] + names))
        with open(os.path.join(d, "regions.bed"), "w") as f: f.write("chr1\t5000\t7000\tr40\n")
        build_panel(os.path.join(d, "assemblies.tsv"), d); r = Run(run_regsnp(d, "h40"))
        want = np.zeros((40, 41), np.int8); want[np.arange(40), np.arange(40) + 1] = 1
        ok = r.geno.shape == want.shape and np.array_equal(r.geno, want)
        wrong = int((r.geno != want).sum()) if r.geno.shape == want.shape else -1
        self.check("40 rows, each with exactly its own carrier coded 1", f"{len(r.sites)} rows, {wrong} wrong genotype cells", ok)


if __name__ == "__main__":
    unittest.main()
