"""Tier 3b: mutation tests. Each damages the caller's configuration, its output or the gene models and asserts that
the named tests turn red (and that tests that should not care stay green). A suite that cannot fail guards nothing.
"""
import os, unittest
from harness import Base
import toylib, score, invariants, mutate
from toylib import Run, run_regsnp
from test_tier1_units import diverged_block_check


class Mutations(Base):
    @classmethod
    def setUpClass(cls):
        cls.S = toylib.sim(); cls.d = cls.S["dir"]; cls.sim = cls.S["sim"]

    def state(self, ctx, metrics, inv=()):
        """{name: passes} for score metrics and invariants on a (damaged) run; the measured values in self.meas."""
        out = {}; self.meas = {}
        for m in metrics:
            e, me, ok = score.METRICS[m](ctx); out[m] = bool(ok); self.meas[m] = me
        if inv:
            res = invariants.all_checks(ctx.run, self.S["regions"], self.S["asm"])
            for k in inv: out["invariant_" + k] = not res[k][1]; self.meas["invariant_" + k] = f"{len(res[k][1])} violations of {res[k][0]}"
        return out

    def verdict(self, what, st, red, green):
        meas = dict(self.meas)
        base = self.state(self.S["ctx"], [m for m in red + green if not m.startswith("invariant_")], [m[10:] for m in red + green if m.startswith("invariant_")])
        ok = all(not st[m] for m in red) and all(st[m] for m in green) and all(base[m] for m in red + green)
        self.check(f"{what}: red {', '.join(red)}; still green {', '.join(green)} (all green on the undamaged run)",
                   "red: " + ("; ".join(f"{m} [{meas[m]}]" for m in red + green if not st[m]) or "none") + " | green: " + (", ".join(m for m in red + green if st[m]) or "none")
                   + ("" if all(base.values()) else " | undamaged run not green: " + ", ".join(m for m in base if not base[m])), ok)

    def test_i_diverged_mask_off_simulated_panel(self):
        """regsnp -i 0 (the option that switches the diverged-block mask off): diverged blocks get aligned and called."""
        ctx = score.Ctx(self.sim, Run(run_regsnp(self.d, "mut_nomask", extra=["-i", "0"])))
        st = self.state(ctx, ["truth_diverged_blocks_unaligned", "truth_large_insertions"])
        self.verdict("mask off (-i 0)", st, ["truth_diverged_blocks_unaligned"], ["truth_large_insertions"])

    def test_i_diverged_mask_off_tier1_fixture(self):
        T = toylib.tier1(); base = diverged_block_check(T, T["run"]); mut = diverged_block_check(T, Run(run_regsnp(T["dir"], "mut_nomask", extra=["-i", "0"])))
        self.check("tier 1 diverged_block check: green on the default run, red with -i 0", f"default {'green' if base[2] else 'red'}; -i 0 {'green' if mut[2] else 'red'} [{mut[1]}]",
                   base[2] and not mut[2])

    def test_ii_large_event_breakpoints_shifted_3bp(self):
        p = mutate.shift_large_events(self.S["ctx"].run, self.sim.ref, self.S["regions"], os.path.join(self.d, "mut_shift3"))
        st = self.state(score.Ctx(self.sim, Run(p)), ["truth_large_insertions", "truth_large_deletions", "bio_tsd_at_breakpoints", "truth_snp_sensitivity"], ["rebuild"])
        self.verdict("<INS>/<DEL> breakpoints + 3 bp", st, ["truth_large_insertions", "truth_large_deletions", "bio_tsd_at_breakpoints", "invariant_rebuild"], ["truth_snp_sensitivity"])

    def test_iii_repeat_indels_right_shifted_in_half(self):
        p, n = mutate.right_shift_repeat_indels(self.S["ctx"].run, self.sim.ref, self.S["regions"], os.path.join(self.d, "mut_rshift"))
        st = self.state(score.Ctx(self.sim, Run(p)), ["truth_indel_mono_sensitivity", "truth_indel_di_sensitivity", "truth_indel_tri_sensitivity", "bio_gamete_vs_parent_copy",
                                                    "bio_sisters_two_of_three", "truth_snp_sensitivity"], ["repeats", "rebuild"])
        self.verdict(f"repeat indels right-shifted in every second haplotype ({n} calls)", st,
                     ["truth_indel_mono_sensitivity", "truth_indel_di_sensitivity", "truth_indel_tri_sensitivity", "invariant_repeats", "bio_gamete_vs_parent_copy"],
                     ["invariant_rebuild", "truth_snp_sensitivity"])

    def test_iv_gene_models_frame_shuffled(self):
        g = mutate.frame_shuffled_gff(self.sim.gff, os.path.join(self.d, "mut_frame.gff"))
        st = self.state(score.Ctx(self.sim, self.S["ctx"].run, gff=g), ["bio_pin_pis", "bio_cpg_methylated_ct"])
        self.verdict("CDS moved 1 bp (frame off)", st, ["bio_pin_pis"], ["bio_cpg_methylated_ct"])


if __name__ == "__main__":
    unittest.main()
