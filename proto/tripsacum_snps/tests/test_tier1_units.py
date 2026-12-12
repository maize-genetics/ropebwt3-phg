"""Tier 1: unit tests on hand-made fixtures (make_fixtures.py). Exact rows of the joint table and exact genotype codes.

Each test names the behaviour it guards; the expected rows come from the planted edit and the documented rules.
"""
import unittest
from harness import Base, known_issue
import toylib


def setUpModule():
    toylib.tier1()


def diverged_block_check(T, run):
    """The 300 bp at 70% identity in hA: no hA call inside, one unaligned stretch covering the block (shared with the mutation tests)."""
    c = T["cases"]["diverged_block"]; k = c["custom"]
    inside = [s for s in run.rows("diverged_block") if run.gt(s, "hA") == 1 and k["b0"] <= s.pos < k["b1"]]
    iv = run.intervals[("diverged_block", "hA")]; hole = [(iv[i][1], iv[i + 1][0]) for i in range(len(iv) - 1)]
    ok = not inside and len(hole) == 1 and k["b0"] - k["slack"] <= hole[0][0] <= k["b0"] + 20 and k["b1"] - 20 <= hole[0][1] <= k["b1"] + k["slack"]
    return (f"0 hA calls in the block; one unaligned stretch covering it, at most {k['slack']} bp beyond each side",
            f"{len(inside)} calls; unaligned {[(a - k['b0'], b - k['b1']) for a, b in hole]} (start - block start, end - block end)", ok)


class Tier1(Base):
    @classmethod
    def setUpClass(cls):
        cls.T = toylib.tier1(); cls.run_ = cls.T["run"]; cls.haps = [cls.T["refname"]] + cls.T["haps"]

    # ---- helpers ----
    def fmt(self, c, key, gt):
        return f"{key[0] - c['R0']}:{key[1][:6]}>{key[2][:6]}:{key[3]}:{key[4]}:" + "".join("." if g == -1 else str(g) for g in gt)

    def exact(self, name, run=None, rows=True, intervals=True):
        """All expected rows present with the exact genotype vector, no other row in the region, expected intervals."""
        run = run or self.run_; c = self.T["cases"][name]
        exp = sorted(self.fmt(c, e["key"], [e["gt"].get(h, 0) for h in self.haps]) for e in c["rows"])
        got = sorted(self.fmt(c, (s.pos, s.ref, s.alt, s.type, s.length), run.gts(s)) for s in run.rows(name) if s.type != "DIV")
        ok = True
        if rows:
            ok = exp == got
            self.check(f"{len(exp)} rows: " + " ".join(exp), f"{len(got)} rows" + ("" if ok else ": " + " ".join(got)), ok)
        if intervals:
            for h, iv in c["intervals"].items():
                have = [[a - c["R0"], b - c["R0"]] for a, b in run.intervals.get((name, h), [])]; want = [[a - c["R0"], b - c["R0"]] for a, b in iv]
                self.check(f"{h} aligned (region offsets) {want}", f"{have}", have == want)
        return c

    def carried(self, name, hap, run=None):
        run = run or self.run_
        return [s for s in run.rows(name) if run.gt(s, hap) == 1]

    # ---- substitutions ----
    def test_snp(self): self.exact("snp")
    def test_two_adjacent_snps_are_two_rows(self): self.exact("adjacent_snps")

    def test_snp_next_to_indel_one_representation(self):
        c = self.T["cases"]["snp_next_to_indel"]; p = c["custom"]["p"]
        a, b = self.carried("snp_next_to_indel", "hA"), [s for s in self.carried("snp_next_to_indel", "hB") if s.pos != c["custom"]["far"][0]]
        ka = sorted((s.pos - p, s.type, s.length) for s in a)
        ok = [s.i for s in a] == [s.i for s in b] and sorted(s.type for s in a) == ["SNP", "del"] and all(-3 <= s.pos - p <= 3 for s in a) and [s.length for s in a if s.type == "del"] == [2]
        self.check("hA and hB carry the same 2 rows (1 SNP + 1 del of 2 bp) within 3 bp of the event", f"hA {ka}, same rows in hB: {[s.i for s in a] == [s.i for s in b]}", ok)

    # ---- repeats ----
    def test_homopolymer_indel_left_aligned_one_row(self): self.exact("homopolymer_indel")
    def test_dinucleotide_indel_left_aligned_one_row(self): self.exact("dinucleotide_indel")

    def test_indel_and_snp_in_tract_one_deletion_row(self):
        c = self.T["cases"]["indel_and_snp_in_tract"]; t = c["custom"]["t"]; r = self.run_
        d = [s for s in r.rows("indel_and_snp_in_tract") if s.type == "del"]
        ok = len(d) == 1 and r.gt(d[0], "hA") == 1 and r.gt(d[0], "hB") == 1 and len(self.carried("indel_and_snp_in_tract", "hA")) == 2
        self.check("1 del row carried by hA and hB; hA carries 2 rows (del + SNP)", f"{[(s.pos - t, s.ref, s.alt, r.gts(s)) for s in r.rows('indel_and_snp_in_tract')]}", ok)

    # ---- region ends ----
    def test_insertion_at_region_start_dropped_interval_cut(self): self.exact("insertion_at_region_start")
    def test_deletion_across_region_end_dropped_interval_cut(self): self.exact("deletion_across_region_end")

    # ---- large events ----
    def test_large_events_symbolic_from_50bp(self): self.exact("large_events")

    @known_issue("clean indels of 16-49 bp (deletions) / 18-49 bp (insertions) are masked as a diverged block (100-bp window < 85% identity "
                 "counts the indel columns): no row, about 200 bp missing; README 'Outputs' documents del / ins rows for < 50 bp")
    def test_mid_size_indels_30bp_called(self): self.exact("mid_size_indels")

    def test_same_insertion_5pct_length_one_row(self):
        c = self.T["cases"]["insertion_length_5pct"]; r = self.run_; rows = r.rows("insertion_length_5pct"); k = c["custom"]
        ok = len(rows) == 1 and rows[0].pos == k["pos0"] and rows[0].type == "INS" and rows[0].alt == "<INS>" and rows[0].length in k["lengths"] \
            and r.gts(rows[0]) == [0, 1, 1, 0, 0] and len(rows[0].hashes.split(",")) == 2
        self.check("1 <INS> row, length 200 or 210, hA and hB = 1, 2 hashes", f"{[(s.pos - c['R0'], s.alt, s.length, r.gts(s), s.hashes) for s in rows]}", ok)

    def test_same_insertion_30pct_length_two_rows(self): self.exact("insertion_length_30pct")

    # ---- diverged sequence ----
    def test_diverged_block_unaligned_calls_outside_intact(self):
        self.exact("diverged_block"); self.check(*diverged_block_check(self.T, self.run_))

    def test_diverged_block_div_rows_with_D(self):
        # documented (-D): one row per distinct non-reference sequence of the block cluster span. hA (diverged) is one
        # allele; hB, which differs from the reference by its one SNP inside the span, is another (and keeps its SNP row).
        c = self.T["cases"]["diverged_block"]; k = c["custom"]; r = self.T["run_div"]
        d = [s for s in r.rows("diverged_block") if s.type == "DIV"]
        ok = len(d) == 2 and all(s.alt == "<DIV>" for s in d) and sorted(r.gts(s) for s in d) == [[0, 1, 2, 0, 0], [0, 2, 1, 0, 0]] \
            and all(k["b0"] - k["slack"] <= s.pos <= k["b0"] + 20 and k["b1"] - 20 <= s.pos + s.length <= k["b1"] + k["slack"] + 1 for s in d)
        self.check("2 <DIV> rows over the block: hA allele (hA 1, hB 2) and hB allele (hB 1, hA 2); ref, hC, hD 0",
                   f"{[(s.pos - k['b0'], s.length, r.gts(s)) for s in d]}", ok)
        self.exact("diverged_block", run=r, intervals=False)

    # ---- copy location ----
    def test_absent_copy_is_missing_not_reference(self): self.exact("absent_copy")
    def test_copy_on_other_contig_is_missing(self): self.exact("moved_to_other_contig")

    def test_tandem_duplicate_one_copy_aligned(self):
        c = self.exact("tandem_duplicate", rows=False); k = c["custom"]; r = self.run_
        rows = self.carried("tandem_duplicate", "hB"); ins = [s for s in rows if s.type == "INS"]; snp = [s for s in rows if s.type == "SNP"]
        ok = len(ins) == 1 and ins[0].length == k["u1"] - k["u0"] and k["u0"] - 1 <= ins[0].pos <= k["u1"] and len(snp) in (0, 3) and len(rows) == len(ins) + len(snp)
        self.check("hB: one <INS> of 1000 bp inside the unit, 0 or all 3 marker SNPs, region aligned end to end",
                   f"{[(s.pos - k['u0'], s.type, s.length) for s in rows]}", ok)

    @known_issue("tandem duplicate of 4 kb whose copy in place carries the haplotype's own substitutions and whose second copy is nearer "
                 "the reference at those places: lift k-mers that are unique in the carrier (in the second copy) anchor the region to the "
                 "second copy; planted substitutions are missed and the second copy's differences are called")
    def test_tandem_duplicate_copy_in_place_with_own_variants(self):
        c = self.exact("tandem_duplicate_variants_in_place", rows=False); r = self.run_
        got = self.carried("tandem_duplicate_variants_in_place", "hB"); exp = {(e["key"][0], e["key"][2]) for e in c["rows"]}
        snp = {(s.pos, s.alt) for s in got if s.type == "SNP"}; other = [s for s in got if s.type != "SNP"]
        ok = snp == exp and len(other) == 1 and other[0].type == "INS" and other[0].length == c["custom"]["u1"] - c["custom"]["u0"]
        self.check(f"hB: the {len(exp)} planted substitutions and no other, one <INS> of 4000 bp",
                   f"{len(exp & snp)} planted found, {len(snp - exp)} other substitutions, {[(s.type, s.length) for s in other]}", ok)

    def test_dispersed_duplicate_syntenic_copy_chosen(self): self.exact("dispersed_duplicate")

    # ---- N ----
    def test_n_bases_missing_only_at_n(self): self.exact("n_bases")

    @known_issue("a run of >= 16 N in a haplotype counts as mismatches in the diverged-block mask: about 85 bp on each side "
                 "become missing and calls there are lost (with -D the N block becomes a <DIV> allele); documented: N positions are not aligned")
    def test_n_run_20_missing_only_at_n(self): self.exact("n_run_20")

    def test_identical_region_no_rows(self): self.exact("identical")


if __name__ == "__main__":
    unittest.main()
