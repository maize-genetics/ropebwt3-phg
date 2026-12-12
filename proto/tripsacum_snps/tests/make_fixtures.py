#!/usr/bin/env python3
"""Tier 1 fixtures: a random-sequence reference, four haplotypes and one region per case, with the expected rows.

    make_fixtures.py OUT_DIR        (writes FASTAs + .fai, assemblies.tsv, regions.bed, expected.json)

Nothing here comes from a real genome: all sequence is drawn from numpy's generator with a fixed seed. Every case
lives in its own 12 kb slot of chr1 (5 kb flank, region, flank), so the lift has anchors on both sides of each region.
Expected rows are derived here from the planted edit and the documented rules (VCF-style anchor base, left-aligned,
>= 50 bp symbolic), never from the caller's output. Coordinates in expected.json are 0-based (pos0 = VCF pos - 1,
intervals half-open).
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from toylib import write_fasta, left_norm, vcf_row, apply_edits, revcomp

SEED = 20261212
SLOT, FLANK = 12000, 5000
HAPS = ["hA", "hB", "hC", "hD"]
REF = "ref"


class Fx:
    def __init__(self):
        self.rng = np.random.default_rng(SEED)
        self.cases = []; self.edits = {h: {"chr1": [], "chr2": []} for h in HAPS}
        self.ref = {"chr1": [], "chr2": list(self.rand(60000))}

    def rand(self, n):
        return "".join(self.rng.choice(list("ACGT"), n))

    def other(self, *avoid):
        return str(self.rng.choice([b for b in "ACGT" if b not in avoid]))

    def slot(self, name, length=2000):
        """New case: appends a slot to chr1; returns (case dict, R0, R1)."""
        s = len(self.ref["chr1"]); self.ref["chr1"].extend(self.rand(SLOT if length <= 2000 else SLOT + length - 2000))
        c = dict(name=name, chrom="chr1", R0=s + FLANK, R1=s + FLANK + length, rows=[], intervals={}, note="")
        self.cases.append(c)
        return c, c["R0"], c["R1"]

    def plant(self, pos, seq):
        """Overwrite the reference (only inside the current slot, before any edit of it is defined)."""
        self.ref["chr1"][pos:pos + len(seq)] = list(seq)

    def r(self, s, e=None):
        x = self.ref["chr1"]
        return x[s] if e is None else "".join(x[s:e])

    # --- edits; each returns the expected row (pos0, REF, ALT, type, length) ---
    def snp(self, hap, pos, alt=None):
        alt = alt or self.other(self.r(pos)); self.edits[hap]["chr1"].append((pos, 1, alt))
        return (pos, self.r(pos), alt, "SNP", 1)

    def dele(self, hap, start, n):
        """Delete n reference bases from 0-based `start`."""
        self.edits[hap]["chr1"].append((start, n, ""))
        ref = self.ref["chr1"]; p, _ = left_norm(ref, start - 1, n, "")
        return (p,) + vcf_row("".join(ref[p:p + n + 1]), 0, n, "")[1:]

    def ins(self, hap, after, seq):
        """Insert seq after 0-based reference position `after`."""
        self.edits[hap]["chr1"].append((after + 1, 0, seq))
        ref = self.ref["chr1"]; p, s = left_norm(ref, after, 0, seq)
        return (p,) + vcf_row(ref[p], 0, 0, s)[1:]

    def nonshift_seq(self, after, n):
        """Random insert that cannot be shifted left or right by chance at this position."""
        s = self.rand(n)
        return s[:-1] + self.other(self.r(after), s[0]) if n > 1 else self.other(self.r(after), self.r(after + 1))


def row(c, key, **gt):
    """Expected row with genotype codes for the named haplotypes (others 0)."""
    c["rows"].append(dict(key=list(key), gt=gt))


def build(out):
    fx = Fx(); os.makedirs(out, exist_ok=True)

    c, R0, R1 = fx.slot("snp")
    row(c, fx.snp("hA", R0 + 700), hA=1)

    c, R0, R1 = fx.slot("adjacent_snps")
    k = fx.snp("hA", R0 + 701); fx.snp("hB", R0 + 701, k[2])
    row(c, fx.snp("hA", R0 + 700), hA=1); row(c, k, hA=1, hB=1)

    # SNP directly followed by a 2-bp deletion (hA, hB; hB also a SNP 50 bp away). Two alignments score the same
    # (substitution then deletion, or deletion then substitution), so the test accepts either, but the same one for both.
    c, R0, R1 = fx.slot("snp_next_to_indel")
    p = R0 + 700
    a = fx.other(fx.r(p), fx.r(p + 1), fx.r(p + 2), fx.r(p + 3))
    for h in ("hA", "hB"): fx.edits[h]["chr1"].append((p, 3, a))
    r_far = fx.snp("hB", p - 50)
    c["custom"] = dict(p=p, alt=a, far=list(r_far))
    c["note"] = "substitution at p + deletion of p+1..p+2, or deletion of p..p+1 + substitution at p+2"

    # one-base deletion and insertion in an A8 homopolymer; carriers differ by SNPs 4 and 5 bp from the tract
    c, R0, R1 = fx.slot("homopolymer_indel")
    t = R0 + 700; fx.plant(t - 1, "C" + "A" * 8 + "G")
    k = fx.dele("hA", t + 7, 1); fx.dele("hB", t + 3, 1)
    row(c, k, hA=1, hB=1); row(c, fx.ins("hC", t + 7, "A"), hC=1)
    row(c, fx.snp("hA", t + 12), hA=1); row(c, fx.snp("hB", t - 5), hB=1); row(c, fx.snp("hC", t + 20), hC=1)
    c["custom"] = dict(anchor=t - 1)

    # (AC)6: +1 unit in hA and hB (different nearby SNPs), -1 unit in hC, +2 units in hD
    c, R0, R1 = fx.slot("dinucleotide_indel")
    t = R0 + 700; fx.plant(t - 1, "G" + "AC" * 6 + "T")
    k = fx.ins("hA", t + 11, "AC"); fx.ins("hB", t + 5, "AC"); k2 = fx.ins("hD", t + 11, "ACAC")
    row(c, k, hA=1, hB=1, hD=2); row(c, k2, hD=1, hA=2, hB=2); row(c, fx.dele("hC", t + 4, 2), hC=1)
    row(c, fx.snp("hA", t + 16), hA=1); row(c, fx.snp("hB", t - 6), hB=1)
    c["custom"] = dict(anchor=t - 1)

    # insertion before the first base of the region (anchor outside): dropped, interval cut; insertion after the first
    # base (anchor = first base): kept
    c, R0, R1 = fx.slot("insertion_at_region_start")
    fx.ins("hA", R0 - 1, fx.nonshift_seq(R0 - 1, 5))
    row(c, fx.ins("hB", R0, fx.nonshift_seq(R0, 5)), hB=1, hA=-1)
    row(c, fx.snp("hD", R0 + 100), hD=1)
    c["intervals"] = {"hA": [[R0 + 1, R1]], "hB": [[R0, R1]]}

    # deletions crossing the region end (hA) and start (hC): dropped, interval cut over anchor + deleted bases;
    # a deletion wholly inside near the end (hB) is kept
    c, R0, R1 = fx.slot("deletion_across_region_end")
    fx.plant(R1 - 7, "ACGTACGATCAGT"); fx.plant(R0 - 7, "TGCATGCTAGTCA")   # no chance shifts at the breakpoints
    fx.dele("hA", R1 - 5, 10); fx.dele("hC", R0 - 5, 10)
    row(c, fx.dele("hB", R1 - 30, 8), hB=1)
    row(c, fx.snp("hD", R1 - 3), hD=1, hA=-1); row(c, fx.snp("hD", R0 + 100), hD=1); row(c, fx.snp("hD", R0 + 2), hD=1, hC=-1)
    c["intervals"] = {"hA": [[R0, R1 - 6]], "hC": [[R0 + 5, R1]], "hB": [[R0, R1]]}

    # 50-bp boundary: 60-bp insertion <INS>, 80-bp deletion <DEL>, 50-bp deletion <DEL>, 12-bp insertion spelled out
    c, R0, R1 = fx.slot("large_events")
    row(c, fx.ins("hA", R0 + 500, fx.nonshift_seq(R0 + 500, 60)), hA=1)
    row(c, fx.dele("hB", R0 + 900, 80), hB=1)
    row(c, fx.ins("hC", R0 + 1300, fx.nonshift_seq(R0 + 1300, 12)), hC=1)
    row(c, fx.dele("hD", R0 + 1600, 50), hD=1)

    # indels of 30 bp in otherwise identical sequence: documented as type del / ins (< 50 bp, spelled out)
    c, R0, R1 = fx.slot("mid_size_indels")
    row(c, fx.dele("hA", R0 + 600, 30), hA=1)
    row(c, fx.ins("hC", R0 + 1400, fx.nonshift_seq(R0 + 1400, 30)), hC=1)
    c["intervals"] = {"hA": [[R0, R1]], "hC": [[R0, R1]]}

    # the same insertion with 5% different length in two haplotypes: one row
    c, R0, R1 = fx.slot("insertion_length_5pct")
    s = fx.nonshift_seq(R0 + 800, 200); s2 = s[:100] + fx.rand(10) + s[100:]
    k = fx.ins("hA", R0 + 800, s); k2 = fx.ins("hB", R0 + 800, s2); assert k[:4] == k2[:4]
    c["custom"] = dict(pos0=k[0], ref=k[1], lengths=[200, 210])

    # ... and with 30% different length: two rows, the other carrier coded 2
    c, R0, R1 = fx.slot("insertion_length_30pct")
    s = fx.nonshift_seq(R0 + 800, 200); s2 = s[:100] + fx.rand(60) + s[100:]
    row(c, fx.ins("hA", R0 + 800, s), hA=1, hB=2); row(c, fx.ins("hB", R0 + 800, s2), hB=1, hA=2)

    # 300 bp at 70% identity (substitutions) in hA; SNPs of hA 800 bp away on both sides; SNP of hB inside the block
    c, R0, R1 = fx.slot("diverged_block", 3000)
    b0, b1 = R0 + 1350, R0 + 1650
    pos = sorted(fx.rng.choice(np.arange(b0, b1), 90, replace=False))
    for p in pos: fx.edits["hA"]["chr1"].append((int(p), 1, fx.other(fx.r(int(p)))))
    inside = [int(x) for x in range(b0 + 100, b1 - 100) if x not in set(int(q) for q in pos)][0]
    row(c, fx.snp("hA", R0 + 500), hA=1); row(c, fx.snp("hA", R0 + 2500), hA=1)
    row(c, fx.snp("hB", inside), hB=1, hA=-1)
    c["custom"] = dict(b0=b0, b1=b1, slack=250)

    # region deleted with 1 kb of each flank in hC: located by the flanks, the deletion crosses both region ends
    c, R0, R1 = fx.slot("absent_copy")
    fx.edits["hC"]["chr1"].append((R0 - 1000, R1 - R0 + 2000, ""))
    row(c, fx.snp("hB", R0 + 700), hB=1, hC=-1)
    c["intervals"] = {"hC": []}

    # region + 2 kb of each flank cut out of chr1 and pasted into chr2 in hD: regsnp looks only at contig hD_chr1
    c, R0, R1 = fx.slot("moved_to_other_contig")
    fx.edits["hD"]["chr1"].append((R0 - 2000, R1 - R0 + 4000, ""))
    fx.edits["hD"]["chr2"].append((30000, 0, fx.r(R0 - 2000, R1 + 2000)))
    row(c, fx.snp("hB", R0 + 700), hB=1, hD=-1)
    c["intervals"] = {"hD": []}

    # tandem duplicate of 1 kb inside the region in hB; the second copy carries 3 marker substitutions
    c, R0, R1 = fx.slot("tandem_duplicate")
    u0, u1 = R0 + 500, R0 + 1500; u = list(fx.r(u0, u1))
    for m in (200, 500, 800): u[m] = fx.other(u[m])
    fx.edits["hB"]["chr1"].append((u1, 0, "".join(u)))
    c["custom"] = dict(u0=u0, u1=u1, markers=[u0 + 200, u0 + 500, u0 + 800])
    c["intervals"] = {"hB": [[R0, R1]]}

    # tandem duplicate of 4 kb whose copy in place carries the haplotype's own 32 substitutions (0.8%), while the second
    # copy is an older one: reference sequence with 3% other substitutions, none within 60 bp of the haplotype's own
    c, R0, R1 = fx.slot("tandem_duplicate_variants_in_place", 5000)
    u0, u1 = R0 + 500, R0 + 4500; u = list(fx.r(u0, u1)); own = list(range(60, 4000, 125))
    cand = [i for i in range(20, 3980) if all(abs(i - m) > 60 for m in own)]
    for m in sorted(fx.rng.choice(cand, 120, replace=False).tolist()): u[m] = fx.other(u[m])
    fx.edits["hB"]["chr1"].append((u1, 0, "".join(u)))
    for m in own: row(c, fx.snp("hB", u0 + m), hB=1)
    c["custom"] = dict(u0=u0, u1=u1)
    c["intervals"] = {"hB": [[R0, R1]]}

    # dispersed duplicate: a marked copy of 1.2 kb of the region inserted 3 kb downstream in hB; the copy in place is
    # the syntenic one and equals the reference
    c, R0, R1 = fx.slot("dispersed_duplicate")
    u = list(fx.r(R0 + 300, R0 + 1500))
    for m in (200, 600, 1000): u[m] = fx.other(u[m])
    fx.edits["hB"]["chr1"].append((R1 + 3000, 0, "".join(u)))
    row(c, fx.snp("hA", R0 + 900), hA=1)
    c["intervals"] = {"hB": [[R0, R1]]}

    # 10 N in hA; SNP of hB inside the N stretch; SNP of hA 50 bp to the right
    c, R0, R1 = fx.slot("n_bases")
    fx.edits["hA"]["chr1"].append((R0 + 700, 10, "N" * 10))
    row(c, fx.snp("hB", R0 + 705), hB=1, hA=-1); row(c, fx.snp("hA", R0 + 760), hA=1)
    c["intervals"] = {"hA": [[R0, R0 + 700], [R0 + 710, R1]]}

    # the same with 20 N: only the N positions should be missing
    c, R0, R1 = fx.slot("n_run_20")
    fx.edits["hA"]["chr1"].append((R0 + 700, 20, "N" * 20))
    row(c, fx.snp("hB", R0 + 710), hB=1, hA=-1); row(c, fx.snp("hA", R0 + 760), hA=1)
    c["intervals"] = {"hA": [[R0, R0 + 700], [R0 + 720, R1]]}

    # A8 tract: hA has a substitution inside the tract and lost one A to the right of it; hB lost one A only.
    # Haplotype-aware left alignment: both spell their sequence; the one-base deletion is one row for both.
    c, R0, R1 = fx.slot("indel_and_snp_in_tract")
    t = R0 + 700; fx.plant(t - 1, "C" + "A" * 8 + "G")
    fx.edits["hA"]["chr1"] += [(t + 3, 1, "G"), (t + 6, 1, "")]; fx.edits["hB"]["chr1"].append((t + 6, 1, ""))
    c["custom"] = dict(t=t, del_row=[t - 1, "CA", "C", "del", 1])

    # an untouched region: no rows
    c, R0, R1 = fx.slot("identical")

    fx.ref["chr1"].extend(fx.rand(FLANK))
    ref = {k: "".join(v) for k, v in fx.ref.items()}
    write_fasta(os.path.join(out, REF + ".fa"), REF, ref)
    for h in HAPS:
        write_fasta(os.path.join(out, h + ".fa"), h, {k: apply_edits(ref[k], fx.edits[h][k]) for k in ref})
    with open(os.path.join(out, "assemblies.tsv"), "w") as f:
        for n in [REF] + HAPS: f.write(f"{n}\t{os.path.join(out, n + '.fa')}\n")
    with open(os.path.join(out, "regions.bed"), "w") as f:
        for c in fx.cases: f.write(f"{c['chrom']}\t{c['R0']}\t{c['R1']}\t{c['name']}\n")
    json.dump(dict(ref=REF, haps=HAPS, cases=fx.cases), open(os.path.join(out, "expected.json"), "w"), indent=1)
    return fx.cases


if __name__ == "__main__":
    build(sys.argv[1])
    print("fixtures written to", sys.argv[1])
