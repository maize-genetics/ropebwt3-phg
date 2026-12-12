#!/usr/bin/env python3
"""Tier 3a simulator: a random-sequence genome with gene models and a panel of haplotypes with planted, known biology.

    simulate_panel.py OUT_DIR [--seed N] [--scale F]

Pure Python + numpy, fixed seed, no real sequence. Writes
  ref.fa, <hap>.fa (+ .fai)   reference (the ancestor), 8 tree leaves, 6 gametes; FASTA names NAME_CONTIG
  assemblies.tsv, regions.bed panel list (reference first) and one region per gene (gene +- 1 kb)
  genes.gff                   gene / mRNA / exon / CDS / five_prime_UTR / three_prime_UTR, valid ORFs, GT..AG introns
  methylation.tsv             chrom pos(1-based) strand context methylated(0/1), every CpG cytosine on both strands
  truth_events.tsv            one row per planted event: id chrom pos ref alt type length class span_start span_end
                              carriers attributes inserted   (pos 1-based VCF style: anchor base for indels; the
                              caller's documented representation: left-aligned, >= 50 bp symbolic <INS>/<DEL>)
  truth.tsv                   the same per haplotype: hap event chrom pos ref alt type length class
  labels.tsv                  name role plant   (reference / parent_copy / unrelated / gamete; plant P1 or P2)
  crossovers.tsv              gamete chrom start end source   (which parent copy each gamete carries where)
  expected.json               parameters, tree, and the values the planted parameters predict (used as test thresholds)

Model. The reference is the root of a coalescent tree over 8 leaves (pairwise coalescence rate 1, so the mean pairwise
time is 1); every event is drawn on a branch with probability proportional to its length and is carried by the leaves
below it, so variants are shared by clades. Leaves 1-2 are the two copies of plant P1, leaves 3-4 of P2; each plant
gives 3 gametes, recombinants of its two copies with 1-2 crossovers per contig. Events never overlap (one occupancy
mask), so the truth has one normalised representation.

Parameters: every value in PARAM is a first choice, none is fitted to any data set.
"""
import argparse, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from toylib import write_fasta, left_norm, vcf_row, revcomp
from repeats import scan_tracts, CLASS

PARAM = dict(
    seed=11,
    contigs=[1000000, 800000, 700000],   # 2.5 Mbp in 3 contigs
    n_genes=160, region_flank=1000,       # one region per gene: gene +- 1 kb
    exons=(2, 6), cds_len=(300, 1500), intron_len=(80, 600), utr5=(50, 300), utr3=(100, 400),
    n_leaves=8,
    pi=0.008,                             # mean pairwise substitution diversity; rate mu = pi / 2 per site per unit time
    cpg_meth_factor=8.0,                  # C>T (G>A) rate at a methylated CpG = factor x the rate of one substitution type (mu / 3)
    meth_share=dict(gene=0.3, flank=0.6, intergenic=0.7),   # share of CpGs methylated: gene body, region flank, elsewhere
    sel_nonsyn=0.25, sel_stop=0.02,       # nonsynonymous / stop-gain substitutions kept with this probability
    sel_frameshift_private=0.5, sel_frameshift_shared=0.05,  # frameshift indels kept: on leaf branches / on internal branches
    indel_rate=1 / 6.0,                   # small (1-12 bp) non-repeat indels per substitution
    indel_geom=0.4, indel_max=12,         # length ~ geometric(0.4), capped
    n_mid_indels=160, mid_len=(20, 45),   # indels of 20-45 bp (scored apart: the caller masks 16-49 bp, a known issue)
    planted_tracts=5000,                  # extra repeat tracts written into the reference (random sequence has few long ones)
    slip_base={1: 0.006, 2: 0.006, 3: 0.006}, slip_power=2.5,   # slippage rate per unit time = base x (units / minimum units)^power
    slip_one_unit=0.85,                   # share of slippage events that change one unit (else two)
    te_families=[("tir", 120, 12, 3), ("tir", 400, 20, 8), ("tir", 900, 30, 9), ("ltr", 2500, 200, 5), ("ltr", 5500, 350, 5), ("tir", 9500, 40, 9)],
    # (kind, total length, terminal repeat length, target site duplication length)
    n_te_ancestral=60, te_ancestral_div=(0.02, 0.10),   # copies already in the reference (all haplotypes), diverged from the family
    n_te_new=70, te_new_div=0.01, te_in_regions=0.7,    # polymorphic insertions; share placed inside regions (never in exons)
    n_large_del=30, large_del_len=(50, 2000),
    n_div_blocks=40, div_len=(100, 2000), div_rate=(0.15, 0.30), div_in_regions=0.6,
    n_tandem_dup=4, tandem_pad=1500, tandem_div=0.03,   # tandem duplicate of gene +- 1.5 kb, the copy 3% diverged; carriers keep the reference sequence in the copy in place
    missing_len=40000, ngap_ref=400, ngap_n=1000,       # one leaf lacks 40 kb; one leaf has 400 bp replaced by 1000 N
    crossovers=(1, 2),
)
BASES = "ACGT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
CODON = {}
for _i, _a in enumerate("TCAG"):
    for _j, _b in enumerate("TCAG"):
        for _k, _c in enumerate("TCAG"):
            CODON[_a + _b + _c] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * _i + 4 * _j + _k]
SENSE = [c for c, a in CODON.items() if a != "*"]


def coalescent(rng, n):
    """Branches (length, frozenset of leaves below, is_leaf_branch) of a Kingman tree; pairwise rate 1."""
    act = [(frozenset([i]), 0.0) for i in range(n)]; t = 0.0; br = []
    while len(act) > 1:
        k = len(act); t += rng.exponential(2.0 / (k * (k - 1)))
        i, j = sorted(rng.choice(k, 2, replace=False).tolist())
        b = act.pop(j); a = act.pop(i)
        br.append((t - a[1], a[0])); br.append((t - b[1], b[0])); act.append((a[0] | b[0], t))
    return [(l, s, len(s) == 1) for l, s in br]


class Sim:
    def __init__(self, P):
        self.P = P; self.rng = np.random.default_rng(P["seed"])
        self.chroms = ["chr%d" % (i + 1) for i in range(len(P["contigs"]))]
        self.events = []        # dict(chrom, s, rl, alt, row, cls, leaves, span, attrs)

    def rand(self, n):
        return "".join(self.rng.choice(list(BASES), n))

    def mutate(self, s, rate):
        """Substitutions at `rate` of the positions."""
        a = list(s); n = len(a); k = self.rng.binomial(n, rate)
        for p in self.rng.choice(n, k, replace=False).tolist(): a[p] = BASES[(BASES.index(a[p]) + int(self.rng.integers(1, 4))) % 4]
        return "".join(a)

    # ------------------------------------------------------------------ reference
    def make_gene(self, gid, chrom, start):
        P = self.P; r = self.rng
        ncod = int(r.integers(P["cds_len"][0] // 3, P["cds_len"][1] // 3 + 1)); k = min(int(r.integers(P["exons"][0], P["exons"][1] + 1)), 3 * ncod // 150)
        cds = "ATG" + "".join(r.choice(SENSE, ncod - 2)) + str(r.choice(["TAA", "TAG", "TGA"]))
        cuts = sorted(r.choice(np.arange(60, len(cds) - 60, 1), k - 1, replace=False).tolist()) if k > 1 else []
        while any(b - a < 60 for a, b in zip([0] + cuts, cuts + [len(cds)])):
            cuts = sorted(r.choice(np.arange(60, len(cds) - 60, 1), k - 1, replace=False).tolist())
        pieces = [cds[a:b] for a, b in zip([0] + cuts, cuts + [len(cds)])]
        u5 = self.rand(int(r.integers(*P["utr5"]))); u3 = self.rand(int(r.integers(*P["utr3"])))
        seq = [u5]; x = len(u5); cdsl = []; intr = []; exl = []; es = 0
        for i, pc in enumerate(pieces):
            cdsl.append((x, x + len(pc))); seq.append(pc); x += len(pc)
            if i < k - 1:
                L = int(r.integers(*P["intron_len"])); exl.append((es, x)); intr.append((x, x + L))
                seq.append("GT" + self.rand(L - 4) + "AG"); x += L; es = x
        seq.append(u3); x += len(u3); exl.append((es, x)); seq = "".join(seq); n = len(seq)
        strand = "+" if r.random() < 0.5 else "-"
        if strand == "-":
            seq = revcomp(seq); f = lambda iv: sorted((n - b, n - a) for a, b in iv)
            cdsl, intr, exl = f(cdsl), f(intr), f(exl); utr5 = (n - len(u5), n); utr3 = (0, len(u3))
        else: utr5 = (0, len(u5)); utr3 = (n - len(u3), n)
        g = lambda iv: [(a + start, b + start) for a, b in iv]
        return dict(id=gid, chrom=chrom, start=start, end=start + n, strand=strand, cds=g(cdsl), introns=g(intr), exons=g(exl),
                    utr5=g([utr5])[0], utr3=g([utr3])[0]), seq

    def build_reference(self):
        P = self.P; r = self.rng
        self.ref = {c: list(self.rand(n)) for c, n in zip(self.chroms, P["contigs"])}
        tot = sum(P["contigs"]); self.genes = []
        for c, n in zip(self.chroms, P["contigs"]):
            k = int(round(P["n_genes"] * n / tot)); slot = n // k
            for i in range(k):
                g, seq = self.make_gene("gene_%03d" % (len(self.genes) + 1), c, 0)
                s = i * slot + int(r.integers(3500, slot - len(seq) - 3500))
                g = self._shift(g, s)
                self.ref[c][s:s + len(seq)] = list(seq); self.genes.append(g)
        # annotation masks: 0 intergenic, 1 region flank, 2 intron, 3 UTR, 4 CDS; protected = start/stop codons, splice sites
        self.ann = {c: np.zeros(n, np.int8) for c, n in zip(self.chroms, P["contigs"])}
        self.prot = {c: np.zeros(n, bool) for c, n in zip(self.chroms, P["contigs"])}
        self.cdsinfo = {}       # (chrom, pos) -> (gene index, index in the coding sequence)
        for gi, g in enumerate(self.genes):
            a = self.ann[g["chrom"]]; fl = P["region_flank"]
            a[max(0, g["start"] - fl):g["start"]] = 1; a[g["end"]:g["end"] + fl] = 1
            a[g["start"]:g["end"]] = 2
            for s, e in g["exons"]: a[s:e] = 3
            for s, e in g["cds"]: a[s:e] = 4
            pr = self.prot[g["chrom"]]
            for s, e in g["introns"]: pr[s - 1:s + 3] = True; pr[e - 3:e + 1] = True
            cpos = [p for s, e in g["cds"] for p in range(s, e)]
            if g["strand"] == "-": cpos = cpos[::-1]
            g["cpos"] = cpos
            for p in cpos[:3] + cpos[-3:]: pr[p] = True
            for i, p in enumerate(cpos): self.cdsinfo[(g["chrom"], p)] = (gi, i)
        # ancestral transposon copies (in every haplotype): overwrite intergenic sequence
        self.families = []
        for kind, L, tl, tsd in P["te_families"]:
            t = self.rand(tl); body = self.rand(L - 2 * tl)
            self.families.append(dict(kind=kind, seq=t + body + (t if kind == "ltr" else revcomp(t)), tsd=tsd, term=tl))
        for i in range(P["n_te_ancestral"]):
            f = self.families[int(r.integers(len(self.families)))]; L = len(f["seq"])
            for _ in range(200):
                c = self.chroms[int(r.integers(len(self.chroms)))]; s = int(r.integers(100, len(self.ref[c]) - L - 100))
                if not (self.ann[c][s - 50:s + L + 50] >= 2).any(): break
            else: continue
            self.ref[c][s:s + L] = list(self.mutate(f["seq"], r.uniform(*P["te_ancestral_div"])))
        # extra repeat tracts: outside CDS, protected sites and 10 bp around them
        for i in range(P["planted_tracts"]):
            p = int(r.integers(1, 4)); u = self.rand(p)
            while p > 1 and len(set(u)) == 1: u = self.rand(p)
            n = int(r.integers(5, 16)) if p == 1 else int(r.integers(4, 11)) if p == 2 else int(r.integers(4, 9))
            c = self.chroms[int(r.integers(len(self.chroms)))]; s = int(r.integers(100, len(self.ref[c]) - 200))
            if (self.ann[c][s - 10:s + n * p + 10] == 4).any() or self.prot[c][s - 10:s + n * p + 10].any(): continue
            self.ref[c][s:s + n * p] = list(u * n)
        self.ref = {c: "".join(v) for c, v in self.ref.items()}
        self.regions = [(g["chrom"], max(0, g["start"] - P["region_flank"]), min(len(self.ref[g["chrom"]]), g["end"] + P["region_flank"]), g["id"]) for g in self.genes]

    @staticmethod
    def _shift(g, s):
        f = lambda iv: [(a + s, b + s) for a, b in iv]
        g.update(start=g["start"] + s, end=g["end"] + s, cds=f(g["cds"]), introns=f(g["introns"]), exons=f(g["exons"]),
                 utr5=f([g["utr5"]])[0], utr3=f([g["utr3"]])[0])
        return g

    # ------------------------------------------------------------------ events
    def pick_branch(self, internal_only=False):
        w = np.array([l if (not internal_only or not leaf) else 0.0 for l, s, leaf in self.tree]); w = w / w.sum()
        return self.tree[int(self.rng.choice(len(self.tree), p=w))]

    def free(self, c, s, e, pad):
        return s - pad >= 0 and e + pad <= len(self.ref[c]) and not self.occ[c][s - pad:e + pad].any()

    def pick_span(self, L, in_region, pad, noncoding=True, tries=400):
        """A free span of L bp: inside a region (never touching an exon when noncoding) or anywhere outside gene bodies."""
        r = self.rng
        for _ in range(tries):
            if in_region:
                c, R0, R1, _g = self.regions[int(r.integers(len(self.regions)))]
                if R1 - R0 - 2 * pad - L <= 200: continue
                s = int(r.integers(R0 + pad + 100, R1 - pad - L - 100))
            else:
                c = self.chroms[int(r.integers(len(self.chroms)))]; s = int(r.integers(2000, len(self.ref[c]) - L - 2000))
                if (self.ann[c][s - pad:s + L + pad] >= 1).any(): continue
            if noncoding and (self.ann[c][s - 5:s + L + 5] >= 3).any(): continue
            if self.free(c, s, s + L, pad): return c, s
        return None

    def dup_conflict(self, c, s, e, leaves):
        """True when [s, e) touches a tandem-duplicated unit and the branch leads to a carrier of the duplicate.
        Carriers keep the reference sequence in the copy in place (other haplotypes vary there), so which copy is
        the one in place has one answer; see README, Tests, for the case this leaves out."""
        return any(c == dc and s < d1 and e > d0 and (leaves & dl) for dc, d0, d1, dl in self.dups)

    def add(self, c, s, rl, alt, row, cls, leaves, span, pad, occ=None, **attrs):
        """Record an event; reserve span +- pad (or the given spans) so that no later event overlaps it."""
        if self.dup_conflict(c, span[0], span[1] + 1, leaves) and cls != "tandem_dup": return
        for a, b in (occ or [span]): self.occ[c][max(0, a - pad):b + pad] = True
        self.events.append(dict(chrom=c, s=s, rl=rl, alt=alt, row=row, cls=cls, leaves=leaves, span=span, attrs=attrs))

    def frameshift_kept(self, c, s, e, n, leaf_branch):
        """Selection on an indel of n bp touching [s, e): frameshifts in CDS are thinned, more on internal branches."""
        if n % 3 == 0 or not (self.ann[c][s:max(e, s + 1)] == 4).any(): return True
        return self.rng.random() < (self.P["sel_frameshift_private"] if leaf_branch else self.P["sel_frameshift_shared"])

    def plant_structural(self):
        P = self.P; r = self.rng; ref = self.ref
        self.dups = []                            # (chrom, start, end, carrier leaves) of tandem-duplicated units
        # missing segment: 40 kb holding at least one whole region, in one non-parent leaf
        for _ in range(500):
            c, R0, R1, gname = self.regions[int(r.integers(len(self.regions)))]
            s = R0 - int(r.integers(3000, 8000)); e = s + P["missing_len"]
            if s > 5000 and e < len(ref[c]) - 5000 and self.free(c, s, e, 100): break
        # only its two ends are reserved: other haplotypes vary inside it, and the leaf that lacks it carries none of that
        self.add(c, s, e - s, "", (s - 1, ref[c][s - 1], "<ABSENT>", "ABSENT", e - s), "missing_segment", frozenset([5]), (s, e), 100, occ=[(s, s), (e, e)])
        self.absent = (c, s, e, 5)
        # N gap inside an intron of a gene, in another leaf
        for _ in range(2000):
            g = self.genes[int(r.integers(len(self.genes)))]
            iv = [x for x in g["introns"] if x[1] - x[0] > P["ngap_ref"] + 60]
            if iv and self.free(g["chrom"], g["start"] - 1000, g["end"] + 1000, 0):
                s = iv[0][0] + 30; c = g["chrom"]; break
        self.add(c, s, P["ngap_ref"], "N" * P["ngap_n"], (s - 1, ref[c][s - 1], "<NGAP>", "NGAP", P["ngap_ref"]), "n_gap", frozenset([6]), (s, s + P["ngap_ref"]), 150, gene=g["id"])
        # tandem gene duplications: gene +- pad copied behind itself (only the insertion point is reserved)
        done = 0
        for gi in r.permutation(len(self.genes)).tolist():
            g = self.genes[gi]; c = g["chrom"]; u0, u1 = g["start"] - P["tandem_pad"], g["end"] + P["tandem_pad"]
            if done == P["n_tandem_dup"]: break
            if not self.free(c, u0, u1, 300) or (self.ann[c][u1 - 5:u1 + 5] != 0).any() or (c == self.absent[0] and u0 < self.absent[2] + 5000 and u1 > self.absent[1] - 5000): continue
            copy = self.mutate(ref[c][u0:u1], P["tandem_div"]); p, ins = left_norm(ref[c], u1 - 1, 0, copy)
            br = self.pick_branch(); self.dups.append((c, u0 - 300, u1 + 300, br[1]))
            self.add(c, u1, 0, copy, (p, ref[c][p], "<INS>", "INS", len(copy)), "tandem_dup", br[1], (p, u1), 20, occ=[(u1, u1)], gene=g["id"], unit_start=u0, unit_end=u1, inserted=ins)
            done += 1
        # old diverged blocks, shared by a clade when drawn on an internal branch
        for i in range(P["n_div_blocks"]):
            L = int(r.integers(P["div_len"][0], P["div_len"][1] + 1)); d = float(r.uniform(*P["div_rate"]))
            x = self.pick_span(L, r.random() < P["div_in_regions"], 100, noncoding=False)
            if x is None: continue
            c, s = x; br = self.pick_branch()
            self.add(c, s, L, self.mutate(ref[c][s:s + L], d), (s, ref[c][s], "<DIV>", "DIV", L), "div_block", br[1], (s, s + L), 100, divergence=round(d, 3))
        # large deletions
        for i in range(P["n_large_del"]):
            L = int(np.exp(r.uniform(np.log(P["large_del_len"][0]), np.log(P["large_del_len"][1]))))
            x = self.pick_span(L, r.random() < 0.7, 20)
            if x is None: continue
            c, s = x; br = self.pick_branch(); p, _ = left_norm(ref[c], s - 1, L, "")
            self.add(c, s, L, "", vcf_row(ref[c], p, L, ""), "del_large", br[1], (p, s + L), 20)
        # new transposon insertions: target site duplication + terminal repeats
        for i in range(P["n_te_new"]):
            f = self.families[int(r.integers(len(self.families)))]
            x = self.pick_span(f["tsd"], r.random() < P["te_in_regions"], 20)
            if x is None: continue
            c, s = x; t = f["tsd"]; te = self.mutate(f["seq"], P["te_new_div"] * r.random())
            ins = te + ref[c][s:s + t]                 # haplotype: ... TSD TE TSD ...
            p, sq = left_norm(ref[c], s + t - 1, 0, ins); br = self.pick_branch()
            self.add(c, s + t, 0, ins, (p, ref[c][p], "<INS>", "INS", len(ins)), "te_" + f["kind"], br[1], (p, s + t), 20, tsd=t, family_len=len(f["seq"]), inserted=sq)

    def plant_slippage(self):
        """Every isolated tract of the reference (repeats.scan_tracts) slips at a rate rising with its unit count."""
        P = self.P; r = self.rng; self.tracts = {}
        for c in self.chroms:
            keep = []
            for s, e, p, unit, units in scan_tracts(self.ref[c]):
                if self.occ[c][s - 3:e + 3].any() or self.prot[c][s - 3:e + 3].any(): continue
                keep.append((s, e, p, unit, units)); self.occ[c][s - 3:e + 3] = True
            self.tracts[c] = keep
            for s, e, p, unit, units in keep:
                rate = P["slip_base"][p] * (units / {1: 5, 2: 4, 3: 4}[p]) ** P["slip_power"]
                delta = np.zeros(P["n_leaves"], int)
                for l, leaves, isleaf in self.tree:
                    for _ in range(r.poisson(rate * l)):
                        d = (1 if r.random() < P["slip_one_unit"] else 2) * (1 if r.random() < 0.5 else -1)
                        if not self.frameshift_kept(c, s, e, d * p, isleaf) or self.dup_conflict(c, s - 1, e, leaves): continue
                        for x in leaves: delta[x] += d
                delta = np.maximum(delta, -(units - 2))
                for d in sorted(set(delta.tolist()) - {0}):
                    lv = frozenset(np.flatnonzero(delta == d).tolist())
                    if d > 0: row = vcf_row(self.ref[c], s - 1, 0, unit * d); ed = (s, 0, unit * d)
                    else: row = vcf_row(self.ref[c], s - 1, -d * p, ""); ed = (s, -d * p, "")
                    self.events.append(dict(chrom=c, s=ed[0], rl=ed[1], alt=ed[2], row=row, cls="slip_" + CLASS[p], leaves=lv,
                                            span=(s - 1, e), attrs=dict(units=units, delta=d)))

    def plant_indels(self):
        P = self.P; r = self.rng; ref = self.ref; G = sum(P["contigs"])
        def one(L, cls, leaf_ok=True):
            br = self.pick_branch(); c = self.chroms[int(r.choice(len(self.chroms), p=np.array(P["contigs"]) / G))]
            s = int(r.integers(200, len(ref[c]) - 200 - L))
            if r.random() < 0.5:
                if not self.free(c, s, s + L, 12) or self.prot[c][s - 12:s + L + 12].any() or not self.frameshift_kept(c, s, s + L, L, br[2]): return
                p, _ = left_norm(ref[c], s - 1, L, "")
                self.add(c, s, L, "", vcf_row(ref[c], p, L, ""), cls, br[1], (p, s + L), 12)
            else:
                if not self.free(c, s, s + 1, 12) or self.prot[c][s - 12:s + 12].any() or not self.frameshift_kept(c, s - 1, s + 1, L, br[2]): return
                ins = self.rand(L); p, sq = left_norm(ref[c], s - 1, 0, ins)
                self.add(c, s, 0, ins, vcf_row(ref[c], p, 0, sq), cls, br[1], (p, s), 12)
        n = r.poisson(self.mu * P["indel_rate"] * self.ttot * G)
        for i in range(n): one(min(P["indel_max"], int(r.geometric(P["indel_geom"]))), "indel_small")
        for i in range(P["n_mid_indels"]): one(int(r.integers(P["mid_len"][0], P["mid_len"][1] + 1)), "indel_mid")

    def plant_snps(self):
        """Substitutions: uniform (each of the 3 other bases equally), plus extra C>T / G>A at methylated CpG; selection in CDS."""
        P = self.P; r = self.rng; mu = self.mu; out = []
        off = np.cumsum([0] + P["contigs"]); G = int(off[-1])
        refa = np.concatenate([np.frombuffer(self.ref[c].encode(), np.uint8) for c in self.chroms])
        occ = np.concatenate([self.occ[c] | self.prot[c] for c in self.chroms])
        ann = np.concatenate([self.ann[c] for c in self.chroms])
        # methylation: CpG C at i (plus strand) and G at i + 1 (minus strand C) share one state
        cg = np.flatnonzero((refa[:-1] == ord("C")) & (refa[1:] == ord("G")))
        cg = cg[~np.isin(cg + 1, off[1:-1])]
        share = np.where(ann[cg] >= 2, P["meth_share"]["gene"], np.where(ann[cg] == 1, P["meth_share"]["flank"], P["meth_share"]["intergenic"]))
        meth = r.random(len(cg)) < share
        self.cpg = (cg, meth)
        msites = np.concatenate([cg[meth], cg[meth] + 1])
        lut = np.zeros(256, np.uint8); lut[[65, 67, 71, 84]] = [0, 1, 2, 3]; code = lut[refa]; trans = np.array([2, 3, 0, 1], np.uint8)  # A<->G, C<->T
        for bi, (l, leaves, isleaf) in enumerate(self.tree):
            pos = r.integers(0, G, r.poisson(mu * l * G)); alt = (code[pos] + r.integers(1, 4, len(pos))) % 4
            p2 = r.choice(msites, r.poisson((P["cpg_meth_factor"] - 1) * (mu / 3) * l * len(msites)))
            pos = np.concatenate([pos, p2]); alt = np.concatenate([alt, trans[code[p2]]]).astype(np.uint8)
            order = r.permutation(len(pos)); pos, alt = pos[order], alt[order]
            _, first = np.unique(pos, return_index=True); first.sort(); pos, alt = pos[first], alt[first]
            k = ~occ[pos]
            for dc, d0, d1, dl in self.dups:
                if leaves & dl: o = off[self.chroms.index(dc)]; k &= ~((pos >= o + d0) & (pos < o + d1))
            pos, alt = pos[k], alt[k]
            cds = np.flatnonzero(ann[pos] == 4); drop = []
            for i in cds.tolist():
                ci = int(np.searchsorted(off, pos[i], side="right") - 1); c = self.chroms[ci]; q = int(pos[i] - off[ci])
                eff = self.snp_effect(c, q, BASES[alt[i]])
                keep = 1.0 if eff == "syn" else P["sel_stop"] if eff == "stop" else P["sel_nonsyn"]
                if r.random() >= keep: drop.append(i)
            k = np.ones(len(pos), bool); k[drop] = False; pos, alt = pos[k], alt[k]
            occ[pos] = True
            out.append((pos, alt, np.full(len(pos), bi)))
        pos = np.concatenate([x[0] for x in out]); alt = np.concatenate([x[1] for x in out]); br = np.concatenate([x[2] for x in out])
        o = np.argsort(pos, kind="stable"); self.snp = dict(pos=pos[o], alt=alt[o], br=br[o], ref=code[pos[o]]); self.off = off; self.msites = set(msites.tolist())

    def snp_effect(self, c, q, alt):
        gi, i = self.cdsinfo[(c, q)]; g = self.genes[gi]; cp = g["cpos"]; k = i - i % 3
        cod = [self.ref[c][p] for p in cp[k:k + 3]]
        if g["strand"] == "-": cod = [COMP[b] for b in cod]; alt = COMP[alt]
        new = list(cod); new[i % 3] = alt; a, b = CODON["".join(cod)], CODON["".join(new)]
        return "syn" if a == b else "stop" if b == "*" else "nonsyn"

    # ------------------------------------------------------------------ haplotypes
    def make_panel(self):
        P = self.P; r = self.rng
        self.leaf_names = ["P1a", "P1b", "P2a", "P2b", "U5", "U6", "U7", "U8"]
        self.labels = [("ref", "reference", ".")] + [(n, "parent_copy" if i < 4 else "unrelated", n[:2] if i < 4 else ".") for i, n in enumerate(self.leaf_names)]
        # source leaf of each haplotype along each contig: [(start, end, leaf)]
        self.src = {n: {c: [(0, len(self.ref[c]), i)] for c in self.chroms} for i, n in enumerate(self.leaf_names)}
        big = {c: np.zeros(len(self.ref[c]), bool) for c in self.chroms}
        for e in self.events: big[e["chrom"]][max(0, e["span"][0] - 20):e["span"][1] + 20] = True
        for pl, (a, b) in (("P1", (0, 1)), ("P2", (2, 3))):
            for gi in range(3):
                n = f"{pl}g{gi + 1}"; self.labels.append((n, "gamete", pl)); self.src[n] = {}
                for c in self.chroms:
                    k = int(r.integers(P["crossovers"][0], P["crossovers"][1] + 1)); xs = []
                    while len(xs) < k:
                        x = int(r.integers(1000, len(self.ref[c]) - 1000))
                        if not big[c][x]: xs.append(x)
                    xs = [0] + sorted(xs) + [len(self.ref[c])]; cur = a if r.random() < 0.5 else b; seg = []
                    for s, e in zip(xs[:-1], xs[1:]): seg.append((s, e, cur)); cur = b if cur == a else a
                    self.src[n][c] = seg
        self.names = [x[0] for x in self.labels[1:]]

    def source_leaf(self, name, c, pos):
        for s, e, l in self.src[name][c]:
            if s <= pos < e: return l
        raise ValueError

    def carriers(self, ev):
        c, a, b, leaf = self.absent; out = []
        for n in self.names:
            l = self.source_leaf(n, ev["chrom"], ev["s"])
            if l in ev["leaves"] and not (l == leaf and ev["cls"] != "missing_segment" and ev["chrom"] == c and a <= ev["s"] < b): out.append(n)
        return out

    def snp_carried(self, name):
        """Boolean per substitution: carried by this haplotype."""
        leafmat = np.zeros((len(self.tree), self.P["n_leaves"]), bool)
        for bi, (l, leaves, _) in enumerate(self.tree): leafmat[bi, list(leaves)] = True
        src = np.zeros(len(self.snp["pos"]), int)
        for ci, c in enumerate(self.chroms):
            for s, e, l in self.src[name][c]:
                src[(self.snp["pos"] >= self.off[ci] + s) & (self.snp["pos"] < self.off[ci] + e)] = l
        c, a, b, leaf = self.absent; ci = self.chroms.index(c)
        inside = (self.snp["pos"] >= self.off[ci] + a) & (self.snp["pos"] < self.off[ci] + b)
        return leafmat[self.snp["br"], src] & ~((src == leaf) & inside)

    def write(self, out):
        P = self.P; os.makedirs(out, exist_ok=True); T0 = time.time()
        write_fasta(os.path.join(out, "ref.fa"), "ref", self.ref)
        refa = {c: np.frombuffer(self.ref[c].encode(), np.uint8) for c in self.chroms}
        ch = np.array([65, 67, 71, 84], np.uint8); car_snp = {}
        for ev in self.events: ev["car"] = self.carriers(ev)
        by_hap = {n: {c: [] for c in self.chroms} for n in self.names}
        for ev in self.events:
            for n in ev["car"]: by_hap[n][ev["chrom"]].append((ev["s"], ev["rl"], ev["alt"]))
        for n in self.names:
            k = self.snp_carried(n); car_snp[n] = k; seqs = {}
            for ci, c in enumerate(self.chroms):
                a = refa[c].copy(); m = k & (self.snp["pos"] >= self.off[ci]) & (self.snp["pos"] < self.off[ci + 1])
                a[self.snp["pos"][m] - self.off[ci]] = ch[self.snp["alt"][m]]
                b = a.tobytes().decode(); parts = []; p = 0
                for s, rl, alt in sorted(by_hap[n][c]):
                    assert s >= p, (n, c, s, p)
                    parts.append(b[p:s]); parts.append(alt); p = s + rl
                parts.append(b[p:]); seqs[c] = "".join(parts)
            write_fasta(os.path.join(out, n + ".fa"), n, seqs)
        with open(os.path.join(out, "assemblies.tsv"), "w") as f:
            for n in ["ref"] + self.names: f.write(f"{n}\t{os.path.join(os.path.abspath(out), n + '.fa')}\n")
        with open(os.path.join(out, "regions.bed"), "w") as f:
            for c, s, e, g in self.regions: f.write(f"{c}\t{s}\t{e}\t{g}\n")
        with open(os.path.join(out, "labels.tsv"), "w") as f:
            f.write("name\trole\tplant\n"); f.write("".join("\t".join(x) + "\n" for x in self.labels))
        with open(os.path.join(out, "crossovers.tsv"), "w") as f:
            f.write("gamete\tchrom\tstart\tend\tsource\n")
            for n, role, pl in self.labels:
                if role == "gamete":
                    for c in self.chroms:
                        for s, e, l in self.src[n][c]: f.write(f"{n}\t{c}\t{s}\t{e}\t{self.leaf_names[l]}\n")
        self.write_gff(os.path.join(out, "genes.gff"))
        cg, meth = self.cpg
        with open(os.path.join(out, "methylation.tsv"), "w") as f:
            f.write("chrom\tpos\tstrand\tcontext\tmethylated\n"); ci = np.searchsorted(self.off, cg, side="right") - 1
            for x, c, m in zip(cg.tolist(), ci.tolist(), meth.tolist()):
                q = x - int(self.off[c]); f.write(f"{self.chroms[c]}\t{q + 1}\t+\tCG\t{int(m)}\n{self.chroms[c]}\t{q + 2}\t-\tCG\t{int(m)}\n")
        # truth: events (substitutions + the rest), then per haplotype
        ci = np.searchsorted(self.off, self.snp["pos"], side="right") - 1; q = self.snp["pos"] - self.off[ci]
        cm = np.stack([car_snp[n] for n in self.names], axis=1)
        rows = []
        for i in range(len(q)):
            cls = "snp_cpg_meth" if int(self.snp["pos"][i]) in self.msites else "snp"
            rows.append((self.chroms[ci[i]], int(q[i]), BASES[self.snp["ref"][i]], BASES[self.snp["alt"][i]], "SNP", 1, cls, int(q[i]), int(q[i]) + 1,
                         [n for n, k in zip(self.names, cm[i]) if k], "", ""))
        for ev in self.events:
            p, ref, alt, ty, L = ev["row"]; at = dict(ev["attrs"]); ins = at.pop("inserted", "")
            if ty == "INS" and not ins: ins = ev["alt"]
            rows.append((ev["chrom"], p, ref, alt, ty, L, ev["cls"], ev["span"][0], ev["span"][1], ev["car"], ";".join(f"{k}={v}" for k, v in sorted(at.items())), ins if ty == "INS" else ""))
        order = {c: i for i, c in enumerate(self.chroms)}; rows.sort(key=lambda x: (order[x[0]], x[1], x[4], x[3]))
        with open(os.path.join(out, "truth_events.tsv"), "w") as f, open(os.path.join(out, "truth.tsv"), "w") as g:
            f.write("event\tchrom\tpos\tref\talt\ttype\tlength\tclass\tspan_start\tspan_end\tcarriers\tattributes\tinserted\n")
            g.write("hap\tevent\tchrom\tpos\tref\talt\ttype\tlength\tclass\n")
            for i, (c, p, ref, alt, ty, L, cls, s0, s1, car, at, ins) in enumerate(rows):
                if not car: continue
                f.write(f"{i}\t{c}\t{p + 1}\t{ref}\t{alt}\t{ty}\t{L}\t{cls}\t{s0}\t{s1}\t{','.join(car)}\t{at}\t{ins}\n")
                for n in car: g.write(f"{n}\t{i}\t{c}\t{p + 1}\t{ref}\t{alt}\t{ty}\t{L}\t{cls}\n")
        json.dump(self.expected(), open(os.path.join(out, "expected.json"), "w"), indent=1)

    def write_gff(self, path):
        with open(path, "w") as f:
            f.write("##gff-version 3\n")
            for g in self.genes:
                c, st = g["chrom"], g["strand"]; w = lambda ty, s, e, at, ph=".": f.write(f"{c}\tsim\t{ty}\t{s + 1}\t{e}\t.\t{st}\t{ph}\t{at}\n")
                w("gene", g["start"], g["end"], f"ID={g['id']}"); w("mRNA", g["start"], g["end"], f"ID={g['id']}.t1;Parent={g['id']}")
                for s, e in g["exons"]: w("exon", s, e, f"Parent={g['id']}.t1")
                w("five_prime_UTR", g["utr5"][0], g["utr5"][1], f"Parent={g['id']}.t1"); w("three_prime_UTR", g["utr3"][0], g["utr3"][1], f"Parent={g['id']}.t1")
                done = 0
                for s, e in (g["cds"] if st == "+" else g["cds"][::-1]):
                    w("CDS", s, e, f"Parent={g['id']}.t1", str((3 - done % 3) % 3)); done += e - s

    def expected(self):
        """What the planted parameters predict (the tests state these next to what they measure)."""
        P = self.P; T = self.ttot; lam = (self.mu / 3) * T; m = P["cpg_meth_factor"]
        g, M = P["indel_geom"], P["indel_max"]      # length = min(M, geometric(g)); q = raw share of lengths that are multiples of 3
        q = sum((g * (1 - g) ** (k - 1) if k < M else (1 - g) ** (M - 1)) for k in range(3, M + 1, 3))
        inframe = lambda keep: q / (q + (1 - q) * keep)
        slip = {CLASS[p]: {str(u): 1 - float(np.exp(-P["slip_base"][p] * (u / {1: 5, 2: 4, 3: 4}[p]) ** P["slip_power"] * T)) for u in range({1: 5, 2: 4, 3: 4}[p], 17)} for p in (1, 2, 3)}
        return dict(param=P, tree_total_length=T, tree=[(l, sorted(s)) for l, s, _ in self.tree], mu=self.mu,
                    cpg_ratio=(1 - float(np.exp(-m * lam))) / (1 - float(np.exp(-lam))),     # share of sites with a C>T: methylated / unmethylated CpG
                    piN_piS=P["sel_nonsyn"], inframe_private=inframe(P["sel_frameshift_private"]), inframe_shared=inframe(P["sel_frameshift_shared"]),
                    slip_variable_share=slip, one_unit_share=P["slip_one_unit"],
                    leaves=self.leaf_names, plants={"P1": dict(copies=["P1a", "P1b"], gametes=["P1g1", "P1g2", "P1g3"]), "P2": dict(copies=["P2a", "P2b"], gametes=["P2g1", "P2g2", "P2g3"])},
                    absent_hap=self.leaf_names[5], ngap_hap=self.leaf_names[6])


def simulate(out, seed=None, scale=1.0):
    P = dict(PARAM)
    if seed is not None: P["seed"] = seed
    if scale != 1.0:
        P["contigs"] = [int(x * scale) for x in P["contigs"]]
        for k in ("n_genes", "planted_tracts", "n_te_ancestral", "n_te_new", "n_large_del", "n_div_blocks", "n_mid_indels"): P[k] = max(4, int(P[k] * scale))
    S = Sim(P); S.mu = P["pi"] / 2
    S.tree = coalescent(S.rng, P["n_leaves"]); S.ttot = sum(l for l, s, _ in S.tree)
    S.build_reference()
    S.occ = {c: np.zeros(len(S.ref[c]), bool) for c in S.chroms}
    S.plant_structural(); S.plant_slippage(); S.plant_indels(); S.plant_snps()
    S.make_panel(); S.write(out)
    return S


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--seed", type=int, default=None); ap.add_argument("--scale", type=float, default=1.0)
    a = ap.parse_args(); t = time.time(); S = simulate(a.out, a.seed, a.scale)
    print(f"simulated {sum(S.P['contigs'])} bp, {len(S.genes)} genes, {len(S.names)} haplotypes, {len(S.snp['pos'])} substitutions, {len(S.events)} other events in {time.time() - t:.1f} s")
