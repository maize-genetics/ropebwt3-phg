#!/usr/bin/env python3
"""Tier 3a scoring: a run on the simulated panel against the planted truth, and biology contrasts from the run alone.

    score.py SIM_DIR PREFIX [--gff GFF]        prints every metric (name, expected, measured, pass/fail)

Two kinds of metric:
  truth_*    need truth_events.tsv of simulate_panel.py: sensitivity, false calls per kb, genotype accuracy, missing
             against reference;
  bio_*      use only the caller's output plus the inputs any species has (reference, GFF, methylation table, which
             haplotypes are gametes of which plant): the contrasts biology predicts. The truth table is used only to
             state the expected value next to the measured one.
Each metric returns (expected, measured, ok). Thresholds are set from the planted parameters (expected.json) and the
tolerance is written in the expected text.
"""
import bisect, collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from toylib import Run, read_bed, read_fasta, need
from repeats import scan_tracts, CLASS

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
CODON = {}
for _i, _a in enumerate("TCAG"):
    for _j, _b in enumerate("TCAG"):
        for _k, _c in enumerate("TCAG"):
            CODON[_a + _b + _c] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * _i + 4 * _j + _k]
Ev = collections.namedtuple("Ev", "id chrom pos ref alt type length cls s0 s1 carriers attrs inserted")


def read_gff(path):
    """{gene: dict(chrom, start0, end, strand, cds [(s0, e)], introns)} from the first mRNA of each gene."""
    genes = collections.OrderedDict(); tx = {}
    for l in open(path):
        if l[0] == "#" or not l.strip(): continue
        x = l.rstrip("\n").split("\t"); at = dict(kv.split("=", 1) for kv in x[8].split(";") if "=" in kv)
        if x[2] == "gene": genes[at["ID"]] = dict(chrom=x[0], start=int(x[3]) - 1, end=int(x[4]), strand=x[6], cds=[], exons=[])
        elif x[2] == "mRNA":
            if at["Parent"] in genes and "tx" not in genes[at["Parent"]]: genes[at["Parent"]]["tx"] = at["ID"]; tx[at["ID"]] = at["Parent"]
        elif x[2] in ("CDS", "exon") and at.get("Parent") in tx:
            genes[tx[at["Parent"]]]["cds" if x[2] == "CDS" else "exons"].append((int(x[3]) - 1, int(x[4])))
    for g in genes.values():
        g["cds"].sort(); g["exons"].sort()
        g["introns"] = [(a[1], b[0]) for a, b in zip(g["exons"][:-1], g["exons"][1:])]
    return genes


class SimData:
    def __init__(self, d):
        self.dir = d; self.exp = json.load(open(os.path.join(d, "expected.json")))
        self.regions = read_bed(os.path.join(d, "regions.bed"))
        self.ref = {k.split("_", 1)[1]: v for k, v in read_fasta(os.path.join(d, "ref.fa")).items()}
        self.gff = os.path.join(d, "genes.gff")
        self.names = [l.split("\t")[0] for l in open(os.path.join(d, "assemblies.tsv"))]
        self.leaves = self.exp["leaves"]; self.plants = self.exp["plants"]
        self.events = []
        with open(os.path.join(d, "truth_events.tsv")) as f:
            f.readline()
            for l in f:
                x = l.rstrip("\n").split("\t")
                self.events.append(Ev(int(x[0]), x[1], int(x[2]) - 1, x[3], x[4], x[5], int(x[6]), x[7], int(x[8]), int(x[9]), frozenset(x[10].split(",")),
                                      dict(kv.split("=") for kv in x[11].split(";") if kv), x[12] if len(x) > 12 else ""))
        self.reg_by_chrom = collections.defaultdict(list)
        for c, s, e, n in self.regions: self.reg_by_chrom[c].append((s, e, n))
        for v in self.reg_by_chrom.values(): v.sort()
        self.meth = collections.defaultdict(dict)        # chrom -> {pos0: methylated}
        with open(os.path.join(d, "methylation.tsv")) as f:
            f.readline()
            for l in f:
                c, p, st, cx, m = l.split("\t"); self.meth[c][int(p) - 1] = m.strip() == "1"

    def region_of(self, chrom, pos):
        v = self.reg_by_chrom[chrom]; i = bisect.bisect_right(v, (pos, 1 << 60, "")) - 1
        return v[i] if i >= 0 and v[i][0] <= pos < v[i][1] else None


UNSCORED = {"div_block": 150, "missing_segment": 100, "n_gap": 150, "indel_mid": 150}   # class -> padding (bp) left out of the per-class scores


class Ctx:
    """A run on a simulated panel, with everything the metrics share computed once."""

    def __init__(self, sim, run, gff=None):
        self.sim = sim; self.run = run; self.gff = gff or sim.gff; self.genes = read_gff(self.gff)
        self.haps = [n for n in run.names if n != sim.names[0]]
        R = {n: (c, s, e) for c, s, e, n in sim.regions}; self.R = R
        # scorable mask per (region, hap): outside the spans (+ padding) of events scored apart, carried by that haplotype
        self.mask = {(n, h): np.ones(e - s, bool) for n, (c, s, e) in R.items() for h in self.haps}
        self.in_region = []                       # (event, region name): events whose whole span lies in a region (scored)
        self.partly = []                          # ... whose call fits in the region but whose span (a repeat tract) crosses its end: claimed, not scored
        for ev in sim.events:
            for q in {ev.s0, ev.s1 - 1, ev.pos}:
                r = sim.region_of(ev.chrom, q)
                if r is None: continue
                if ev.cls in UNSCORED:
                    for h in ev.carriers:
                        if (r[2], h) in self.mask: self.mask[(r[2], h)][max(0, ev.s0 - UNSCORED[ev.cls] - r[0]):max(0, ev.s1 + UNSCORED[ev.cls] - r[0])] = False
            r = sim.region_of(ev.chrom, ev.pos)
            a, b = self.needs(ev)
            if r is not None and r[0] <= a and b <= r[1]:
                if ev.type == "INS" or (r[0] <= ev.s0 and ev.s1 <= r[1]): self.in_region.append((ev, r[2]))
                else: self.partly.append((ev, r[2]))
        # aligned mask per (region, hap)
        self.aligned = {}
        for k, m in self.mask.items():
            a = np.zeros(len(m), bool); s0 = R[k[0]][1]
            for s, e in run.intervals.get(k, []): a[s - s0:e - s0] = True
            self.aligned[k] = a
        # rows by key
        self.rowkey = collections.defaultdict(list)
        for s in run.sites: self.rowkey[(s.region, s.pos)].append(s)
        # match truth events to rows
        self.match = {}; self.claimed = collections.defaultdict(set)     # event id -> Site ; site index -> truth carriers
        for ev, reg in self.in_region + self.partly:
            if ev.type not in ("SNP", "ins", "del", "INS", "DEL"): continue
            for s in self.rowkey.get((reg, ev.pos), []):
                if s.type != ev.type: continue
                if ev.type in ("SNP", "ins", "del") and (s.ref, s.alt) != (ev.ref, ev.alt): continue
                if ev.type == "DEL" and s.length != ev.length: continue
                if ev.type == "INS" and abs(s.length - ev.length) > 0.05 * ev.length: continue
                self.match[ev.id] = s; self.claimed[s.i] |= ev.carriers; break
        # a tandem duplicate can be written at any breakpoint along the duplicated unit (the two copies are alike): an
        # <INS> of its length (5%) in the gene's region is the duplicate, wherever the caller put it
        self.dup_rows = {}
        for ev in sim.events:
            if ev.cls != "tandem_dup" or ev.attrs["gene"] not in R: continue
            for s in run.rows(ev.attrs["gene"], "INS"):
                if abs(s.length - ev.length) <= 0.05 * ev.length: self.claimed[s.i] |= ev.carriers; self.dup_rows[ev.id] = s
        self.dup_rows_i = {s.i for s in self.dup_rows.values()}

    @staticmethod
    def needs(ev):
        """Reference interval the caller needs aligned to write this event (as toylib.need); other types: the span."""
        if ev.type == "SNP": return ev.pos, ev.pos + 1
        if ev.type in ("del", "DEL"): return ev.pos, ev.pos + 1 + ev.length
        if ev.type in ("ins", "INS"): return ev.pos, ev.pos + 2
        return ev.s0, ev.s1

    def scorable(self, ev, reg, h):
        s0 = self.R[reg][1]; m = self.mask[(reg, h)]; a, b = self.needs(ev)
        return bool(m[max(0, a - s0):b - s0].all())

    def sensitivity(self, classes, use_mask=True):
        """(found, total) over carrier haplotypes of the events of these classes, where scorable."""
        f = t = 0
        for ev, reg in self.in_region:
            if ev.cls not in classes: continue
            s = self.match.get(ev.id)
            for h in ev.carriers:
                if use_mask and not self.scorable(ev, reg, h): continue
                t += 1; f += s is not None and self.run.gt(s, h) == 1
        return f, t

    def false_calls(self, types):
        """(false calls, kb scorable and aligned) over haplotypes: genotype 1 where the truth has no such allele in that haplotype."""
        n = 0
        for s in self.run.sites:
            if s.type not in types: continue
            g = self.run.geno[s.i]; s0 = self.R[s.region][1]; tc = self.claimed.get(s.i, ())
            for h in self.haps:
                if g[self.run.hidx[h]] == 1 and h not in tc and self.mask[(s.region, h)][s.pos - s0]: n += 1
        kb = sum(int((self.mask[k] & self.aligned[k]).sum()) for k in self.mask) / 1000.0
        return n, kb


def _ratio(f, t):
    return f / t if t else float("nan")


# ------------------------------------------------------------------ truth metrics
def truth_snp_sensitivity(c, lo=0.995):
    f, t = c.sensitivity({"snp", "snp_cpg_meth"})
    return f"substitutions found >= {lo} of planted (carrier haplotypes, outside masked classes)", f"{_ratio(f, t):.4f} ({f}/{t})", t > 1000 and f >= lo * t


def truth_snp_false_per_kb(c, hi=0.01):
    n, kb = c.false_calls({"SNP"})
    return f"false substitution calls <= {hi} per kb aligned", f"{n / kb:.4f} ({n} in {kb:.0f} kb)", n <= hi * kb


def _indel_class(c, cls, lo, min_n, use_mask=True):
    f, t = c.sensitivity({cls}, use_mask)
    return f"{cls}: planted representation found >= {lo}", f"{_ratio(f, t):.4f} ({f}/{t})", t >= min_n and f >= lo * t


def truth_indel_nonrepeat_sensitivity(c): return _indel_class(c, "indel_small", 0.98, 500)
def truth_indel_mono_sensitivity(c): return _indel_class(c, "slip_mono", 0.95, 200)
def truth_indel_di_sensitivity(c): return _indel_class(c, "slip_di", 0.95, 50)
def truth_indel_tri_sensitivity(c): return _indel_class(c, "slip_tri", 0.95, 30)
def truth_indel_mid_size_sensitivity(c): return _indel_class(c, "indel_mid", 0.98, 30, use_mask=False)


def truth_indel_false_per_kb(c, hi=0.01):
    n, kb = c.false_calls({"ins", "del"})
    return f"false small-indel calls <= {hi} per kb aligned", f"{n / kb:.4f} ({n} in {kb:.0f} kb)", n <= hi * kb


def truth_large_insertions(c, lo=0.95):
    f, t = c.sensitivity({"te_tir", "te_ltr"})
    return f"transposon insertions: position exact, length within 5%, >= {lo}", f"{_ratio(f, t):.4f} ({f}/{t})", t >= 30 and f >= lo * t


def truth_large_deletions(c, lo=0.95):
    f, t = c.sensitivity({"del_large"})
    return f"large deletions: position and length exact, >= {lo}", f"{_ratio(f, t):.4f} ({f}/{t})", t >= 10 and f >= lo * t


def truth_large_false(c, hi=0.002):
    n, kb = c.false_calls({"INS", "DEL"})
    return f"false <INS>/<DEL> calls <= {hi} per kb aligned", f"{n / kb:.4f} ({n} in {kb:.0f} kb)", n <= hi * kb


def truth_genotype_accuracy(c, lo=0.999):
    ok = tot = 0
    for ev, reg in c.in_region:
        s = c.match.get(ev.id)
        if s is None: continue
        g = c.run.geno[s.i]; car = c.claimed[s.i]
        for h in c.haps:
            x = g[c.run.hidx[h]]
            if x == -1: continue
            tot += 1; ok += (x == 1) == (h in car)
    return f"genotypes at planted sites agree with the truth >= {lo} (non-missing)", f"{_ratio(ok, tot):.5f} ({tot - ok} wrong of {tot})", tot > 10000 and ok >= lo * tot


def truth_aligned_share(c, lo=0.97):
    a = sum(int((c.mask[k] & c.aligned[k]).sum()) for k in c.mask); t = sum(int(c.mask[k].sum()) for k in c.mask)
    return f"aligned share of region bases outside masked classes >= {lo}", f"{a / t:.4f}", a >= lo * t


def truth_absent_segment_missing(c):
    """Regions wholly inside the missing segment: the haplotype is -1 on every row and has no aligned interval;
    the other haplotypes have rows there (so the regions are not empty)."""
    h = c.sim.exp["absent_hap"]; ev = [e for e in c.sim.events if e.cls == "missing_segment"][0]
    regs = [n for ch, s, e, n in c.sim.regions if ch == ev.chrom and ev.s0 <= s and e <= ev.s1]
    rows = [s for n in regs for s in c.run.rows(n)]; g = [c.run.gt(s, h) for s in rows]
    car = [x for x in c.haps if h in ev.carriers and x in ev.carriers]
    iv = sum(len(c.run.intervals.get((n, x), [])) for n in regs for x in car)
    bad = sum(1 for s in rows for x in car if c.run.gt(s, x) != -1)
    return (f"{len(regs)} region(s) inside the missing segment: carriers -1 on all rows, 0 aligned intervals, rows > 0",
            f"{bad} non-missing genotypes on {len(rows)} rows x {len(car)} carriers, {iv} intervals", len(regs) >= 1 and len(rows) > 0 and bad == 0 and iv == 0)


def truth_n_gap_missing(c):
    ev = [e for e in c.sim.events if e.cls == "n_gap"][0]; reg = c.sim.region_of(ev.chrom, ev.pos)[2]; s0 = c.R[reg][1]
    al = sum(int(c.aligned[(reg, h)][ev.s0 - s0:ev.s1 - s0].sum()) for h in ev.carriers)
    calls = sum(1 for h in ev.carriers for x in c.run.calls.get((reg, h), []) if ev.s0 - 1 <= x.pos0 < ev.s1)
    out = [float(c.aligned[(reg, h)][np.r_[0:max(0, ev.s0 - s0 - 150), ev.s1 - s0 + 150:len(c.aligned[(reg, h)])]].mean()) for h in ev.carriers]
    return ("N gap: 0 aligned bases and 0 calls inside it in carriers; the rest of the region (beyond 150 bp) aligned >= 0.95",
            f"{al} aligned bases, {calls} calls, rest aligned {min(out):.3f}", al == 0 and calls == 0 and min(out) >= 0.95)


def _blocks(c, strong=True):
    for ev, reg in c.in_region:
        if ev.cls == "div_block" and ((float(ev.attrs["divergence"]) >= 0.20 and ev.length >= 300) == strong): yield ev, reg


def truth_diverged_blocks_unaligned(c, lo=0.95, hi=1.0):
    """Blocks with >= 20% divergence and >= 300 bp: the core (50 bp in from each end) is not aligned in carriers, and
    carriers have no calls in it."""
    un = tot = calls = 0
    for ev, reg in _blocks(c):
        s0 = c.R[reg][1]
        for h in ev.carriers:
            a = c.aligned[(reg, h)][ev.s0 + 50 - s0:ev.s1 - 50 - s0]; tot += len(a); un += int((~a).sum())
            calls += sum(1 for x in c.run.calls.get((reg, h), []) if ev.s0 + 50 <= x.pos0 < ev.s1 - 50)
    return (f"diverged blocks (>= 20%, >= 300 bp): core unaligned >= {lo}, calls inside <= {hi} per kb",
            f"unaligned {_ratio(un, tot):.3f}, {calls / max(tot, 1) * 1000:.2f} calls per kb ({tot} bp x carriers)", tot > 2000 and un >= lo * tot and calls <= hi * tot / 1000)


def truth_diverged_blocks_noncarriers_aligned(c, lo=0.99):
    al = tot = 0
    for ev, reg in _blocks(c):
        s0 = c.R[reg][1]
        for h in c.haps:
            if h in ev.carriers or not c.mask[(reg, h)][ev.s0 - s0:ev.s1 - s0].all(): continue
            a = c.aligned[(reg, h)][ev.s0 - s0:ev.s1 - s0]; tot += len(a); al += int(a.sum())
    return f"the same blocks in non-carriers: aligned >= {lo}", f"{_ratio(al, tot):.4f}", tot > 2000 and al >= lo * tot


def truth_tandem_duplicate_genes(c):
    """Genes duplicated in tandem (gene +- 1.5 kb, the copy 3% diverged; carriers have the reference sequence in the copy
    in place, the other haplotypes vary there): carriers are aligned over the region, have no call there (any call
    would come from the diverged copy) and are 0, not missing, on the other haplotypes' rows. Where the caller writes
    the duplicate itself is reported (offset from the left-aligned truth position), not asserted."""
    fc = 0; al = []; n = rows = 0; off = []; f = t = 0
    for ev in c.sim.events:
        if ev.cls != "tandem_dup": continue
        reg = ev.attrs["gene"]; s0 = c.R[reg][1]; n += 1; rows += len(c.run.rows(reg))
        for h in ev.carriers:
            if h not in c.haps: continue
            m = c.mask[(reg, h)]; al.append(float((c.aligned[(reg, h)] & m).sum() / max(1, m.sum())))
            fc += sum(1 for s in c.run.rows(reg) if c.run.gt(s, h) == 1 and h not in c.claimed.get(s.i, ()) and m[s.pos - s0])
            for s in c.run.rows(reg):
                if s.i not in c.dup_rows_i and m[s.pos - s0]: t += 1; f += c.run.gt(s, h) == 0
        if ev.id in c.dup_rows: off.append(c.dup_rows[ev.id].pos - ev.pos)
    return (f"{n} tandem-duplicated genes, carriers: 0 false calls, genotype 0 on >= 0.99 of the other haplotypes' rows, aligned >= 0.97",
            f"{fc} false calls on {rows} rows, genotype 0 on {f}/{t}, least aligned {min(al) if al else float('nan'):.3f}; duplicate written inside the region {len(off)}x, offsets {off}",
            n >= 2 and len(al) > 0 and t > 100 and fc == 0 and f >= 0.99 * t and min(al) >= 0.97)


def truth_div_rows(c, lo=0.95):
    """Run with -D: every carrier of a diverged block (>= 20%, >= 300 bp) is 1 on a <DIV> row that covers the block core."""
    ok = tot = one = nb = 0
    for ev, reg in _blocks(c):
        rows = [s for s in c.run.rows(reg, "DIV") if s.pos <= ev.s0 + 50 and s.pos + s.length >= ev.s1 - 50]; nb += 1
        car = [h for h in ev.carriers if h in c.run.hidx]
        tot += len(car); ok += sum(any(c.run.gt(s, h) == 1 for s in rows) for h in car)
        one += any(all(c.run.gt(s, h) == 1 for h in car) for s in rows)
    return (f"-D: carriers of a diverged block are 1 on a <DIV> row covering it >= {lo}", f"{_ratio(ok, tot):.3f} ({tot} block x carrier; all carriers on one row in {one}/{nb} blocks)",
            tot >= 20 and ok >= lo * tot)


# ------------------------------------------------------------------ biology contrasts from the run alone
def _tsd_len(ref, pos0, ins, shift=0, cap=12):
    """Longest match between the start of a left-aligned insertion and the reference right after its breakpoint
    (hap = ... TSD TE TSD ...; left-aligned, the insertion starts with the TSD). shift moves the breakpoint."""
    p = pos0 + 1 + shift; t = 0
    while t < cap and t < len(ins) and ins[t] == ref[p + t]: t += 1
    return t


def bio_tsd_at_breakpoints(c, lo=0.9, hi=0.1):
    """Large insertions (>= 100 bp): share with a target site duplication of >= 3 bp at the called breakpoint, against
    the same test with the breakpoint moved by 3, 7 and 11 bp (chance level: 4^-3 = 0.016 per trial)."""
    at = tot = sh = nsh = 0
    for (reg, h), calls in c.run.calls.items():
        for x in calls:
            if x.type != "INS" or x.length < 100 or len(x.inserted) != x.length: continue
            ref = c.sim.ref[c.R[reg][0]]; tot += 1; at += _tsd_len(ref, x.pos0, x.inserted) >= 3
            for d in (3, 7, 11): nsh += 1; sh += _tsd_len(ref, x.pos0, x.inserted, d) >= 3
    true = [e for e, r in c.in_region if e.type == "INS" and e.length >= 100]
    exp = sum(len(e.carriers) for e in true if e.cls.startswith("te_")) / max(1, sum(len(e.carriers) for e in true))
    return (f"TSD share at called breakpoints >= {lo} (planted {exp:.2f}), at shifted breakpoints <= {hi}",
            f"{_ratio(at, tot):.3f} called ({tot} insertions x haplotypes), {_ratio(sh, nsh):.3f} shifted", tot >= 50 and at >= lo * tot and sh <= hi * nsh)


def _cpg_sites(c):
    """(chrom, pos0, methylated, transition alt) for every CpG cytosine (both strands) inside a region."""
    for ch, s, e, n in c.sim.regions:
        ref = c.sim.ref[ch]; m = c.sim.meth[ch]
        for p in range(s, e - 1):
            if ref[p] == "C" and ref[p + 1] == "G":
                if p in m: yield n, p, m[p], "T"
                if p + 1 in m: yield n, p + 1, m[p + 1], "A"


def bio_cpg_methylated_ct(c, tol=0.25):
    """Share of CpG cytosines with a C>T (G>A) row: methylated against unmethylated (methylation table). Expected ratio
    from the planted rates: (1 - exp(-f k)) / (1 - exp(-k)), k = mu / 3 x tree length, f = methylation factor."""
    cnt = {True: [0, 0], False: [0, 0]}
    snp = {(s.region, s.pos, s.alt) for s in c.run.sites if s.type == "SNP"}
    for n, p, m, alt in _cpg_sites(c):
        cnt[m][1] += 1; cnt[m][0] += (n, p, alt) in snp
    rm, ru = _ratio(*cnt[True]), _ratio(*cnt[False]); exp = c.sim.exp["cpg_ratio"]; r = rm / ru if ru else float("inf")
    return (f"C>T share at methylated / unmethylated CpG = {exp:.2f} +- {int(tol * 100)}% (planted factor {c.sim.exp['param']['cpg_meth_factor']})",
            f"{r:.2f} ({rm:.4f} of {cnt[True][1]} / {ru:.4f} of {cnt[False][1]})", abs(r - exp) <= tol * exp)


def _pi(c, s, haps):
    """Pairwise diversity contribution of one row over the given haplotypes (non-missing): 2 k (n - k) / (n (n - 1))."""
    g = c.run.geno[s.i][[c.run.hidx[h] for h in haps]]; n = int((g != -1).sum()); k = int((g == 1).sum())
    return 2.0 * k * (n - k) / (n * (n - 1)) if n > 1 else 0.0


def coding_diversity(c):
    """piN, piS (per nonsynonymous / synonymous site, Nei-Gojobori counting on the reference codons) and intron pi over
    the unrelated haplotypes (tree leaves), from substitution rows and the GFF."""
    haps = [h for h in c.sim.leaves if h in c.run.hidx]; N = S = 0.0; dn = ds = 0.0; di = 0.0; Li = 0
    for gid, g in c.genes.items():
        if gid not in c.R: continue
        ref = c.sim.ref[g["chrom"]]; cp = [p for s, e in g["cds"] for p in range(s, e)]
        if g["strand"] == "-": cp = cp[::-1]
        rows = {s.pos: [] for s in c.run.rows(gid, "SNP")}
        for s in c.run.rows(gid, "SNP"): rows[s.pos].append(s)
        for k in range(0, len(cp) - len(cp) % 3, 3):
            cod = [ref[p] for p in cp[k:k + 3]]
            if g["strand"] == "-": cod = [COMP[b] for b in cod]
            aa = CODON["".join(cod)]
            for j in range(3):
                syn = 0
                for b in "ACGT":
                    if b == cod[j]: continue
                    new = list(cod); new[j] = b; syn += CODON["".join(new)] == aa
                S += syn / 3.0; N += 1 - syn / 3.0
                for s in rows.get(cp[k + j], []):
                    alt = COMP[s.alt] if g["strand"] == "-" else s.alt
                    new = list(cod); new[j] = alt
                    if CODON["".join(new)] == aa: ds += _pi(c, s, haps)
                    else: dn += _pi(c, s, haps)
        for a, b in g["introns"]:
            Li += max(0, b - a - 8)
            for p, ss in rows.items():
                if a + 4 <= p < b - 4: di += sum(_pi(c, s, haps) for s in ss)
    return dn / N if N else float("nan"), ds / S if S else float("nan"), di / Li if Li else float("nan")


def bio_pin_pis(c, tol=0.08):
    pn, ps, pi_ = coding_diversity(c); exp = c.sim.exp["piN_piS"]
    return (f"piN/piS = {exp:.2f} +- {tol} (planted share of nonsynonymous kept), and piN < intron pi",
            f"piN/piS {pn / ps:.3f} (piN {pn:.5f}, piS {ps:.5f}, intron {pi_:.5f})", abs(pn / ps - exp) <= tol and pn < pi_)


def coding_indels(c, rows_of, carriers_of):
    """(in-frame, total) for private and shared small indels inside CDS; rows_of(gene) -> [(pos0, type, length, item)],
    carriers_of(item) -> haplotypes carrying it. Shared = carried by >= 2 unrelated haplotypes (tree leaves)."""
    out = {"private": [0, 0], "shared": [0, 0]}; leaves = set(c.sim.leaves)
    for gid, g in c.genes.items():
        if gid not in c.R: continue
        for pos0, ty, L, item in rows_of(gid):
            if ty not in ("ins", "del"): continue
            a, b = (pos0 + 1, pos0 + 1 + L) if ty == "del" else (pos0, pos0 + 1)
            if not any(s <= a and b <= e for s, e in g["cds"]): continue
            k = len(set(carriers_of(item)) & leaves)
            if k == 0: continue
            o = out["shared" if k >= 2 else "private"]; o[1] += 1; o[0] += L % 3 == 0
    return out


def bio_inframe_shared_vs_private(c, tol=0.15):
    """Coding indels: in-frame share of those carried by >= 2 unrelated haplotypes against those carried by one.
    Planted: frameshifts on internal branches kept 5%, on leaf branches 50%."""
    r = c.run
    got = coding_indels(c, lambda g: [(s.pos, s.type, s.length, s) for s in r.rows(g)], lambda s: [h for h in r.names if r.gt(s, h) == 1])
    ev = collections.defaultdict(list)
    for e, reg in c.in_region: ev[reg].append((e.pos, e.type, e.length, e))
    tru = coding_indels(c, lambda g: ev.get(g, []), lambda e: e.carriers)
    f = lambda o: _ratio(*o); ex = c.sim.exp
    ok = f(got["shared"]) > f(got["private"]) + 0.2 and abs(f(got["shared"]) - f(tru["shared"])) <= tol and abs(f(got["private"]) - f(tru["private"])) <= tol and got["shared"][1] >= 20
    return (f"in-frame share shared {f(tru['shared']):.2f}, private {f(tru['private']):.2f} (+- {tol}; non-repeat indels alone: {ex['inframe_shared']:.2f}, {ex['inframe_private']:.2f}); shared > private + 0.2",
            f"shared {f(got['shared']):.3f} ({got['shared'][1]}), private {f(got['private']):.3f} ({got['private'][1]})", ok)


def slippage(c):
    """Per repeat class and length bin: (tracts with a whole-unit indel row at the left-aligned position, tracts), and
    the share of those rows that change one unit. Tracts: isolated ones (repeats.scan_tracts) at least 10 bp inside a region."""
    bins = {"mono": [(5, 7), (8, 10), (11, 99)], "di": [(4, 5), (6, 7), (8, 99)], "tri": [(4, 5), (6, 99)]}
    out = {k: [[0, 0] for _ in v] for k, v in bins.items()}; one = [0, 0]
    tr = {ch: scan_tracts(seq) for ch, seq in c.sim.ref.items()}; idx = {ch: [t[0] for t in v] for ch, v in tr.items()}
    for ch, R0, R1, n in c.sim.regions:
        rows = collections.defaultdict(list)
        for s in c.run.rows(n):
            if s.type in ("ins", "del"): rows[s.pos].append(s)
        v = tr[ch]
        for i in range(bisect.bisect_left(idx[ch], R0 + 10), bisect.bisect_left(idx[ch], R1 - 10)):
            s, e, p, unit, units = v[i]
            if e > R1 - 10: continue
            k = CLASS[p]; b = [j for j, (lo, hi) in enumerate(bins[k]) if lo <= units <= hi][0]
            hit = [x for x in rows.get(s - 1, []) if x.length % p == 0]
            out[k][b][1] += 1; out[k][b][0] += bool(hit)
            for x in hit: one[1] += 1; one[0] += x.length == p
    return bins, out, one


def bio_slippage_rises_with_tract_length(c):
    bins, out, one = slippage(c); ex = c.sim.exp["slip_variable_share"]; txt = []; ok = True
    for k in ("mono", "di", "tri"):
        r = [_ratio(*x) for x in out[k]]
        ok &= all(a < b for a, b in zip(r[:-1], r[1:])) and r[-1] >= 1.5 * r[0] and out[k][-1][1] >= 30
        txt.append(k + " " + " < ".join(f"{x:.3f}" for x in r) + f" (n {'/'.join(str(x[1]) for x in out[k])})")
    lo = {k: ex[k][str(bins[k][0][0])] for k in bins}; hi = {k: ex[k][str(bins[k][-1][0])] for k in bins}
    return ("share of tracts with an indel row rises with tract length in every class, longest bin >= 1.5 x shortest (planted, shortest to longest unit count: "
            + ", ".join(f"{k} {lo[k]:.2f} to {hi[k]:.2f}+" for k in bins) + ")", "; ".join(txt), bool(ok))


def bio_slippage_one_unit(c, tol=0.1):
    bins, out, one = slippage(c); exp = c.sim.exp["one_unit_share"]
    return f"one-unit share of repeat indel rows >= {exp - tol:.2f} (planted {exp} of events)", f"{_ratio(*one):.3f} ({one[1]} rows)", one[1] >= 100 and _ratio(*one) >= exp - tol


def _region_diff(c, reg, a, b):
    """(rows that differ, rows compared, jointly aligned bp) between two haplotypes in a region."""
    r = c.run; rows = r.rows(reg)
    if rows:
        g = r.geno[[s.i for s in rows]][:, [r.hidx[a], r.hidx[b]]]; ok = (g != -1).all(axis=1); d = int((g[ok, 0] != g[ok, 1]).sum()); n = int(ok.sum())
    else: d = n = 0
    return d, n, int((c.aligned[(reg, a)] & c.aligned[(reg, b)]).sum())


def bio_sisters_two_of_three(c, lo=0.95):
    """Three gametes of one plant carry two parental copies: in every region (>= 1 kb aligned in all pairs) at least two
    are identical, except where a crossover falls inside the region (1-2 crossovers per contig planted)."""
    ok = tot = 0
    for pl, d in c.sim.plants.items():
        g = d["gametes"]
        for reg in c.R:
            x = [_region_diff(c, reg, g[i], g[j]) for i, j in ((0, 1), (0, 2), (1, 2))]
            if min(v[2] for v in x) < 1000: continue
            tot += 1; ok += any(v[0] == 0 for v in x)
    return f"two of three sister gametes identical in >= {lo} of regions", f"{_ratio(ok, tot):.4f} ({ok}/{tot})", tot >= 100 and ok >= lo * tot


def bio_gamete_vs_parent_copy(c, hi=0.05, lo_zero=0.95):
    """Each gamete against the nearer of its plant's two copies: differing rows per kb jointly aligned. Expected 0 away
    from crossovers; a crossover inside a region leaves up to half the copies' differences."""
    d = kb = 0.0; z = n = 0
    for pl, x in c.sim.plants.items():
        for g in x["gametes"]:
            for reg in c.R:
                v = min((_region_diff(c, reg, g, p) for p in x["copies"]), key=lambda t: (t[0] / max(t[2], 1), -t[2]))
                if v[2] < 1000: continue
                d += v[0]; kb += v[2] / 1000.0; n += 1; z += v[0] == 0
    return (f"gamete against nearer parent copy <= {hi} differing rows per kb, and 0 in >= {lo_zero} of regions",
            f"{d / kb:.4f} per kb, 0 in {_ratio(z, n):.4f} of {n}", n >= 500 and d <= hi * kb and z >= lo_zero * n)


TRUTH = [truth_snp_sensitivity, truth_snp_false_per_kb, truth_indel_nonrepeat_sensitivity, truth_indel_mono_sensitivity, truth_indel_di_sensitivity,
         truth_indel_tri_sensitivity, truth_indel_mid_size_sensitivity, truth_indel_false_per_kb, truth_large_insertions, truth_large_deletions,
         truth_large_false, truth_genotype_accuracy, truth_aligned_share, truth_absent_segment_missing, truth_n_gap_missing,
         truth_diverged_blocks_unaligned, truth_diverged_blocks_noncarriers_aligned, truth_tandem_duplicate_genes]
BIO = [bio_tsd_at_breakpoints, bio_cpg_methylated_ct, bio_pin_pis, bio_inframe_shared_vs_private, bio_slippage_rises_with_tract_length,
       bio_slippage_one_unit, bio_sisters_two_of_three, bio_gamete_vs_parent_copy]
METRICS = collections.OrderedDict((f.__name__, f) for f in TRUTH + BIO)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("sim"); ap.add_argument("prefix"); ap.add_argument("--gff", default=None)
    a = ap.parse_args(); c = Ctx(SimData(a.sim), Run(a.prefix), a.gff); bad = 0
    for k, f in METRICS.items():
        e, m, ok = f(c); bad += not ok; print(f"{'pass' if ok else 'FAIL'}\t{k}\t{e}\t{m}")
    sys.exit(1 if bad else 0)
