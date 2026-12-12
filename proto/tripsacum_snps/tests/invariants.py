#!/usr/bin/env python3
"""Tier 2: invariants that must hold on any run, with zero tolerance. Library + command line.

    invariants.py --prefix PREFIX --assemblies ASSEMBLIES.tsv --regions REGIONS.bed [--fai-dir DIR]

Each check returns (number of items checked, list of violations). Checks:
  codes        genotype codes only in {-1, 0, 1, 2}; matrix shape = rows x names; count columns agree with the matrix
  reference    the reference haplotype (first assembly) is 0 on every row, has no call, and is aligned over every region
  order        rows of a region are contiguous and sorted by position; no duplicate (region, pos, ref, alt) key except
               <INS> rows of different length and <DIV> rows (the documented multi-allele rows)
  rebuild      every aligned interval: reference + the haplotype's calls inside it spell a sequence that occurs in the
               haplotype where the cell was located (cells.tsv window; without cells.tsv, anywhere in the assembly),
               intervals of one cell in order
  repeats      in every simple repeat of the reference (homopolymer >= 5, di/tri >= 4 units; window = repeat +- 5 bp),
               haplotypes whose window lies in one aligned interval and that spell the same window sequence carry the
               same calls there (one representation per allele)
  joint        the joint table equals the table rebuilt from the per-haplotype calls and intervals (joint.py)
"""
import argparse, collections, os, re, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from toylib import Run, need, read_assemblies, read_bed, revcomp
import joint as jt


class Fasta:
    """Random access through a .fai beside the FASTA or in fai_dir/NAME.fai; contig CHR or NAME_CHR."""

    def __init__(self, path, name, fai_dir=None):
        fai = path + ".fai"
        if not os.path.exists(fai) and fai_dir: fai = os.path.join(fai_dir, name + ".fai")
        self.idx = collections.OrderedDict(); self.name = name
        for l in open(fai):
            c, ln, off, lb, lw = l.split("\t")[:5]; self.idx[c] = (int(ln), int(off), int(lb), int(lw))
        self.fh = open(path, "rb"); self.cache = {}

    def contig(self, chrom):
        return chrom if chrom in self.idx else f"{self.name}_{chrom}"

    def fetch(self, c, s, e):
        ln, off, lb, lw = self.idx[c]; s = max(0, s); e = min(ln, e)
        if e <= s: return ""
        self.fh.seek(off + (s // lb) * lw + s % lb)
        raw = self.fh.read(off + ((e - 1) // lb) * lw + (e - 1) % lb + 1 - (off + (s // lb) * lw + s % lb))
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()

    def whole(self):
        """All contigs joined by a separator, plus the reverse complement (for callers without cells.tsv)."""
        if "all" not in self.cache:
            s = "#".join(self.fetch(c, 0, v[0]) for c, v in self.idx.items()); self.cache["all"] = s + "#" + revcomp(s)
        return self.cache["all"]


def repeat_mask(seq, homo=5, units=4):
    """Intervals [s, e) of homopolymers >= homo bp and di/tri-nucleotide tandem repeats >= units copies (as common.py)."""
    iv = [(m.start(), m.end()) for m in re.finditer(r"(A+|C+|G+|T+)", seq) if m.end() - m.start() >= homo]
    for p in (2, 3):
        i = 0; n = len(seq)
        while i < n - p:
            j = i + p
            while j < n and seq[j] == seq[j - p]: j += 1
            run = j - i
            if run >= p * units and len(set(seq[i:i + p])) > 1: iv.append((i, i + (run // p) * p)); i = j - p + 1
            else: i += 1
    iv.sort(); out = []
    for s, e in iv:
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]


def spell(R, R0, calls, s, e):
    """Sequence spelled by reference R (region string starting at R0) + calls over [s, e). None when the calls are
    inconsistent (overlap) or an <INS> has no sequence. Calls partly outside [s, e) are ignored."""
    out = []; p = s
    for c in sorted(calls, key=lambda c: (c.pos0, {"SNP": 0, "ins": 1, "INS": 1}.get(c.type, 2))):
        ns, ne = need(c)
        if c.type not in ("SNP", "ins", "INS", "del", "DEL") or ns < s or ne > e: continue
        q = c.pos0
        if q < p - 1 or (q < p and c.type == "SNP"): return None
        if c.type == "SNP": out.append(R[p - R0:q - R0]); out.append(c.alt); p = q + 1
        else:
            out.append(R[p - R0:q + 1 - R0]); p = max(p, q + 1)
            if c.type in ("del", "DEL"): p = q + 1 + c.length
            elif c.type == "INS":
                if len(c.inserted) != c.length: return None
                out.append(c.inserted)
            else: out.append(c.alt[1:])
    out.append(R[p - R0:e - R0])
    return "".join(out)


def check_codes(run):
    bad = []
    if run.geno.shape != (len(run.sites), len(run.names)): bad.append(f"matrix shape {run.geno.shape} for {len(run.sites)} rows x {len(run.names)} names")
    elif run.geno.size:
        u = set(np.unique(run.geno).tolist()) - {-1, 0, 1, 2}
        if u: bad.append(f"codes {sorted(u)}")
    if not bad and os.path.exists(run.prefix + ".sites.tsv"):
        with open(run.prefix + ".sites.tsv") as f:
            h = f.readline().rstrip("\n").split("\t")
            if "n_alt" in h:
                k = [h.index(x) for x in ("n_alt", "n_ref", "n_missing", "n_other")]
                for i, l in enumerate(f):
                    x = l.rstrip("\n").split("\t"); g = run.geno[i]
                    if [int(x[j]) for j in k] != [int((g == v).sum()) for v in (1, 0, -1, 2)]: bad.append(f"row {i}: counts differ from the matrix")
    return run.geno.size, bad


def check_reference(run, regions, refname):
    bad = []; h = run.hidx[refname]
    if run.geno.size and (run.geno[:, h] != 0).any(): bad.append(f"{int((run.geno[:, h] != 0).sum())} rows with a non-zero reference genotype")
    for c, s, e, n in regions:
        if run.calls.get((n, refname)): bad.append(f"{n}: reference has calls")
        if run.intervals.get((n, refname)) != [(s, e)]: bad.append(f"{n}: reference intervals {run.intervals.get((n, refname))}")
    return len(regions), bad


def check_order(run):
    bad = []; seen = set(); last = None; keys = set(); prev = None
    for s in run.sites:
        if s.region != last:
            if s.region in seen: bad.append(f"{s.region}: rows not contiguous")
            seen.add(s.region); last = s.region; prev = None; keys = set()
        if s.type == "DIV": continue
        if prev is not None and s.pos < prev: bad.append(f"{s.region}: position {s.pos + 1} after {prev + 1}")
        prev = s.pos
        k = (s.pos, s.ref, s.alt, s.length if s.type in ("INS", "DEL") else 0)
        if k in keys: bad.append(f"{s.region}: duplicate row {s.pos + 1} {s.ref[:10]} {s.alt[:10]}")
        keys.add(k)
    return len(run.sites), bad


def check_rebuild(run, regions, fas, refname):
    """fas: {name: Fasta}. Returns (intervals checked, violations)."""
    n = 0; bad = []; rf = fas[refname]
    for chrom, R0, R1, reg in regions:
        R = rf.fetch(rf.contig(chrom), R0, R1)
        for h in run.names:
            ivs = run.intervals.get((reg, h), [])
            if not ivs: continue
            cell = run.cells.get((reg, h))
            if cell and cell.get("contig") in fas[h].idx:
                H = fas[h].fetch(cell["contig"], int(cell["interval_start"]), int(cell["interval_end"]))
                if cell["orientation"] == "-": H = revcomp(H)
            else: H = fas[h].whole()
            at = 0
            for s, e in ivs:
                n += 1; x = spell(R, R0, run.calls.get((reg, h), []), s, e)
                if x is None: bad.append(f"{reg} {h} {s + 1}-{e}: calls overlap or <INS> without sequence"); continue
                if cell:
                    k = H.find(x, at)
                    if k < 0: bad.append(f"{reg} {h} {s + 1}-{e}: reference + calls do not spell the haplotype")
                    else: at = k + len(x)
                elif x not in H: bad.append(f"{reg} {h} {s + 1}-{e}: reference + calls do not spell the haplotype")
    return n, bad


def check_repeats(run, regions, fas, refname, pad=5):
    n = 0; bad = []; rf = fas[refname]
    for chrom, R0, R1, reg in regions:
        R = rf.fetch(rf.contig(chrom), R0, R1); per = {h: run.calls.get((reg, h), []) for h in run.names}
        if not any(per.values()): continue
        for a, b in repeat_mask(R):
            w0, w1 = max(R0, R0 + a - pad), min(R1, R0 + b + pad)
            inw = {h: [c for c in per[h] if w0 <= c.pos0 < w1] for h in run.names}
            if not any(c.type != "SNP" for v in inw.values() for c in v): continue
            w1x = min(R1, max([w1] + [need(c)[1] for v in inw.values() for c in v]))
            groups = collections.defaultdict(set)
            for h in run.names:
                if not run.covered(reg, h, w0, w1x): continue
                x = spell(R, R0, inw[h], w0, w1x)
                if x is not None: groups[x].add(tuple(sorted((c.pos0, c.ref, c.alt, c.type) for c in inw[h])))
            n += 1
            for x, reps in groups.items():
                if len(reps) > 1: bad.append(f"{reg} {chrom}:{w0 + 1}-{w1x}: one sequence, {len(reps)} representations {sorted(reps)[:2]}")
    return n, bad


def check_joint(run, regions):
    names = [r[3] for r in regions]
    rows, G = jt.joint_run(run, names)
    have = [(s.region, s.pos, s.ref, s.alt, s.type, s.length) for s in run.sites if s.type != "DIV"]
    keep = np.array([s.type != "DIV" for s in run.sites], bool)
    bad = []
    if rows != have:
        d = [x for x in rows if x not in set(have)][:2] + [x for x in have if x not in set(rows)][:2]
        bad.append(f"rows differ ({len(rows)} rebuilt, {len(have)} written), e.g. {[(x[0], x[1] + 1, x[2][:8], x[3][:8]) for x in d]}")
    elif not np.array_equal(G, run.geno[keep]):
        i = int(np.argwhere((G != run.geno[keep]).any(axis=1))[0]); bad.append(f"genotypes differ on {int((G != run.geno[keep]).any(axis=1).sum())} rows, first {rows[i][:2]}")
    return len(have), bad


def all_checks(run, regions, asm, fai_dir=None):
    """asm: [(name, fasta)], first = reference. Returns ordered {check: (n, violations)}."""
    fas = {n: Fasta(f, n, fai_dir) for n, f in asm}; ref = asm[0][0]
    out = collections.OrderedDict()
    out["codes"] = check_codes(run); out["reference"] = check_reference(run, regions, ref); out["order"] = check_order(run)
    if run.has_calls:
        out["rebuild"] = check_rebuild(run, regions, fas, ref); out["repeats"] = check_repeats(run, regions, fas, ref)
        out["joint"] = check_joint(run, regions)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True); ap.add_argument("--assemblies", required=True); ap.add_argument("--regions", required=True)
    ap.add_argument("--fai-dir", default=None)
    a = ap.parse_args()
    res = all_checks(Run(a.prefix, need_calls=False), read_bed(a.regions), read_assemblies(a.assemblies), a.fai_dir)
    fail = 0
    print("check\tchecked\tviolations\tfirst")
    for k, (n, bad) in res.items():
        print(f"{k}\t{n}\t{len(bad)}\t{bad[0] if bad else ''}"); fail += bool(bad)
    sys.exit(1 if fail else 0)
