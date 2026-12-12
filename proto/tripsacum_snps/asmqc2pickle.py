#!/usr/bin/env python3
"""Convert `ropebwt3 asmqc-fa --gvcf` output (one gVCF per assembly against Florida a) into the per-gene pickles of
align_call.py / c2pickle.py, so merge.py / metrics.py / discordance.py / cds_indels.py run unchanged.

    # one assembly (run several in parallel): parts/Hxx.pkl.gz + parts/Hxx.cells.tsv + parts/Hxx.issues.tsv
    asmqc2pickle.py hap --base BASELINE_DIR --hap H05 --bed regions.bed --fai-dir FAI --out DIR
    # all parts -> DIR/genes/<gene>.pkl.gz (+ the Florida a self row, all reference, fully aligned)
    asmqc2pickle.py combine --base BASELINE_DIR --bed regions.bed --assemblies assemblies_fasta.tsv --gff REF.gff --fai-dir FAI --out DIR

Source of the calls: BASELINE_DIR/Hxx/gvcf/Hxx.g.vcf only (variants.tsv carries no assembly position and no sequence
of large alleles). The gVCF is sorted in reference order; each region is reached by bisection on byte offsets and
read line by line (never the whole file).

Reading of the gVCF records (asmqc.c qc_gvcf_emit), positions 1-based in the file, 0-based here:
  ref block  REF x, ALT <NON_REF>, END      : reference POS..END aligned base for base to ASM_Start..ASM_End
  REF 1 b, ALT 1 b                          : SNP (aligned column, assembly base ALT at ASM_Start)
  REF 1 b, ALT >= 2 b                       : column POS aligned to ALT[0] (a SNP when ALT[0] != REF) + insertion of
                                              ALT[1:] after POS. asmqc also writes a "replacement" this way (the last
                                              base of a deleted run carries the inserted sequence); the text does not
                                              mark it, so it is read as plain VCF (column aligned, then insertion).
  REF >= 2 b, ALT 1 b                       : column POS aligned to ALT (a SNP when ALT != REF[0]) + deletion of
                                              REF[1:]
  calls are used as written (asmqc left-aligns them itself; no re-normalisation here). Indels >= 50 bp become
  <DEL>/<INS> (common.LARGE); the inserted sequence of every insertion is spelled in the gVCF ALT and is kept in the
  pickle (hash for merge.py). Unaligned reference bases (no syntenic chain, other-chromosome / scaffold chains, N,
  deleted runs without an anchor base) have no record: they are missing. Inversion records (INFO INV: syntenic chain
  against the chromosome's dominant orientation) are used like the others.
Aligned intervals: reference bases covered by a record, split where the assembly position does not continue from the
previous record (assembly jump, strand change). Each piece between such breaks is one block; the haplotype sequence
(hapseq) is the concatenation of the pieces' assembly sequences, each oriented along the reference, re-read from the
assembly FASTA at the gVCF's ASM_Start/ASM_End (so metrics a2 checks the calls against the real assembly).
A ref block whose ASM_Start..ASM_End is not one contiguous run (asmqc warns about these) is split where the
sequence comparison says the jump is; when that fails it is kept as declared (the a2 check then fails on it).
Calls whose span crosses a region end are dropped and the in-region part of their span is removed from the intervals
(as regsnp / c2pickle do). Every record is also checked against the assembly FASTA; mismatches are listed in
parts/Hxx.issues.tsv (they stay in the call set: measurement only).
"""
import argparse, collections, gzip, hashlib, os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import REF, LARGE, Fasta, read_assemblies, read_gff, revcomp, parse_cigar, need, subtract_positions, contig_name

ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=("hap", "combine"))
ap.add_argument("--base", required=True); ap.add_argument("--bed", required=True); ap.add_argument("--fai-dir", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--hap", default="")
ap.add_argument("--assemblies", default=""); ap.add_argument("--gff", default="")
a = ap.parse_args()
NAMES = [l.rstrip("\n").split("\t") for l in open(os.path.join(a.base, "names.tsv")) if l.strip()]   # Hxx name fasta
H2N = {h: n for h, n, f in NAMES}; H2F = {h: f for h, n, f in NAMES}
regs = [l.rstrip("\n").split("\t")[:4] for l in open(a.bed) if l.strip()]
os.makedirs(os.path.join(a.out, "parts"), exist_ok=True)
REFFA = Fasta(H2F["H00"], REF, a.fai_dir)


class GVCF:
    """Bisection access to a coordinate-sorted gVCF (chromosomes in ##contig order)."""
    def __init__(self, fn):
        self.f = open(fn, "rb"); self.order = {}
        while True:
            l = self.f.readline()
            if l.startswith(b"##contig=<ID="): self.order[l[13:].split(b",", 1)[0].decode()] = len(self.order)
            if l.startswith(b"#CHROM"): break
        self.d0 = self.f.tell(); self.f.seek(0, 2); self.size = self.f.tell()

    def key(self, l):
        c, p = l.split(b"\t", 2)[:2]; return (self.order[c.decode()], int(p))

    def line_at(self, o):
        if o <= self.d0: self.f.seek(self.d0)
        else: self.f.seek(o - 1); self.f.readline()
        p = self.f.tell(); return p, self.f.readline()

    def first_ge(self, target):
        lo, hi = self.d0, self.size
        while lo < hi:
            mid = (lo + hi) // 2; p, l = self.line_at(mid)
            if not l or self.key(l) >= target: hi = mid
            else: lo = mid + 1
        return self.line_at(lo)[0]

    def prev_start(self, p):
        """Start of the line before the line starting at p (p itself when p is the first data line)."""
        if p <= self.d0: return self.d0
        w = 1 << 16
        while True:
            s = max(self.d0, p - 1 - w); self.f.seek(s); buf = self.f.read(p - 1 - s); i = buf.rfind(b"\n")
            if i >= 0: return s + i + 1
            if s == self.d0: return self.d0
            w *= 4

    def records(self, chrom, r0, r1):
        """Records with 0-based POS in [r0 - 1 (the record covering r0 - 1, if any), r1)."""
        if chrom not in self.order: return
        ci = self.order[chrom]; p = self.prev_start(self.first_ge((ci, r0 + 1))); self.f.seek(p)
        while True:
            l = self.f.readline()
            if not l: return
            k = self.key(l)
            if k[0] < ci: continue
            if k[0] > ci or k[1] - 1 >= r1: return
            yield l.decode().rstrip("\n").split("\t")


def info(s):
    d = {}
    for x in s.split(";"):
        if "=" in x: k, v = x.split("=", 1); d[k] = v
        else: d[x] = True
    return d


def runs_of(rec, refseq_at, afa, actg, issues, cell):
    """Column runs of one gVCF record and its variant tuples (chrom coords).
    run: ("=", p0, n, a0, sd) | ("X", p0, 1, a0, sd, base) | ("D", p0, n) | ("I", p0 (= anchor + 1), n, a0, sd, seq)."""
    chrom, pos, _, R, ALT, _, _, INFO = rec[:8]; p0 = int(pos) - 1; I = info(INFO); alt = ALT.split(",")[0]
    sd = -1 if I.get("ASM_Strand") == "-" else 1; as0 = int(I["ASM_Start"]) - 1; ae0 = int(I["ASM_End"]) - 1
    inv = "INV" in I; runs = []; vs = []
    if alt == "<NON_REF>":
        n = int(I["END"]) - p0
        if ae0 == as0 + sd * (n - 1): runs.append(("=", p0, n, as0, sd))
        else:   # not one contiguous assembly run: find the jump by sequence (forward from ASM_Start, back from ASM_End)
            rs = refseq_at(p0, p0 + n)
            fw = afa.fetch(actg, as0, as0 + n) if sd > 0 else revcomp(afa.fetch(actg, as0 - n + 1, as0 + 1))
            bw = afa.fetch(actg, ae0 - n + 1, ae0 + 1) if sd > 0 else revcomp(afa.fetch(actg, ae0, ae0 + n))
            mf = next((i for i in range(min(len(fw), n)) if fw[i] != rs[i]), min(len(fw), n))
            mb = next((i for i in range(min(len(bw), n)) if bw[len(bw) - 1 - i] != rs[n - 1 - i]), min(len(bw), n))
            if mf + mb >= n and 0 < mf < n:
                runs.append(("=", p0, mf, as0, sd)); runs.append(("=", p0 + mf, n - mf, ae0 - sd * (n - mf - 1), sd)); kind = "split"
            else: runs.append(("=", p0, n, as0, sd)); kind = "unsplit"
            issues.append((cell, "refblock_noncontiguous_" + kind, chrom, pos, R, ALT, INFO))
        return runs, vs, inv
    if len(R) == 1 and len(alt) == 1 and alt == R:     # replacement of one base by the same base (asmqc carrier record): a match
        runs.append(("=", p0, 1, as0, sd))
    elif len(R) == 1 and len(alt) == 1:
        runs.append(("X", p0, 1, as0, sd, alt)); vs.append((p0, R, alt, "SNP", 1, "", ""))
    elif len(R) == 1 and len(alt) >= 2:
        b, S = alt[0], alt[1:]
        runs.append(("=", p0, 1, as0, sd) if b == R else ("X", p0, 1, as0, sd, b))
        if b != R: vs.append((p0, R, b, "SNP", 1, "", ""))
        runs.append(("I", p0 + 1, len(S), as0 + sd, sd, S))
        if ae0 != as0 + sd * len(S): issues.append((cell, "insertion_asm_end_mismatch", chrom, pos, R, ALT[:60], INFO))
        if len(S) >= LARGE: vs.append((p0, R, "<INS>", "INS", len(S), hashlib.md5(S.encode()).hexdigest()[:12], S))
        else: vs.append((p0, R, R + S, "ins", len(S), "", ""))
    elif len(R) >= 2 and len(alt) == 1:
        L = len(R) - 1
        runs.append(("=", p0, 1, as0, sd) if alt == R[0] else ("X", p0, 1, as0, sd, alt))
        if alt != R[0]: vs.append((p0, R[0], alt, "SNP", 1, "", ""))
        runs.append(("D", p0 + 1, L))
        if L >= LARGE: vs.append((p0, R[0], "<DEL>", "DEL", L, "", ""))
        else: vs.append((p0, R, R[0], "del", L, "", ""))
    else:
        issues.append((cell, "record_shape_unknown", chrom, pos, R[:60], ALT[:60], INFO)); return [], [], inv
    if alt == R: issues.append((cell, "alt_equals_ref", chrom, pos, R, ALT, INFO))
    return runs, vs, inv


def run_hap(h):
    name = H2N[h]; afa = Fasta(H2F[h], name, a.fai_dir); G = GVCF(os.path.join(a.base, h, "gvcf", h + ".g.vcf"))
    chains = collections.defaultdict(list)                 # other_chr / scaffold / inv chain spans on the reference
    for l in open(os.path.join(a.base, h, "chains.tsv")):
        x = l.rstrip("\n").split("\t")
        if x[0] == "ref_seq": continue
        chains[(x[0].split("_", 1)[1], x[8])].append((int(x[1]), int(x[2])))
    out = {}; cells = []; issues = []
    for chrom, s, e, g in regs:
        R0, R1 = int(s), int(e); cell = f"{g}:{h}"; ctg_cache = {}
        RS = REFFA.fetch(f"{REF}_{chrom}", R0 - 1, R1 + 1)           # region +/- 1 base for REF checks
        def refseq_at(x, y, RS=RS, R0=R0):
            if R0 - 1 <= x and y <= R1 + 1: return RS[x - R0 + 1:y - R0 + 1]
            return REFFA.fetch(f"{REF}_{chrom}", x, y)
        allruns = []; allvs = []; invbp = 0; actg = None; nrec = 0
        for rec in G.records(chrom, R0, R1):
            I = info(rec[7]); actg = ctg_cache.setdefault(I["ASM_Chr"], contig_name(afa, name, I["ASM_Chr"])); nrec += 1
            rv = rec[3]; p0 = int(rec[1]) - 1
            if refseq_at(p0, p0 + len(rv)) != rv: issues.append((cell, "REF_not_reference", rec[0], rec[1], rv[:60], rec[4][:60], rec[7]))
            runs, vs, inv = runs_of(rec, refseq_at, afa, actg, issues, cell)
            allruns.extend(runs); allvs.extend(vs)
            if inv: invbp += sum(max(0, min(r[1] + r[2], R1) - max(r[1], R0)) for r in runs if r[0] != "I")
        # pieces: break where the reference or the assembly position does not continue
        pieces = []; cur = None; nexta = None; nextr = None; sdc = None
        for r in allruns:
            op = r[0]
            if op == "D": cont = cur is not None and r[1] == nextr
            elif op == "I": cont = cur is not None and r[1] == nextr and r[4] == sdc and r[3] == nexta
            else: cont = cur is not None and r[1] == nextr and r[4] == sdc and r[3] == nexta
            if not cont:
                cur = []; pieces.append(cur); sdc = r[4] if op != "D" else None; nexta = None
            cur.append(r)
            if op in ("=", "X"): nextr = r[1] + r[2]; nexta = r[3] + r[4] * r[2]; sdc = r[4]
            elif op == "D": nextr = r[1] + r[2]
            else: nexta = r[3] + r[4] * r[2]
        hapseq = []; hoff = 0; blocks = []; ivs = []; nbad = collections.Counter(); amin = amax = None; strand_bp = collections.Counter()
        for pc in pieces:
            if all(r[0] == "D" for r in pc): continue           # unanchored deleted run (cannot happen: asmqc writes no record)
            sd = next(r[4] for r in pc if r[0] != "D")
            apos = [(r[3], r[3] + r[4] * (r[2] - 1)) for r in pc if r[0] != "D" and r[2] > 0]
            lo = min(min(x) for x in apos); hi = max(max(x) for x in apos)
            amin = lo if amin is None else min(amin, lo); amax = hi if amax is None else max(amax, hi)
            seq = afa.fetch(actg, lo, hi + 1)
            if sd < 0: seq = revcomp(seq)
            idx = (lambda x: x - lo) if sd > 0 else (lambda x: hi - x)
            ops = []; rstart = pc[0][1]; hstart = None; r_end = rstart
            for r in pc:
                op = r[0]
                if op == "D": ops.append(f"{r[2]}D"); r_end = r[1] + r[2]; continue
                hi_ = idx(r[3])
                if hstart is None: hstart = hoff + hi_ - (0 if pc[0][0] != "D" else 0)
                if op == "=":
                    ops.append(f"{r[2]}="); strand_bp[sd] += r[2]
                    if seq[hi_:hi_ + r[2]] != refseq_at(r[1], r[1] + r[2]): nbad[("match_run_differs_from_assembly", r[1] + 1, r[2])] += 1
                    r_end = r[1] + r[2]
                elif op == "X":
                    ops.append("1X"); strand_bp[sd] += 1
                    if seq[hi_:hi_ + 1] != r[5]: nbad[("snp_base_differs_from_assembly", r[1] + 1, 1)] += 1
                    r_end = r[1] + 1
                else:
                    ops.append(f"{r[2]}I")
                    if seq[hi_:hi_ + r[2]] != r[5]: nbad[("inserted_seq_differs_from_assembly", r[1], r[2])] += 1
            if pc[0][0] == "D": hstart = hoff                     # (pieces never start with D: kept for safety)
            blocks.append((rstart, hstart, "".join(ops))); ivs.append((rstart, r_end))
            hapseq.append(seq); hoff += len(seq)
        for k in nbad: issues.append((cell, k[0], chrom, str(k[1]), f"len={k[2]}", "", "piece_asm=%s" % (actg,)))
        # clip blocks and intervals to the region; drop calls crossing a region end and cut their in-region span
        cb = []
        for rs, hs, cig in blocks:
            r = rs; q = hs; ops = []; br = bq = None
            for n, op in parse_cigar(cig):
                if op == "I":
                    if br is not None and R0 < r < R1: ops.append(f"{n}I")
                    q += n; continue
                s0, e0 = max(r, R0), min(r + n, R1)
                if s0 < e0:
                    if br is None: br = s0; bq = q + (0 if op == "D" else s0 - r)
                    ops.append(f"{e0 - s0}{op}")
                r += n
                if op != "D": q += n
            if br is not None and ops: cb.append((br - R0, bq, "".join(ops)))
        iv = [(max(x, R0), min(y, R1)) for x, y in ivs if max(x, R0) < min(y, R1)]
        cut = [q for v in allvs for lo, hi in [need(v)] if (lo < R0 < hi or lo < R1 < hi) for q in range(max(lo, R0), min(hi, R1))]
        if cut: iv = subtract_positions(iv, cut)
        keep = sorted(v for v in allvs if any(x <= need(v)[0] and need(v)[1] <= y for x, y in iv))
        n_drop_out = sum(1 for v in allvs if need(v)[1] <= R0 or need(v)[0] >= R1)
        n_drop_edge = sum(1 for v in allvs if any(lo < R0 < hi or lo < R1 < hi for lo, hi in [need(v)]))
        n_drop_break = len(allvs) - len(keep) - n_drop_out - n_drop_edge
        dom = "+" if strand_bp[1] >= strand_bp[-1] else "-"
        rec = dict(status="aligned" if iv else "no_record", variants=keep, intervals=iv, blocks=cb if iv else [], hapseq="".join(hapseq) if iv else "",
                   mode="asmqc", n_masked=0, strand=dom, contig=actg or "", ws=amin if amin is not None else -1, we=amax + 1 if amax is not None else -1)
        out[g] = rec
        oc = chains.get((chrom, "other_chr"), []) + chains.get((chrom, "scaffold"), [])
        ocbp = len({q for x, y in oc if x < R1 and y > R0 for q in range(max(x, R0), min(y, R1))})
        cells.append((g, h, name, R1 - R0, nrec, len(pieces), sum(y - x for x, y in iv), invbp, ocbp, len(keep), n_drop_edge, n_drop_break,
                      int(strand_bp[1] > 0 and strand_bp[-1] > 0), sum(len(x) for x in hapseq)))
    with gzip.open(os.path.join(a.out, "parts", h + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(out, o)
    with open(os.path.join(a.out, "parts", h + ".cells.tsv"), "w") as o:
        o.write("gene\thap\tassembly\tregion_bp\tn_records\tn_pieces\taligned_bp\tinv_bp\tother_chr_chain_bp\tn_calls\tdropped_region_end\tdropped_piece_break\tmixed_strand\thapseq_bp\n")
        for c in cells: o.write("\t".join(map(str, c)) + "\n")
    with open(os.path.join(a.out, "parts", h + ".issues.tsv"), "w") as o:
        o.write("cell\tissue\tchrom\tpos\tref\talt\tinfo\n")
        for x in issues: o.write("\t".join(map(str, x)) + "\n")
    print(f"{h} {name}: {len(regs)} regions, issues {collections.Counter(x[1] for x in issues)}", file=sys.stderr)


def run_combine():
    ASM = read_assemblies(a.assemblies); names = [n for n, f in ASM]
    GFF = read_gff(a.gff, {r[3] for r in regs})
    N2H = {n: h for h, n in H2N.items()}; parts = {}
    for h in sorted(H2N):
        if h == "H00": continue
        parts[H2N[h]] = pickle.load(gzip.open(os.path.join(a.out, "parts", h + ".pkl.gz")))
    os.makedirs(os.path.join(a.out, "genes"), exist_ok=True)
    for chrom, s, e, g in regs:
        R0, R1 = int(s), int(e); R = REFFA.fetch(f"{REF}_{chrom}", R0, R1)
        d = dict(gene=g, chrom=chrom, R0=R0, R1=R1, ref=R, strand=GFF[g]["strand"], haps={})
        for n in names:
            if n == REF:   # self row as in the C runs: all reference, whole region one aligned interval
                d["haps"][n] = dict(status="aligned", variants=[], intervals=[(R0, R1)], blocks=[(0, 0, f"{R1 - R0}=")], hapseq=R, mode="ref",
                                    n_masked=0, strand="+", contig=f"{REF}_{chrom}", ws=R0, we=R1)
            else: d["haps"][n] = parts[n][g]
        with gzip.open(os.path.join(a.out, "genes", g + ".pkl.gz"), "wb", compresslevel=1) as o: pickle.dump(d, o)
    print(f"{len(regs)} regions written to {a.out}/genes", file=sys.stderr)


if a.mode == "hap": run_hap(a.hap)
else: run_combine()
