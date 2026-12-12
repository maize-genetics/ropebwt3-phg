"""Shared helpers for the Tripsacum pangenome SNP prototype (proto/tripsacum_snps).

FASTA access through .fai (own index directory allowed, so nothing is written next to read-only FASTAs), reverse
complement, simple-repeat mask, variant calling from a CIGAR with left normalisation, GFF reading.
"""
import hashlib, os, re

REF = os.environ.get("REGSNP_REF", "Td-FL-9056069-6-REFERENCE-PanAnd-2.0a")   # reference assembly name (REGSNP_REF for other panels)
T066 = ("T066p-gC030", "T066p-gC031", "T066p-gC032")
ONE_PER_PLANT = ["Td-FL-9056069-6-REFERENCE-PanAnd-2.0a", "Td-C062-T156", "Td-C062-T020", "Td-Pete2-hap1", "T007p-copy1",
                 "C009-T009", "C009-T086", "C011-T055", "C023-unknown", "C027-T065", "C050-T102", "C070-T158", "C076-T198",
                 "C081-T093"]
LARGE = 50                       # indels >= LARGE bp become one symbolic <DEL>/<INS> event
_comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_comp)[::-1]


def read_assemblies(path):
    out = []
    for l in open(path):
        if l.strip(): n, f = l.rstrip("\n").split("\t")[:2]; out.append((n, f))
    return out


class Fasta:
    """Random access to a FASTA through a .fai (looked up beside the FASTA, then in fai_dir/NAME.fai)."""
    def __init__(self, path, name, fai_dir):
        fai = path + ".fai"
        if not os.path.exists(fai): fai = os.path.join(fai_dir, name + ".fai")
        self.idx = {}
        for l in open(fai):
            c, ln, off, lb, lw = l.split("\t")[:5]; self.idx[c] = (int(ln), int(off), int(lb), int(lw))
        self.path = path; self.fh = None

    def length(self, c):
        return self.idx[c][0]

    def fetch(self, c, s, e):
        ln, off, lb, lw = self.idx[c]; s = max(0, s); e = min(ln, e)
        if e <= s: return ""
        if self.fh is None: self.fh = open(self.path, "rb")
        b0 = off + (s // lb) * lw + s % lb; b1 = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        self.fh.seek(b0); raw = self.fh.read(b1 - b0)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()


def contig_name(fa, assembly, chrom):
    """FASTA contig for a chromosome: reference FASTAs prefix the assembly name."""
    for c in (chrom, f"{assembly}_{chrom}"):
        if c in fa.idx: return c
    raise KeyError(f"{assembly}: no contig for {chrom}")


def repeat_mask(seq, homo=5, units=4):
    """Intervals [s, e) of homopolymers >= homo bp and di/tri-nucleotide tandem repeats >= units copies."""
    iv = []
    for m in re.finditer(r"(A+|C+|G+|T+)", seq):
        if m.end() - m.start() >= homo: iv.append((m.start(), m.end()))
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


def parse_cigar(c):
    return [(int(n), op) for n, op in re.findall(r"(\d+)([=XIDM])", c)]


def call_variants(ref, hap, blocks, bound_of, norm="hap"):
    """Variants from alignment blocks. ref: region sequence; hap: oriented haplotype window; blocks: list of
    (rs, hs, cigar) in region / window coordinates; bound_of(r) -> start of the aligned interval containing r.
    norm="hap" (default): left-align each gap only through the run of matches before it in this alignment, keeping a
      matched anchor base (GATK LeftAlignIndels-like); the calls always spell the haplotype exactly.
    norm="ref": bcftools-norm-like, shift against the reference alone (bounded by the aligned interval start); can move
      an indel across the haplotype's own SNPs, so the call set may no longer spell the haplotype.
    Returns list of (pos0 anchor/SNP in region coords, REF, ALT, type, length, hash, inserted seq for INS or '').
    SNP runs (adjacent mismatches) are split into single SNPs; adjacent I and D are kept as two events."""
    out = []
    for rs, hs, cig in blocks:
        r, h = rs, hs; prev_eq = 0                               # length of the match run just before the current op
        for n, op in parse_cigar(cig):
            if op in "=M": r += n; h += n; prev_eq = n; continue
            if op == "X":
                for k in range(n): out.append((r + k, ref[r + k], hap[h + k], "SNP", 1, "", ""))
                r += n; h += n; prev_eq = 0; continue
            b = bound_of(r)
            lim = (prev_eq - 1) if norm == "hap" else (r - 1 - b)  # max shift keeping an anchor base inside the limit
            if op == "D":
                p = r; L = n; sh = 0
                while sh < lim and p - 1 > b and ref[p - 1] == ref[p + L - 1]: p -= 1; sh += 1
                if p - 1 < b: p = r
                a = p - 1
                if L >= LARGE: out.append((a, ref[a], "<DEL>", "DEL", L, "", ""))
                else: out.append((a, ref[a:p + L], ref[a], "del", L, "", ""))
                r += n
            elif op == "I":
                S = hap[h:h + n]; p = r; sh = 0
                while sh < lim and p - 1 > b and ref[p - 1] == S[-1]: S = S[-1] + S[:-1]; p -= 1; sh += 1
                a = p - 1
                if n >= LARGE: out.append((a, ref[a], "<INS>", "INS", n, hashlib.md5(S.encode()).hexdigest()[:12], S))
                else: out.append((a, ref[a], ref[a] + S, "ins", n, "", ""))
                h += n
            prev_eq = 0
    return out


def n_positions(ref, hap, blocks):
    """Region positions where the reference base is N or is aligned (=/X) to an N of the haplotype."""
    out = []
    for rs, hs, cig in blocks:
        r, h = rs, hs
        for n, op in parse_cigar(cig):
            if op in "=XM":
                for k in range(n):
                    if ref[r + k] == "N" or hap[h + k] == "N": out.append(r + k)
                r += n; h += n
            elif op == "D":
                out.extend(r + k for k in range(n) if ref[r + k] == "N"); r += n
            else:
                if "N" in hap[h:h + n]: out.extend([r - 1, r] if r > rs else [r])
                h += n
    return out


def subtract_positions(ivs, pos):
    """Remove single positions from sorted [s, e) intervals."""
    if not pos: return ivs
    bad = sorted(set(pos)); out = []
    for s, e in ivs:
        cur = s
        for p in bad:
            if p < cur or p >= e: continue
            if p > cur: out.append((cur, p))
            cur = p + 1
        if cur < e: out.append((cur, e))
    return out


def read_gff(path, genes=None):
    """gene -> dict(chrom, start0, end, strand, exons [(s0,e)], cds [(s0,e,phase)], utr5, utr3) for the first mRNA."""
    G = {}; m2g = {}
    for l in open(path):
        if l[0] == "#": continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9: continue
        at = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if f[2] == "gene":
            g = at["ID"]
            if genes is None or g in genes:
                G[g] = dict(chrom=f[0], start0=int(f[3]) - 1, end=int(f[4]), strand=f[6], cds=[], utr5=[], utr3=[], mrna=None)
        elif f[2] == "mRNA":
            g = at["Parent"]
            if g in G and G[g]["mrna"] is None: G[g]["mrna"] = at["ID"]; m2g[at["ID"]] = g
        elif f[2] in ("CDS", "five_prime_UTR", "three_prime_UTR"):
            p = at.get("Parent")
            if p in m2g:
                k = {"CDS": "cds", "five_prime_UTR": "utr5", "three_prime_UTR": "utr3"}[f[2]]
                G[m2g[p]][k].append((int(f[3]) - 1, int(f[4])))
    for g, d in G.items():
        feats = sorted(d["cds"] + d["utr5"] + d["utr3"]); ex = []
        for s, e in feats:
            if ex and s <= ex[-1][1]: ex[-1][1] = max(ex[-1][1], e)
            else: ex.append([s, e])
        d["exons"] = [tuple(x) for x in ex]; d["cds"].sort(); d["utr5"].sort(); d["utr3"].sort()
        d["introns"] = [(ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)]
    return G


def span(v):
    """(kind, start, end) of a variant: SNP base [a, a+1); deletion deleted bases [a+1, a+1+L); insertion boundary a+1."""
    p, r, al, ty, L = v[:5]
    if ty == "SNP": return ("S", p, p + 1)
    if ty in ("del", "DEL"): return ("D", p + 1, p + 1 + L)
    return ("I", p + 1, p + 1)


def need(v):
    """Reference interval that must be aligned to genotype the variant: SNP base; deletion anchor + deleted bases;
    insertion both flanking bases."""
    k, s, e = span(v)
    return (s, e) if k == "S" else (s - 1, e) if k == "D" else (s - 1, s + 1)


def overlaps(x, v):
    """Does haplotype variant v (a different allele) make the haplotype not-reference at row x?"""
    kx, sx, ex = span(x); kv, sv, ev = span(v)
    if kx in "SD":
        if kv in "SD": return sv < ex and sx < ev
        return sx < sv < ex                                      # insertion strictly inside the SNP/deleted bases
    if kv == "I": return sv == sx                                # x is an insertion at boundary sx
    if kv == "D": return sv <= sx - 1 and sx < ev                # deletion removes bases on both sides of the boundary
    return False


def allele_keys(varlists, ins_tol=0.10):
    """Allele key per variant. Large INS at one position are one allele when lengths are within ins_tol (single linkage
    on sorted lengths); large DEL keyed by position and length; small variants by position, REF, ALT."""
    import collections
    bigins = collections.defaultdict(list)
    for j, vl in enumerate(varlists):
        for v in vl:
            if v[3] == "INS": bigins[v[0]].append((v[4], j, v))
    insclu = {}
    for p, lst in bigins.items():
        lst.sort(key=lambda x: x[0]); cl = 0; prev = None
        for L, j, v in lst:
            if prev is not None and L > prev * (1 + ins_tol): cl += 1
            insclu[(p, j, L, v[5])] = ("INS", p, cl); prev = L
    out = []
    for j, vl in enumerate(varlists):
        kl = []
        for v in vl:
            if v[3] == "INS": k = insclu[(v[0], j, v[4], v[5])]
            elif v[3] == "DEL": k = ("DEL", v[0], v[4])
            else: k = (v[3], v[0], v[1], v[2])
            kl.append((k, v))
        out.append(kl)
    return out


def joint_table(varlists, ivlists, ins_tol=0.10, B=100):
    """Union of alleles over haplotypes and their genotype codes: 0 ref, 1 alt, -1 not aligned (the needed interval is
    not inside one aligned interval), 2 another allele of the haplotype overlaps the row (other alt, inside a
    deletion, ...). Returns keys (sorted by position), alle {key: [(hap, variant)]}, rows int8 [keys x haps], keyed."""
    import collections, numpy as np
    keyed = allele_keys(varlists, ins_tol); nH = len(varlists)
    alle = collections.OrderedDict()
    for j, kl in enumerate(keyed):
        for k, v in kl: alle.setdefault(k, []).append((j, v))
    keys = sorted(alle, key=lambda k: (k[1], k[0]))
    buckets = [collections.defaultdict(list) for _ in range(nH)]
    for j, kl in enumerate(keyed):
        for kk, v in kl:
            lo, hi = need(v)
            for b in range(lo // B, hi // B + 1): buckets[j][b].append((kk, v))
    rows = np.zeros((len(keys), nH), np.int8)
    for ri, k in enumerate(keys):
        carriers = alle[k]; vx = carriers[0][1]; ns, ne = need(vx); cset = {j for j, v in carriers}
        for j in range(nH):
            if not any(s <= ns and ne <= e for s, e in ivlists[j]): rows[ri, j] = -1; continue
            if j in cset: rows[ri, j] = 1; continue
            other = any(kk != k and overlaps(vx, vv) for b in range(ns // B, ne // B + 1) for kk, vv in buckets[j].get(b, ()))
            rows[ri, j] = 2 if other else 0
    return keys, alle, rows, keyed


def refmap(blocks):
    """Reference position -> haplotype position for bases aligned by =/X (same coordinates as the blocks)."""
    m = {}
    for rs, hs, cig in blocks:
        r, h = rs, hs
        for n, op in parse_cigar(cig):
            if op in "=XM":
                for k in range(n): m[r + k] = h + k
                r += n; h += n
            elif op == "D": r += n
            else: h += n
    return m


def repeat_representations(R, haps, flank=5, ivs=None):
    """Simple repeats (homopolymer >= 5, di/tri >= 4 units) with an indel: per repeat, haplotypes aligned across the
    repeat +/- flank (both flank bases aligned by =/X) are grouped by their local sequence; a group of >= 2 haplotypes
    whose local sequence differs from the reference and that contains an indel call is one event; it has more than
    one representation when its haplotypes carry different sets of variant calls over the window.
    haps: list of (H, blocks, variants in region coords); ivs: optional aligned intervals per haplotype (region coords),
    a haplotype then counts only when the window and its edges lie inside one of them. Returns (events, events_multi, details)."""
    rep = repeat_mask(R); events = 0; multi = 0; det = []
    for s, e in rep:
        w0, w1 = s - flank, e + flank                       # window [w0, w1)
        if w0 < 1 or w1 >= len(R): continue
        groups = {}
        for j, (H, blocks, vars_) in enumerate(haps):
            if not blocks: continue
            if ivs is not None and not any(x <= w0 - 1 and w1 + 1 <= y for x, y in ivs[j]): continue   # window inside one aligned interval
            m = blocks_map_cache(blocks)
            if (w0 - 1) not in m or w1 not in m: continue
            loc = H[m[w0 - 1] + 1:m[w1]]
            vs = tuple(sorted((v[0], v[1], v[2], v[3], v[4]) for v in vars_ if need(v)[0] < w1 and need(v)[1] > w0))
            groups.setdefault(loc, []).append((j, vs))
        for loc, mem in groups.items():
            if loc == R[w0:w1] or len(mem) < 2: continue
            if not any(v[3] in ("del", "ins", "DEL", "INS") for j, vs in mem for v in vs): continue
            events += 1; reps = {vs for j, vs in mem}
            if len(reps) > 1: multi += 1; det.append((s, e, len(mem), len(reps)))
    return events, multi, det


_bm = {}
def blocks_map_cache(blocks):
    k = id(blocks)
    if k not in _bm:
        if len(_bm) > 64: _bm.clear()
        _bm[k] = (blocks, refmap(blocks))
    return _bm[k][1]


CODON = {}
_b = "TCAG"; _aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _x in enumerate(_b):
    for _j, _y in enumerate(_b):
        for _k, _z in enumerate(_b): CODON[_x + _y + _z] = _aa[16 * _i + 4 * _j + _k]
_cmp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def cds_positions(ann):
    """Chrom 0-based CDS positions in transcript order (5' to 3' of the mRNA)."""
    p = [q for s, e in sorted(ann["cds"]) for q in range(s, e)]
    return p if ann["strand"] == "+" else p[::-1]


def cds_seq(ann, base_at):
    """CDS sequence in transcript orientation; base_at(pos0) gives the reference base (forward strand)."""
    s = [base_at(q) for q in cds_positions(ann)]
    return "".join(s) if ann["strand"] == "+" else "".join(_cmp.get(b, "N") for b in s)


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3))


def model_check(cds):
    """Clean model: length multiple of 3, starts ATG, ends with a stop codon, no internal stop."""
    pr = translate(cds); m3 = len(cds) % 3 == 0
    atg = cds[:3] == "ATG"; stop = m3 and len(pr) > 0 and pr[-1] == "*"; internal = pr[:-1].count("*") if stop else pr.count("*")
    return dict(len=len(cds), mult3=m3, atg=atg, stop_end=stop, internal_stops=internal,
                clean=m3 and atg and stop and internal == 0, first=cds[:3], last=cds[-3:], protein=pr)


class Lift:
    """Panel lift (ropebwt3 lift): per carrier sequence, points (carrier forward start, reference forward start)."""
    def __init__(self, fn, lens):
        import numpy as np
        hdr = open(fn, "rb").read(21); assert hdr[:5] == b"LIFT\x01"
        self.n_seq, self.n_pt = np.frombuffer(hdr[5:21], np.int64)
        self.off = np.fromfile(fn, np.int64, count=self.n_seq + 1, offset=21)
        dt = np.dtype([("cpos", "<i8"), ("rpos", "<i8"), ("csid", "<i4"), ("rsid", "<i4")])
        self.pt = np.memmap(fn, dt, "r", offset=21 + 8 * (self.n_seq + 1), shape=(self.n_pt,))
        self.names = [l.split("\t")[0] for l in open(lens)]; self.sidx = {n: i for i, n in enumerate(self.names)}

    def points(self, hap, chrom, r0, r1):
        """Points of contig HAP_chrom mapping to reference chrom in [r0, r1), sorted by reference position."""
        import numpy as np
        cs = self.sidx.get(f"{hap}_{chrom}")
        if cs is None: return np.zeros(0, np.int64), np.zeros(0, np.int64)
        s = np.asarray(self.pt[self.off[cs]:self.off[cs + 1]]); rs = self.sidx[f"{REF}_{chrom}"]
        s = s[(s["rsid"] == rs) & (s["rpos"] >= r0) & (s["rpos"] < r1)]; o = np.argsort(s["rpos"], kind="stable")
        return s["rpos"][o], s["cpos"][o]


def lift_chain(r, c):
    """Collinear chain of lift points (as liftlocate.py): returns (orientation, indices)."""
    import numpy as np
    best = None
    for o in (1, -1):
        cc = o * c; n = len(r); f = [1.0] * n; p = [-1] * n
        for i in range(n):
            for j in range(max(0, i - 50), i):
                dr = r[i] - r[j]; dc = cc[i] - cc[j]
                if dr <= 0 or dc <= 0 or dc > 3 * dr + 30000: continue
                s = f[j] + 1 - min(1.0, abs(dc - dr) / 20000)
                if s > f[i]: f[i] = s; p[i] = j
        if n == 0: continue
        i = int(np.argmax(f)); idx = []
        while i >= 0: idx.append(i); i = p[i]
        idx = idx[::-1]
        if best is None or len(idx) > len(best[1]): best = (o, idx)
    return best
