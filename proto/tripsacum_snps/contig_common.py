"""Shared helpers for contig_scan.py and blockdiv_scan.py (alignment contiguity and masked-block divergence of a regsnp
run converted to unit-level pickles by c2pickle.py; pickle fields as in ropebwt3-phg-proto/proto/tripsacum_snps/README.md).

Coordinates: pickle intervals are chromosome 0-based half-open; blocks are (reference start relative to R0, start in the
oriented haplotype window hapseq, cigar of = X I D)."""
import re

CIG = re.compile(r"(\d+)([=XIDM])")


def parse_blocks(blocks, R0):
    """-> list of dict(rs, re (chrom), hs, he (window), ops [(n, op)])."""
    out = []
    for rs, hs, cig in blocks:
        ops = [(int(n), op) for n, op in CIG.findall(cig)]
        r, q = rs + R0, hs
        for n, op in ops:
            if op in "=XMD": r += n
            if op in "=XMI": q += n
        out.append(dict(rs=rs + R0, re=r, hs=hs, he=q, ops=ops))
    return out


def hpos(b, x, mode):
    """Haplotype window offset at chrom reference position x inside block b. mode 'start': first haplotype base of
    reference x (insertions just before x excluded); 'end': offset after reference x - 1 (insertions at x excluded)."""
    r, q = b["rs"], b["hs"]
    for n, op in b["ops"]:
        if op == "I":
            if r == x and mode == "end": return q
            q += n; continue
        if r <= x < r + n or (mode == "end" and r == x):
            return q + (x - r if op != "D" else 0)
        r += n
        if op != "D": q += n
    return q


def hap_over(b, hapseq, s, e):
    """Haplotype sequence aligned to chrom reference [s, e) inside block b."""
    return hapseq[hpos(b, s, "start"):hpos(b, e, "end")]


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]


def subtract(A, B):
    """Intervals A minus intervals B (both sorted lists of (s, e))."""
    out = []
    for s, e in A:
        cur = s
        for x, y in B:
            if y <= cur or x >= e: continue
            if x > cur: out.append((cur, x))
            cur = max(cur, y)
        if cur < e: out.append((cur, e))
    return out


def ovl(iv, s, e):
    return sum(max(0, min(e, y) - max(s, x)) for x, y in iv)


def window_rule(b, win=100, win_id=0.85, min_den=50, large=50):
    """regsnp's 100-bp window rule recomputed on one (region-clipped) block: reference positions (chrom) of windows with
    identity < win_id over >= min_den counted columns. Context outside the clipped block is lost (approximation)."""
    import numpy as np
    L = b["re"] - b["rs"]
    eq = np.zeros(L, np.int64); den = np.zeros(L, np.int64); r = 0
    for n, op in b["ops"]:
        if op in "=M": eq[r:r + n] = 1; den[r:r + n] = 1; r += n
        elif op == "X": den[r:r + n] = 1; r += n
        elif op == "D":
            if n < large: den[r:r + n] = 1
            r += n
        elif op == "I" and n < large: den[max(r - 1, 0)] += n
    mk = np.zeros(L, bool)
    if L < win: return mk
    pe = np.concatenate([[0], np.cumsum(eq)]); pd = np.concatenate([[0], np.cumsum(den)])
    E = pe[win:] - pe[:-win]; D = pd[win:] - pd[:-win]
    bad = (D >= min_den) & (E < win_id * D)
    if bad.any():
        d = np.zeros(L + 1, np.int64); idx = np.nonzero(bad)[0]
        np.add.at(d, idx, 1); np.add.at(d, idx + win, -1)
        mk = np.cumsum(d)[:L] > 0
    return mk  # index = chrom position - b["rs"]
