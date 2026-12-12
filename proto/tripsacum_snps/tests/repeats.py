"""Simple-repeat tracts of a sequence, shared by the simulator (where slippage is planted) and the scoring of a caller's
output (where slippage is counted). Nothing here knows the truth.

A tract is a maximal run with period 1, 2 or 3: homopolymer >= 5 bp, di- or tri-nucleotide repeat >= 4 units (the
cut-offs of the README). Only isolated tracts are kept (no other tract within 3 bp), so an indel in a tract has one
left-aligned position: the base before the tract.
"""
import numpy as np

MIN_UNITS = {1: 5, 2: 4, 3: 4}
CLASS = {1: "mono", 2: "di", 3: "tri"}


def scan_tracts(seq, isolate=3):
    """[(start, end, period, unit, units)] of isolated maximal tracts, sorted; end includes a trailing partial unit."""
    a = np.frombuffer(seq.encode(), np.uint8); out = []
    for p in (1, 2, 3):
        eq = (a[p:] == a[:-p]) & (a[p:] != ord("N"))
        d = np.diff(np.concatenate(([0], eq.astype(np.int8), [0])))
        st = np.flatnonzero(d == 1); L = np.flatnonzero(d == -1) - st + p
        k = L >= p * MIN_UNITS[p]
        for s, l in zip(st[k].tolist(), L[k].tolist()):
            unit = seq[s:s + p]
            if p > 1 and len(set(unit)) == 1: continue
            out.append((s, s + l, p, unit, l // p))
    out.sort()
    keep = []; far = 0
    for i, t in enumerate(out):
        prev = far; far = max(far, t[1])
        if i and prev + isolate > t[0]: continue
        if i + 1 < len(out) and t[1] + isolate > out[i + 1][0]: continue
        if t[0] == 0: continue
        keep.append(t)
    return keep
