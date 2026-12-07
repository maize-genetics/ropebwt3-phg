#!/usr/bin/env python3
"""Recurrence of flagged intervals across lines: many <line>.flagged.bed (genic_prescreen.py --bed), ONE reference.

Writes
  OUT.bed           the reference cut into segments of constant coverage (only segments flagged in >= 1 line):
                    chrom, start, end, n_lines, frac_lines, n_snp_cluster, n_deletion, n_replacement
                    (each line counted once per segment, also when its own intervals overlap)
  OUT.min<N>.bed    (with --min-lines / --min-frac) merged regions flagged in at least that many lines:
                    chrom, start, end, max_n_lines
Every input must carry the same '# reference' header line; files for different references are refused.
Pure python, no dependencies (sweep line over sorted interval ends).

usage: recurrence_bed.py -o recurrence.vs-REF.bed [--min-lines N | --min-frac F] A.flagged.bed B.flagged.bed ...
       (or --list FILE with one BED path per line)
"""
import argparse, os, sys, time

CLASSES = ["snp_cluster", "deletion", "replacement"]


def read_bed(path):
    hdr, ivs = {}, []
    with open(path) as fh:
        for l in fh:
            if l.startswith("#"):
                f = l.lstrip("#").strip(" ").rstrip("\n").split("\t", 1)
                if len(f) == 2 and f[0] in ("line", "reference"):
                    hdr[f[0]] = f[1]
                continue
            f = l.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            cls = f[3] if f[3] in CLASSES else ("replacement" if f[3].startswith("replacement") else f[3])
            if cls not in CLASSES:
                sys.exit(f"{path}: unknown class '{f[3]}'")
            ivs.append((f[0], int(f[1]), int(f[2]), cls))
    return hdr, ivs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("beds", nargs="*")
    ap.add_argument("--list", help="file with one .flagged.bed path per line")
    ap.add_argument("-o", "--out", required=True, help="output BED (e.g. recurrence.vs-REF.bed)")
    ap.add_argument("--min-lines", type=int, help="also write merged regions flagged in >= this many lines")
    ap.add_argument("--min-frac", type=float, help="same as --min-lines, as a fraction of the lines (ceil)")
    a = ap.parse_args()
    paths = list(a.beds) + ([l.strip() for l in open(a.list) if l.strip()] if a.list else [])
    if not paths:
        sys.exit("no input BEDs")
    ref, names, events = None, [], {}   # events[chrom] = list of (pos, delta, line_idx, class_idx)
    for li, p in enumerate(paths):
        hdr, ivs = read_bed(p)
        r = hdr.get("reference")
        if r is None:
            sys.exit(f"{p}: no '# reference' header line")
        if ref is None:
            ref = r
        elif r != ref:
            sys.exit(f"{p}: reference '{r}' differs from '{ref}' (first file {paths[0]}); refusing to mix references")
        ln = hdr.get("line") or os.path.basename(p).split(".")[0]
        if ln in names:
            sys.exit(f"{p}: line '{ln}' given twice")
        names.append(ln)
        for c, s, e, cls in ivs:
            if e > s:
                ev = events.setdefault(c, [])
                ev.append((s, 1, li, CLASSES.index(cls))); ev.append((e, -1, li, CLASSES.index(cls)))
    nl = len(names)
    thr = a.min_lines
    if a.min_frac is not None:
        import math
        t2 = max(1, math.ceil(a.min_frac * nl - 1e-9))
        thr = t2 if thr is None else max(thr, t2)
    hdr_lines = [f"# reference\t{ref}", f"# n_lines\t{nl}", f"# lines\t{','.join(names)}",
                 f"# script\t{os.path.abspath(__file__)} {time.strftime('%Y-%m-%d %H:%M:%S')}"]
    fo = open(a.out, "w")
    fo.write("\n".join(hdr_lines) + "\n#chrom\tstart\tend\tn_lines\tfrac_lines\t" + "\t".join("n_" + c for c in CLASSES) + "\n")
    fm = None
    if thr is not None:
        mp = a.out[:-4] if a.out.endswith(".bed") else a.out
        mpath = f"{mp}.min{thr}.bed"
        fm = open(mpath, "w")
        fm.write("\n".join(hdr_lines) + f"\n# min_lines\t{thr}\n#chrom\tstart\tend\tmax_n_lines\n")
    nseg = nbp = 0
    for chrom in sorted(events):
        ev = sorted(events[chrom], key=lambda x: (x[0], x[1]))
        depth = [0] * nl                         # open intervals per line (any class)
        cdepth = [[0] * len(CLASSES) for _ in range(nl)]
        n_on = 0; ncls = [0] * len(CLASSES)      # lines with >=1 open interval (overall / per class)
        i, prev = 0, None
        mst = men = None; mmax = 0
        while i < len(ev):
            pos = ev[i][0]
            if prev is not None and pos > prev and n_on > 0:
                fo.write(f"{chrom}\t{prev}\t{pos}\t{n_on}\t{n_on / nl:.4f}\t" + "\t".join(map(str, ncls)) + "\n")
                nseg += 1; nbp += pos - prev
                if fm is not None and n_on >= thr:
                    if men == prev:
                        men = pos; mmax = max(mmax, n_on)
                    else:
                        if mst is not None:
                            fm.write(f"{chrom}\t{mst}\t{men}\t{mmax}\n")
                        mst, men, mmax = prev, pos, n_on
            while i < len(ev) and ev[i][0] == pos:
                _, d, li, ci = ev[i]
                if depth[li] == 0 and d > 0: n_on += 1
                depth[li] += d
                if depth[li] == 0 and d < 0: n_on -= 1
                if cdepth[li][ci] == 0 and d > 0: ncls[ci] += 1
                cdepth[li][ci] += d
                if cdepth[li][ci] == 0 and d < 0: ncls[ci] -= 1
                i += 1
            prev = pos
        if fm is not None and mst is not None:
            fm.write(f"{chrom}\t{mst}\t{men}\t{mmax}\n")
    fo.close()
    if fm is not None:
        fm.close()
        print(f"merged regions in >= {thr} lines: {mpath}", file=sys.stderr)
    print(f"{nl} lines, reference {ref}: {nseg} segments, {nbp} bp flagged in >= 1 line -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
