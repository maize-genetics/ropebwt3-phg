"""Tier 3b: deliberate damage to a run or to the gene models, to prove that the suite can fail.

Each function writes a damaged copy (never touches the original) and returns its prefix / path.
"""
import bisect, os, shutil
from toylib import Call
from repeats import scan_tracts
import joint


def _write(run, prefix, regions, calls):
    names = [r[3] for r in regions]; chrom = {r[3]: r[0] for r in regions}
    run2 = type("R", (), dict(names=run.names, calls=calls, intervals=run.intervals))()
    rows, G = joint.joint_run(run2, names)
    joint.write_run(prefix, run.names, chrom, rows, G, calls, run.intervals)
    if os.path.exists(run.prefix + ".cells.tsv"): shutil.copy(run.prefix + ".cells.tsv", prefix + ".cells.tsv")
    return prefix


def shift_large_events(run, ref, regions, prefix, by=3):
    """Move the breakpoint of every <INS>/<DEL> call `by` bp to the right (same length, same inserted sequence)."""
    chrom = {r[3]: r[0] for r in regions}; calls = {}
    for (reg, h), v in run.calls.items():
        calls[(reg, h)] = [Call(c.pos0 + by, ref[chrom[reg]][c.pos0 + by], c.alt, c.type, c.length, c.inserted) if c.type in ("INS", "DEL") else c for c in v]
    return _write(run, prefix, regions, calls)


def right_shift_repeat_indels(run, ref, regions, prefix):
    """In every second haplotype, write whole-unit indels of a repeat tract at the right end of the tract instead of
    the left (the same haplotype sequence, another representation)."""
    chrom = {r[3]: r[0] for r in regions}; tr = {c: scan_tracts(s) for c, s in ref.items()}; start = {c: [t[0] for t in v] for c, v in tr.items()}
    odd = {h for i, h in enumerate(run.names) if i % 2 == 1}; calls = {}; n = 0
    for (reg, h), v in run.calls.items():
        out = []
        for c in v:
            if h in odd and c.type in ("ins", "del"):
                ch = chrom[reg]; R = ref[ch]; i = bisect.bisect_left(start[ch], c.pos0 + 1)
                if i < len(start[ch]) and start[ch][i] == c.pos0 + 1 and c.length % tr[ch][i][2] == 0:
                    s, e, p, unit, units = tr[ch][i]; L = c.length; n += 1
                    if c.type == "del" and L < e - s: c = Call(e - L - 1, R[e - L - 1:e], R[e - L - 1], "del", L, "")
                    elif c.type == "ins": c = Call(e - 1, R[e - 1], R[e - 1] + R[e - L:e] if L <= e - s else R[e - 1] + c.alt[1:], "ins", L, "")
            out.append(c)
        calls[(reg, h)] = sorted(out, key=lambda c: c.pos0)
    return _write(run, prefix, regions, calls), n


def frame_shuffled_gff(gff, out, by=1):
    """Gene models with every CDS segment moved `by` bp (reading frame off by one; exons, genes, UTRs unchanged)."""
    with open(out, "w") as f:
        for l in open(gff):
            x = l.rstrip("\n").split("\t")
            if len(x) > 8 and x[2] == "CDS": x[3] = str(int(x[3]) + by); x[4] = str(int(x[4]) + by)
            f.write("\t".join(x) + "\n")
    return out
