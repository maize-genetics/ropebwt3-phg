"""Joint table (sites + genotype matrix) from per-haplotype calls and aligned intervals, by the documented rules.

Used (1) as an invariant: the caller's joint table must equal the table rebuilt from its own per-haplotype outputs;
(2) by the mutation tests, which damage the per-haplotype calls and need the matching joint table.

Rules (README "Outputs", merge.py): one row per distinct allele (position, type, REF, ALT; <DEL> by length); large
insertions at one position are one allele when their sorted lengths are within 10% of the previous one (the row length
is the upper median); genotype -1 when the interval the row needs is not inside one aligned interval of the
haplotype, 1 for carriers, 2 when another call of the haplotype overlaps the row, else 0. Rows sorted by position,
then type (DEL, INS, SNP, del, ins), then length or REF/ALT. <DIV> rows are not built here.
"""
import numpy as np
from toylib import need, Call

TYORD = {"DEL": 0, "INS": 1, "SNP": 2, "del": 3, "ins": 4}


def _span(c):
    if c.type == "SNP": return "S", c.pos0, c.pos0 + 1
    if c.type in ("del", "DEL"): return "D", c.pos0 + 1, c.pos0 + 1 + c.length
    return "I", c.pos0 + 1, c.pos0 + 1


def overlaps(x, v):
    kx, sx, ex = _span(x); kv, sv, ev = _span(v)
    if kx != "I":
        return (sv < ex and sx < ev) if kv != "I" else (sx < sv < ex)
    if kv == "I": return sv == sx
    if kv == "D": return sv <= sx - 1 and sx < ev
    return False


def _key(c):
    return (c.pos0, TYORD[c.type], c.length, "", "") if c.type in ("INS", "DEL") else (c.pos0, TYORD[c.type], 0, c.ref, c.alt)


def joint_region(names, calls, intervals, ins_tol=0.10):
    """calls: {hap: [Call]}, intervals: {hap: [(s0, e)]}. Returns (rows, G): rows = (pos0, ref, alt, type, length)."""
    a = sorted(((_key(c), h, c) for h in names for c in calls.get(h, []) if c.type in TYORD), key=lambda x: (x[0], names.index(x[1])))
    groups = []
    for i, (k, h, c) in enumerate(a):
        if i and c.type == "INS" and a[i - 1][2].type == "INS" and c.pos0 == a[i - 1][2].pos0: new = c.length > a[i - 1][2].length * (1 + ins_tol)
        else: new = i == 0 or k != a[i - 1][0]
        if new: groups.append([])
        groups[-1].append((h, c))
    G = np.zeros((len(groups), len(names)), np.int8); rows = []
    for gi, g in enumerate(groups):
        x = g[0][1]; ns, ne = need(x); car = {h for h, c in g}; member = {id(c) for h, c in g}
        for hi, h in enumerate(names):
            if not any(s <= ns and ne <= e for s, e in intervals.get(h, [])): G[gi, hi] = -1
            elif h in car: G[gi, hi] = 1
            elif any(id(v) not in member and overlaps(x, v) for v in calls.get(h, [])): G[gi, hi] = 2
        lens = sorted(c.length for h, c in g)
        rows.append((x.pos0, x.ref, "<INS>" if x.type == "INS" else x.alt, x.type, lens[len(lens) // 2] if x.type == "INS" else x.length))
    return rows, G


def joint_run(run, regions):
    """Joint table of a whole Run from its calls and intervals. regions: names in output order. Returns (rows, G) where
    rows = (region, pos0, ref, alt, type, length)."""
    rows = []; Gs = []
    for r in regions:
        rr, G = joint_region(run.names, {h: run.calls.get((r, h), []) for h in run.names}, {h: run.intervals.get((r, h), []) for h in run.names})
        rows += [(r,) + x for x in rr]; Gs.append(G)
    return rows, (np.concatenate(Gs) if Gs else np.zeros((0, len(run.names)), np.int8))


def write_run(prefix, names, regions_chrom, rows, G, calls, intervals):
    """Write a run in the documented format. rows = (region, pos0, ref, alt, type, length); calls / intervals keyed by
    (region, hap). regions_chrom: {region: chrom} in output order."""
    with open(prefix + ".geno.names", "w") as f: f.write("".join(n + "\n" for n in names))
    with open(prefix + ".sites.tsv", "w") as f:
        f.write("site\tchrom\tpos\tref\talt\ttype\tlength\tins_hashes\tregion\tn_alt\tn_ref\tn_missing\tn_other\n")
        for i, (r, p, ref, alt, t, L) in enumerate(rows):
            g = G[i]
            f.write(f"{i}\t{regions_chrom[r]}\t{p + 1}\t{ref}\t{alt}\t{t}\t{L}\t\t{r}\t{(g == 1).sum()}\t{(g == 0).sum()}\t{(g == -1).sum()}\t{(g == 2).sum()}\n")
    np.save(prefix + ".geno.npy", G.astype(np.int8))
    with open(prefix + ".calls.tsv", "w") as f:
        f.write("region\tassembly\tchrom\tpos\tref\talt\ttype\tlength\thash\tinserted\n")
        for r in regions_chrom:
            for h in names:
                for c in calls.get((r, h), []): f.write(f"{r}\t{h}\t{regions_chrom[r]}\t{c.pos0 + 1}\t{c.ref}\t{c.alt}\t{c.type}\t{c.length}\t\t{c.inserted}\n")
    with open(prefix + ".intervals.tsv", "w") as f:
        f.write("region\tassembly\tchrom\tstart\tend\n")
        for r in regions_chrom:
            for h in names:
                for s, e in intervals.get((r, h), []): f.write(f"{r}\t{h}\t{regions_chrom[r]}\t{s + 1}\t{e}\n")
