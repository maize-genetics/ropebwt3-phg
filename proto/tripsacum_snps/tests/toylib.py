"""Shared helpers of the regsnp test suite: FASTA writing, panel building, running the caller, reading a run.

A "run" is a set of files with one prefix, in the format documented in ../README.md:
  PREFIX.sites.tsv     site chrom pos ref alt type length ins_hashes region n_alt n_ref n_missing n_other
  PREFIX.geno.npy      int8 rows x haplotypes: 0 ref, 1 alt, -1 missing, 2 other allele
  PREFIX.geno.names    haplotype names, one per line, in column order
  PREFIX.intervals.tsv region assembly chrom start end   (1-based closed aligned reference intervals)
  PREFIX.calls.tsv     region assembly chrom pos ref alt type length hash inserted   (per-haplotype calls)
  PREFIX.cells.tsv     optional (regsnp only): status, contig, window and alignment blocks per region x haplotype
Any caller that writes the first five files can be put through the suite (see README, section Tests).
"""
import collections, gzip, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BIN = os.environ.get("REGSNP_BIN", os.path.join(ROOT, "ropebwt3-dev"))
THREADS = int(os.environ.get("REGSNP_TEST_THREADS", "8"))
# the configuration of run_all.sh (round 7); -J joint table
BASE_OPTS = ["-X", "200000", "-p", "-K", "-R", "-Q", "-M", "-f", "-J"]
_comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_comp)[::-1]


def write_fasta(path, asm, contigs, width=60):
    """FASTA with headers ASM_CONTIG (the naming the lift and regsnp expect) and a .fai beside it."""
    fai = []; off = 0
    with open(path, "w") as f:
        for c, s in contigs.items():
            h = f">{asm}_{c}\n"; f.write(h); off += len(h)
            fai.append((f"{asm}_{c}", len(s), off, width, width + 1))
            for i in range(0, len(s), width): f.write(s[i:i + width]); f.write("\n")
            off += len(s) + (len(s) + width - 1) // width
    with open(path + ".fai", "w") as f:
        for x in fai: f.write("%s\t%d\t%d\t%d\t%d\n" % x)


def read_fasta(path):
    out = collections.OrderedDict(); name = None; buf = []
    for l in open(path):
        if l[0] == ">":
            if name is not None: out[name] = "".join(buf)
            name = l[1:].split()[0]; buf = []
        else: buf.append(l.strip())
    if name is not None: out[name] = "".join(buf)
    return out


def faidx(path, out):
    """Write a .fai for FASTA `path` to `out` (fixed line width assumed, as samtools faidx requires)."""
    rows = []; off = 0; name = None
    with open(path, "rb") as f:
        for l in f:
            if l[:1] == b">":
                if name is not None: rows.append((name, ln, so, lb, lw))
                name = l[1:].split()[0].decode(); ln = 0; so = off + len(l); lb = lw = 0
            else:
                b = len(l.rstrip(b"\r\n")); ln += b
                if lb == 0: lb, lw = b, len(l)
            off += len(l)
    if name is not None: rows.append((name, ln, so, lb, lw))
    with open(out, "w") as f:
        for x in rows: f.write("%s\t%d\t%d\t%d\t%d\n" % x)


def sh(cmd, log=None, **kw):
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, **kw)
    if log:
        with open(log, "w") as f: f.write(r.stdout); f.write(r.stderr)
    if r.returncode != 0:
        raise RuntimeError("command failed (%d): %s\n%s" % (r.returncode, " ".join(map(str, cmd)), r.stderr[-2000:]))
    return r


def build_panel(asm_tsv, out_dir, threads=None):
    """FM index + sampled suffix array + names + lift for the assemblies in asm_tsv (first line = reference)."""
    sh(["bash", os.path.join(HERE, "build_toy_panel.sh"), "-B", BIN, "-t", str(threads or THREADS), asm_tsv, out_dir],
       log=os.path.join(out_dir, "build_panel.log"))
    return os.path.join(out_dir, "panel.lift"), os.path.join(out_dir, "panel.len.txt")


def run_regsnp(d, prefix, extra=(), threads=None, bed="regions.bed", base=BASE_OPTS):
    """Run the caller on the panel in directory d; returns the output prefix (absolute)."""
    out = os.path.join(d, prefix)
    if os.environ.get("REGSNP_RUNNER"):      # another caller: RUNNER DIR PREFIX THREADS BED [extra options]; must write PREFIX.* (see the top of this file)
        sh([os.environ["REGSNP_RUNNER"], d, out, str(threads or THREADS), os.path.join(d, bed)] + list(extra), log=out + ".log")
        return out
    cmd = [BIN, "regsnp", "-t", str(threads or THREADS)] + list(base) + list(extra) + [
        "-a", os.path.join(d, "assemblies.tsv"), "-L", os.path.join(d, "panel.lift"), "-l", os.path.join(d, "panel.len.txt"),
        "-b", os.path.join(d, bed), "-F", os.path.join(d, "fai"), "-o", out]
    sh(cmd, log=out + ".log")
    return out


def read_assemblies(path):
    out = []; base = os.path.dirname(os.path.abspath(path))
    for l in open(path):
        if l.strip():
            n, f = l.rstrip("\n").split("\t")[:2]
            out.append((n, f if os.path.isabs(f) else os.path.join(base, f)))
    return out


def read_bed(path):
    """regions: list of (chrom, start0, end, name)."""
    out = []
    for l in open(path):
        if l.strip():
            c, s, e, n = l.rstrip("\n").split("\t")[:4]; out.append((c, int(s), int(e), n))
    return out


Site = collections.namedtuple("Site", "i chrom pos ref alt type length hashes region")
Call = collections.namedtuple("Call", "pos0 ref alt type length inserted")


class Run:
    """One run in the documented format. Coordinates are converted to 0-based (pos0 = VCF pos - 1; intervals half-open)."""

    def __init__(self, prefix, need_calls=True):
        self.prefix = prefix
        self.names = [l.strip() for l in open(prefix + ".geno.names") if l.strip()]
        self.hidx = {n: i for i, n in enumerate(self.names)}
        self.sites = []
        with open(prefix + ".sites.tsv") as f:
            h = f.readline().rstrip("\n").split("\t"); ix = {k: i for i, k in enumerate(h)}
            rc = ix.get("region", ix.get("gene"))
            for l in f:
                x = l.rstrip("\n").split("\t")
                self.sites.append(Site(len(self.sites), x[ix["chrom"]], int(x[ix["pos"]]) - 1, x[ix["ref"]], x[ix["alt"]], x[ix["type"]],
                                       int(x[ix["length"]]), x[ix["ins_hashes"]], x[rc]))
        g = np.load(prefix + ".geno.npy") if os.path.getsize(prefix + ".geno.npy") else np.zeros((0, len(self.names)), np.int8)
        self.geno = g.reshape(len(self.sites), len(self.names)) if g.size == 0 else g
        self.intervals = collections.defaultdict(list)       # (region, hap) -> [(s0, e)]
        with open(prefix + ".intervals.tsv") as f:
            f.readline()
            for l in f:
                x = l.rstrip("\n").split("\t")
                if len(x) >= 5 and x[3] != ".": self.intervals[(x[0], x[1])].append((int(x[3]) - 1, int(x[4])))
        for v in self.intervals.values(): v.sort()
        self.calls = collections.defaultdict(list)           # (region, hap) -> [Call]
        self.has_calls = os.path.exists(prefix + ".calls.tsv")
        if self.has_calls:
            with open(prefix + ".calls.tsv") as f:
                f.readline()
                for l in f:
                    x = l.rstrip("\n").split("\t")
                    self.calls[(x[0], x[1])].append(Call(int(x[3]) - 1, x[4], x[5], x[6], int(x[7]), x[9] if len(x) > 9 else ""))
        elif need_calls:
            raise IOError("no " + prefix + ".calls.tsv")
        self.cells = {}
        if os.path.exists(prefix + ".cells.tsv"):
            with open(prefix + ".cells.tsv") as f:
                h = f.readline().rstrip("\n").split("\t")
                for l in f:
                    x = l.rstrip("\n").split("\t"); self.cells[(x[0], x[1])] = dict(zip(h, x))
        self.by_region = collections.defaultdict(list)
        for s in self.sites: self.by_region[s.region].append(s)

    def rows(self, region, type_=None):
        return [s for s in self.by_region.get(region, []) if type_ is None or s.type == type_]

    def find(self, region, pos0, ref, alt):
        return [s for s in self.by_region.get(region, []) if s.pos == pos0 and s.ref == ref and s.alt == alt]

    def gt(self, site, hap):
        return int(self.geno[site.i, self.hidx[hap]])

    def gts(self, site):
        return [int(x) for x in self.geno[site.i]]

    def covered(self, region, hap, s0, e):
        """True when [s0, e) lies inside one aligned interval of the haplotype."""
        return any(a <= s0 and e <= b for a, b in self.intervals.get((region, hap), []))


def need(c):
    """Reference interval a call needs aligned (as merge.py / regsnp): SNP its base; deletion anchor + deleted bases;
    insertion the anchor and the next base."""
    if c.type == "SNP": return c.pos0, c.pos0 + 1
    if c.type in ("del", "DEL"): return c.pos0, c.pos0 + 1 + c.length
    return c.pos0, c.pos0 + 2


def left_norm(ref, p, dele, ins):
    """Left-normalise a pure indel against the reference alone. p = 0-based anchor (last base before the event),
    dele = number of deleted bases after the anchor, ins = inserted sequence after the anchor. Returns (anchor, ins)."""
    assert (dele > 0) != (len(ins) > 0)
    if dele:
        while p > 0 and ref[p] == ref[p + dele]: p -= 1
        return p, ""
    while p > 0 and ref[p] == ins[-1]: ins = ref[p] + ins[:-1]; p -= 1
    return p, ins


def vcf_row(ref, p, dele, ins, large=50):
    """(pos0, REF, ALT, type, length) of a left-normalised indel in the caller's documented representation."""
    if dele:
        return (p, ref[p], "<DEL>", "DEL", dele) if dele >= large else (p, ref[p:p + dele + 1], ref[p], "del", dele)
    return (p, ref[p], "<INS>", "INS", len(ins)) if len(ins) >= large else (p, ref[p], ref[p] + ins, "ins", len(ins))


def apply_edits(seq, edits):
    """edits: (start0, ref_len, alt_string) on seq, non-overlapping. Returns the edited sequence."""
    out = []; p = 0
    for s, l, a in sorted(edits):
        assert s >= p, "overlapping edits at %d" % s
        out.append(seq[p:s]); out.append(a); p = s + l
    out.append(seq[p:])
    return "".join(out)


# ---------------- temporary work area and cached builds (one per test process) ----------------
_TMP = None
_MEMO = {}


def tmp_root():
    """Work directory: $REGSNP_TEST_TMP when set (kept), else a temporary directory removed at exit."""
    global _TMP
    if _TMP is None:
        if os.environ.get("REGSNP_TEST_TMP"):
            _TMP = os.environ["REGSNP_TEST_TMP"]; os.makedirs(_TMP, exist_ok=True)
        else:
            import atexit, shutil, tempfile
            _TMP = tempfile.mkdtemp(prefix="regsnp_tests_"); atexit.register(shutil.rmtree, _TMP, True)
    return _TMP


def memo(key, fn):
    if key not in _MEMO: _MEMO[key] = fn()
    return _MEMO[key]


def tier1():
    """Fixtures + panel + the default run and the -D run. Returns dict(dir, cases, run, run_div, ref)."""
    def make():
        import json, make_fixtures
        d = os.path.join(tmp_root(), "tier1"); make_fixtures.build(d)
        build_panel(os.path.join(d, "assemblies.tsv"), d)
        exp = json.load(open(os.path.join(d, "expected.json")))
        r = Run(run_regsnp(d, "base")); rd = Run(run_regsnp(d, "div", extra=["-D"]))
        ref = {k.split("_", 1)[1]: v for k, v in read_fasta(os.path.join(d, exp["ref"] + ".fa")).items()}
        return dict(dir=d, cases={c["name"]: c for c in exp["cases"]}, run=r, run_div=rd, ref=ref, haps=exp["haps"], refname=exp["ref"])
    return memo("tier1", make)


def sim():
    """Simulated panel (simulate_panel.py) + lift + the default run and the -D run, scored contexts (score.Ctx)."""
    def make():
        import time, simulate_panel, score
        d = os.path.join(tmp_root(), "sim"); t = [time.time()]
        simulate_panel.simulate(d); t.append(time.time())
        build_panel(os.path.join(d, "assemblies.tsv"), d); t.append(time.time())
        base = run_regsnp(d, "base"); div = run_regsnp(d, "div", extra=["-D"]); t.append(time.time())
        S = score.SimData(d)
        return dict(dir=d, sim=S, ctx=score.Ctx(S, Run(base)), ctx_div=score.Ctx(S, Run(div)), regions=read_bed(os.path.join(d, "regions.bed")),
                    asm=read_assemblies(os.path.join(d, "assemblies.tsv")), seconds=dict(simulate=t[1] - t[0], panel=t[2] - t[1], caller=t[3] - t[2]))
    return memo("sim", make)
