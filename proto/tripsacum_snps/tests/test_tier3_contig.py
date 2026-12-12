"""Tier 3: contiguity metrics (contig_scan.py + contig_metrics.py) on the simulated panel.

Gene x haplotype cells whose gene span does not touch a planted diverged block, the missing segment or the N gap of
that haplotype must be aligned end to end with the whole CDS aligned (>= 0.98, a first-choice tolerance); cells that
contain a planted diverged block of >= 300 bp must not be end to end (>= 0.9), so the metric does see breaks.
"""
import csv, os, subprocess, sys, unittest
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import toylib
from harness import Base

PY = os.path.dirname(HERE)


class Contiguity(Base):
    @classmethod
    def setUpClass(cls):
        S = toylib.sim(); d = S["dir"]; out = os.path.join(toylib.tmp_root(), "contig")
        os.makedirs(out, exist_ok=True)
        asm = toylib.read_assemblies(os.path.join(d, "assemblies.tsv")); env = dict(os.environ, REGSNP_REF=asm[0][0])
        bed = os.path.join(d, "regions.bed"); gff = os.path.join(d, "genes.gff"); prefix = S["ctx"].run.prefix
        units = os.path.join(out, "genes_units.bed")
        with open(units, "w") as o:
            for c, s, e, n in toylib.read_bed(bed): o.write(f"{c}\t{s}\t{e}\t{n}\t{n}\n")
        toylib.sh([sys.executable, os.path.join(PY, "c2pickle.py"), "--prefix", prefix, "--bed", bed, "--gff", gff, "--assemblies",
                   os.path.join(d, "assemblies.tsv"), "--fai-dir", os.path.join(d, "fai"), "--out", out], env=env)
        toylib.sh([sys.executable, os.path.join(PY, "contig_scan.py"), "--pkl-dir", os.path.join(out, "genes"), "--genes-bed", units, "--gff", gff,
                   "--assemblies", os.path.join(d, "assemblies.tsv"), "--fai-dir", os.path.join(d, "fai"), "--out-dir", out, "--workers", str(toylib.THREADS)], env=env)
        cls.metrics = toylib.sh([sys.executable, os.path.join(PY, "contig_metrics.py"), "--dir", out, "--exclude", ""], env=env).stdout
        cls.cells = list(csv.DictReader(open(os.path.join(out, "cells.tsv")), delimiter="\t"))
        span = {n: (c, s, e) for c, s, e, n in toylib.read_bed(bed)}
        planted = []                                         # (chrom, start, end, carriers, class, length)
        for r in csv.DictReader(open(os.path.join(d, "truth_events.tsv")), delimiter="\t"):
            if r["class"] in ("div_block", "missing_segment", "n_gap"):
                planted.append((r["chrom"], int(r["span_start"]), int(r["span_end"]), set(r["carriers"].split(",")), r["class"], int(r["length"] or 0)))
        cls.clean, cls.div = [], []
        for x in cls.cells:
            if int(x["aligned_bp"]) == 0: continue
            c, s, e = span[x["gene"]]
            hit = [p for p in planted if p[0] == c and p[1] < e and s < p[2] and x["hap"] in p[3]]
            if not hit: cls.clean.append(x)
            elif all(p[4] == "div_block" and p[2] - p[1] >= 300 for p in hit): cls.div.append(x)

    def test_contig_end_to_end_outside_planted_breaks(self):
        n = len(self.clean); k = sum(x["end_to_end"] == "1" for x in self.clean)
        self.ge(f"cells without a planted break end to end ({n} cells)", k / max(1, n), 0.98)

    def test_contig_cds_whole_outside_planted_breaks(self):
        n = len(self.clean); k = sum(x["cds_aligned_bp"] == x["cds_len"] for x in self.clean)
        self.ge(f"cells without a planted break with the whole CDS aligned ({n} cells)", k / max(1, n), 0.98)

    def test_contig_diverged_blocks_break_cells(self):
        n = len(self.div); k = sum(x["end_to_end"] != "1" for x in self.div)
        self.ge(f"cells holding a planted diverged block >= 300 bp not end to end ({n} cells)", k / max(1, n), 0.9)

    def test_contig_metrics_line(self):
        h, v = [l.split("\t") for l in self.metrics.strip().splitlines()[:2]]
        m = dict(zip(h, v))
        self.check("contig_metrics.py writes end_to_end, cds_whole, genes_whole_all_carriers, masked Mb by CDS/UTR/intron",
                   " ".join(f"{k}={m.get(k)}" for k in ("end_to_end", "cds_whole", "genes_whole_all_carriers", "masked_mb_cds")),
                   all(k in m for k in ("end_to_end", "cds_whole", "genes_whole_all_carriers", "masked_mb_cds", "masked_mb_utr", "masked_mb_intron")))


if __name__ == "__main__":
    unittest.main()
