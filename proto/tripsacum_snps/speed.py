#!/usr/bin/env python3
"""Speed table (metric f) from align_call.py timing files and a merge wall time; projection to a genome scale.

    speed.py --t1 pilot_t1/timing_align_call_t1.tsv --t16 pilot/timing_align_call_t16.tsv --merge-s 17.3 \
        --target-bp 150e6 --haps 26

Step times are summed process CPU-wall seconds per step (extract = FASTA fetch + orientation, align = anchors + WFA,
call = variant calling + normalisation); at 16 processes the per-step share of the wall time is taken from the sums.
Reference bases per second = pilot region bases (each aligned against all 27 haplotypes) / step seconds.
Projection scales linearly with reference bases (pilot regions are genes +/- 1 kb; intergenic sequence is more
repetitive and diverged, so this is optimistic) and with the number of haplotypes (pilot 27 incl. the self alignment).
"""
import argparse
ap = argparse.ArgumentParser()
ap.add_argument("--t1", required=True); ap.add_argument("--t16", required=True); ap.add_argument("--merge-s", type=float, required=True)
ap.add_argument("--target-bp", type=float, default=150e6); ap.add_argument("--haps", type=int, default=26)
a = ap.parse_args()
def rd(p):
    h, v = [l.rstrip("\n").split("\t") for l in open(p)][:2]; return {k: float(x) for k, x in zip(h, v)}
T1, T16 = rd(a.t1), rd(a.t16); B = T1["ref_bases"]
print("step\t1 thread s\t1 thread ref bp/s\t16 proc wall s (share of sums)\t16 proc ref bp/s")
s16 = T16["extract_cpu_s"] + T16["align_cpu_s"] + T16["call_cpu_s"]
for st in ("extract", "align", "call"):
    t1 = T1[st + "_cpu_s"]; w16 = T16["wall_s"] * T16[st + "_cpu_s"] / s16
    print(f"{st}\t{t1:.1f}\t{B / t1:,.0f}\t{w16:.1f}\t{B / w16:,.0f}")
print(f"merge (1 thread)\t{a.merge_s:.1f}\t{B / a.merge_s:,.0f}\t-\t-")
print(f"total extract+align+call wall: 1 thread {T1['wall_s']:.0f} s, 16 processes {T16['wall_s']:.0f} s (speed-up {T1['wall_s'] / T16['wall_s']:.1f})")
f = a.target_bp / B * a.haps / 27
print(f"projection to {a.target_bp / 1e6:.0f} Mbp x {a.haps} haplotypes (x{f:.1f} the pilot): 1 thread {T1['wall_s'] * f / 3600:.1f} h, "
      f"16 processes {T16['wall_s'] * f / 3600:.2f} h; merge (single thread as written) {a.merge_s * f / 60:.0f} min")
