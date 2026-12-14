#!/usr/bin/env python
"""Aggregate genic_prescreen.py + eval_aw.py outputs over many lines into report tables.

usage: summarize.py --run-dir DIR --lines LINES.txt --gff GFF --out-dir REPORT [--pairs A:B,C:D] [--truth d5in10]
Writes TSV + Markdown tables in REPORT (see README.md, "Validation")."""
import argparse, json, os, re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DEFS = ["d10in100", "d5in10", "d8in20", "consec"]
DEF_NAME = {"d10in100": ">=10 SNPs in 100 bp", "d5in10": ">=5 SNPs in 10 bp", "d8in20": ">=8 SNPs in 20 bp",
            "consec": "run of >=5 SNPs, gaps <=2 bp"}


def settings():
    """name -> filter on the merged interval table (prescreen columns + AnchorWave columns)."""
    num = lambda d, c: pd.to_numeric(d[c], errors="coerce")
    rep = lambda d: d["class"].str.startswith("replacement")
    S = {
        "replacement, similar length (ratio 0.5-2)": lambda d: d["class"] == "replacement_similar_length",
        "replacement, similar length (ratio 0.8-1.25)": lambda d: rep(d) & (num(d, "length_ratio") >= 0.8),
        "replacement, other lengths": lambda d: d["class"] == "replacement_other",
        "replacement, any, >= 10 bp deleted": lambda d: rep(d) & (num(d, "deleted_bp") >= 10),
        "replacement, ratio 0.5-2, >= 10 bp": lambda d: (d["class"] == "replacement_similar_length") & (num(d, "deleted_bp") >= 10),
        "replacement, estimate >= 5 SNPs in 10 bp": lambda d: rep(d) & (num(d, "est_max_in_10bp") >= 5),
        "replacement, estimate >= 10 SNPs in 100 bp": lambda d: rep(d) & (num(d, "est_max_in_100bp") >= 10),
        "deletion, any": lambda d: d["class"] == "deletion",
        "deletion, >= 10 bp": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 10),
        "deletion, >= 50 bp": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 50),
        "deletion, >= 300 bp": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 300),
        "deletion, >= 10 bp with inserted bp nearby (>= half)": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 10)
            & (num(d, "near_inserted_bp_200") >= 0.5 * num(d, "deleted_bp")),
        "deletion, >= 10 bp with inserted bp within 2 kb (>= half)": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 10)
            & (num(d, "near_inserted_bp_2000") >= 0.5 * num(d, "deleted_bp")),
        "deletion, >= 10 bp with inserted bp within 20 kb (>= half)": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 10)
            & (num(d, "near_inserted_bp_20000") >= 0.5 * num(d, "deleted_bp")),
        "deletion, >= 30 kb": lambda d: (d["class"] == "deletion") & (num(d, "deleted_bp") >= 30000),
        "replacement, >= 10 bp, inserted bp within 20 kb (>= half)": lambda d: rep(d) & (num(d, "deleted_bp") >= 10)
            & (num(d, "near_inserted_bp_20000") + num(d, "inserted_bp") >= 0.5 * num(d, "deleted_bp")),
        "unaligned": lambda d: d["class"] == "unaligned",
        "inverted, aligned": lambda d: d["class"] == "inverted_aligned",
        "SNP cluster, >=10 in 100 bp": lambda d: (d["class"] == "snp_cluster") & d["settings_met"].str.contains("10in100"),
        "SNP cluster, >=5 in 10 bp": lambda d: (d["class"] == "snp_cluster") & d["settings_met"].str.contains("5in10"),
        "SNP cluster, >=8 in 20 bp": lambda d: (d["class"] == "snp_cluster") & d["settings_met"].str.contains("8in20"),
        "SNP cluster, any setting": lambda d: d["class"] == "snp_cluster",
    }
    S["UNION: all classes"] = lambda d: pd.Series(True, index=d.index)
    S["UNION: replacement >= 10 bp + deletion >= 10 bp + SNP cluster (any) + unaligned"] = lambda d: (
        (rep(d) & (num(d, "deleted_bp") >= 10)) | ((d["class"] == "deletion") & (num(d, "deleted_bp") >= 10))
        | (d["class"] == "snp_cluster") | (d["class"] == "unaligned"))
    S["UNION: replacement >= 10 bp + deletion >= 50 bp + SNP cluster (any)"] = lambda d: (
        (rep(d) & (num(d, "deleted_bp") >= 10)) | ((d["class"] == "deletion") & (num(d, "deleted_bp") >= 50))
        | (d["class"] == "snp_cluster"))
    S["UNION: replacement ratio 0.5-2 >= 10 bp + SNP cluster (any)"] = lambda d: (
        ((d["class"] == "replacement_similar_length") & (num(d, "deleted_bp") >= 10)) | (d["class"] == "snp_cluster"))
    S["UNION: SNP cluster >=5 in 10 bp + replacement >= 10 bp + deletion >= 10 bp"] = lambda d: (
        ((d["class"] == "snp_cluster") & d["settings_met"].str.contains("5in10"))
        | ((rep(d) | (d["class"] == "deletion")) & (num(d, "deleted_bp") >= 10)))
    S["UNION: SNP cluster >=5 in 10 bp + replacement >= 10 bp"] = lambda d: (
        ((d["class"] == "snp_cluster") & d["settings_met"].str.contains("5in10")) | (rep(d) & (num(d, "deleted_bp") >= 10)))
    S["UNION: SNP cluster (any) + replacement/deletion >= 10 bp with inserted bp nearby"] = lambda d: (
        (d["class"] == "snp_cluster") | ((rep(d) | (d["class"] == "deletion")) & (num(d, "deleted_bp") >= 10)
                                        & (num(d, "near_inserted_bp_200") >= 0.5 * num(d, "deleted_bp"))))
    return S


def load_line(rd, L):
    iv = pd.read_csv(f"{rd}/{L}.intervals.tsv", sep="\t", dtype=str, na_values=["."], keep_default_na=False)
    aw = pd.read_csv(f"{rd}/{L}.intervals_aw.tsv", sep="\t")
    iv = iv.merge(aw.drop(columns=["class"]), on="interval_id", how="left")
    for c in ["start", "end", "genic_bp", "cds_bp", "utr_bp", "intron_bp", "flank_bp"]:
        iv[c] = pd.to_numeric(iv[c])
    iv["settings_met"] = iv["settings_met"].fillna("")
    iv["genes"] = iv["genes"].fillna("")
    runs = pd.read_csv(f"{rd}/{L}.runs.tsv", sep="\t", keep_default_na=False)
    ga = pd.read_csv(f"{rd}/{L}.genes_aw.tsv", sep="\t")
    return iv, runs, ga


def metrics(iv, runs, ga, flt, truth, aw_total):
    sel = flt(iv).fillna(False).astype(bool)
    f = iv[sel & (iv["genic_bp"] > 0)]
    hit = f[f"aw_{truth}_snps"] > 0
    r = runs[runs["definition"] == truth]
    ok_ids = set(f["interval_id"])
    rec = r["primary_interval"].isin(ok_ids) & (r["frac_snps_in_primary"] >= 0.5)
    snp_rec = (r["n_genic_snps"] * r["frac_snps_in_primary"] * r["primary_interval"].isin(ok_ids)).sum()
    aff = set(ga.loc[ga[f"runs_{truth}"] > 0, "gene_id"])
    flg = set(g for s in f["genes"] for g in s.split(",") if g)
    # genes whose runs are recalled
    rec_genes = set(g for s in r.loc[rec, "genes"] for g in s.split(",") if g)
    return dict(
        n_intervals=len(f), flagged_genic_bp=int(f["genic_bp"].sum()),
        run_recall=rec.mean() if len(r) else np.nan, snp_recall=snp_rec / max(1, r["n_genic_snps"].sum()),
        interval_precision=hit.mean() if len(f) else np.nan,
        bp_precision=f.loc[hit, "genic_bp"].sum() / max(1, f["genic_bp"].sum()),
        gene_recall=len(aff & flg) / max(1, len(aff)), gene_recall_run_covered=len(aff & rec_genes) / max(1, len(aff)),
        gene_precision=len(aff & flg) / max(1, len(flg)), n_genes_flagged=len(flg), n_genes_affected=len(aff),
        n_runs=len(r),
        aw_snps_masked_share=f["aw_genic_snps"].sum() / max(1, aw_total),
        masked_snps_in_runs_share=f[f"aw_{truth}_snps"].sum() / max(1, f["aw_genic_snps"].sum()))


def md(df, path, floatfmt=3):
    with open(path, "w") as fo:
        cols = list(df.columns)
        fo.write("| " + " | ".join(map(str, cols)) + " |\n|" + "---|" * len(cols) + "\n")
        for _, row in df.iterrows():
            out = []
            for c in cols:
                v = row[c]
                if isinstance(v, float):
                    out.append("" if np.isnan(v) else (f"{v:.{floatfmt}f}" if abs(v) < 1000 else f"{v:,.0f}"))
                elif isinstance(v, (int, np.integer)):
                    out.append(f"{v:,}")
                else:
                    out.append(str(v))
            fo.write("| " + " | ".join(out) + " |\n")


def short(L):
    return re.sub(r"^Zm-|-REFERENCE|-1-0$", "", L)


def elapsed(log):
    t = m = np.nan
    if os.path.exists(log):
        for l in open(log):
            if "Elapsed" in l:
                x = l.split()[-1].split(":"); t = sum(float(v) * 60 ** i for i, v in enumerate(reversed(x)))
            if "Maximum resident" in l:
                m = int(l.split()[-1]) / 1e6
    return t, m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True); ap.add_argument("--lines", required=True)
    ap.add_argument("--out-dir", required=True); ap.add_argument("--truth", default="d5in10")
    ap.add_argument("--pairs", default="Zm-Oh43-REFERENCE-NAM-1-0:Zm-Oh43-REFERENCE-CAAS-FIL-1-0,"
                    "Zm-LH244-REFERENCE-BAYER-1-0:Zm-LH244-REFERENCE-CAU-1-0")
    ap.add_argument("--recommended", default="UNION: SNP cluster >=5 in 10 bp + replacement >= 10 bp + deletion >= 10 bp")
    ap.add_argument("--focus", default="Zm-Oh43-REFERENCE-NAM-1-0,Zm-Oh43-REFERENCE-CAAS-FIL-1-0,Zm-CML103-REFERENCE-NAM-1-0,"
                    "Zm-CML228-REFERENCE-NAM-1-0,Zm-A188-REFERENCE-KSU-1-0,Zm-Mo17-REFERENCE-CAU-2-0,Zm-Ia453-REFERENCE-FL-1-0,"
                    "Zm-BS16-REFERENCE-QIN-1-0,Zm-LH244-REFERENCE-BAYER-1-0,Zm-LH244-REFERENCE-CAU-1-0,Zm-B73-AB10-REFERENCE-NAM-1-0")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    lines = [l.strip() for l in open(a.lines) if l.strip() and os.path.exists(f"{a.run_dir}/{l.strip()}.done")]
    S = settings()
    per_line, line_tab, est_rows, run_all, gene_flag, cost = [], [], [], [], [], []
    for L in lines:
        iv, runs, ga = load_line(a.run_dir, L)
        bgj = json.load(open(f"{a.run_dir}/{L}.snps_bg.json"))
        for truth in DEFS:
            for name, flt in S.items():
                m = metrics(iv, runs, ga, flt, truth, bgj["aw_genic_snps"]); m.update(line=L, truth=truth, setting=name)
                per_line.append(m)
        row = dict(line=short(L), genes=len(ga), aw_genic_snps=bgj["aw_genic_snps"])
        for d in DEFS:
            r = runs[runs["definition"] == d]
            row[f"runs {d}"] = len(r)
            row[f"genes with run {d}"] = int((ga[f"runs_{d}"] > 0).sum())
            row[f"share genes {d}"] = (ga[f"runs_{d}"] > 0).mean()
            row[f"share AW SNPs in runs {d}"] = r["n_genic_snps"].sum() / max(1, bgj["aw_genic_snps"])
        line_tab.append(row)
        r = runs.copy(); r["line"] = L; run_all.append(r)
        e = iv[iv["class"].str.startswith("replacement") & iv["est_snps"].notna()].copy(); e["line"] = L
        est_rows.append(e)
        flt = S[a.recommended](iv).fillna(False).astype(bool)
        f = iv[flt & (iv["genic_bp"] > 0)]
        gf = pd.DataFrame({"gene_id": [g for s in f["genes"] for g in s.split(",") if g]}).drop_duplicates()
        gf["line"] = L; gene_flag.append(gf)
        t1, m1 = elapsed(f"{a.run_dir}/logs/{L}.prescreen.log"); t2, m2 = elapsed(f"{a.run_dir}/logs/{L}.eval.log")
        cost.append(dict(line=short(L), prescreen_s=t1, prescreen_gb=m1, eval_s=t2, eval_gb=m2))
    PL = pd.DataFrame(per_line)
    PL.to_csv(f"{a.out_dir}/metrics_per_line.tsv", sep="\t", index=False)
    LT = pd.DataFrame(line_tab); LT.to_csv(f"{a.out_dir}/runs_per_line.tsv", sep="\t", index=False)
    C = pd.DataFrame(cost); C.to_csv(f"{a.out_dir}/cost_per_line.tsv", sep="\t", index=False)
    # ---- headline metric tables: mean over lines (and pooled counts)
    for truth in DEFS:
        sub = PL[PL["truth"] == truth]
        g = sub.groupby("setting", sort=False).agg(
            lines=("line", "nunique"), run_recall=("run_recall", "mean"), snp_recall=("snp_recall", "mean"),
            interval_precision=("interval_precision", "mean"), bp_precision=("bp_precision", "mean"),
            gene_recall=("gene_recall", "mean"), gene_recall_run_covered=("gene_recall_run_covered", "mean"),
            gene_precision=("gene_precision", "mean"),
            aw_snps_masked_share=("aw_snps_masked_share", "mean"), masked_snps_in_runs_share=("masked_snps_in_runs_share", "mean"),
            intervals_per_line=("n_intervals", "mean"), flagged_genic_kb_per_line=("flagged_genic_bp", lambda x: x.mean() / 1e3),
            genes_flagged_per_line=("n_genes_flagged", "mean"), genes_with_run_per_line=("n_genes_affected", "mean")).reset_index()
        g.to_csv(f"{a.out_dir}/metrics_{truth}.tsv", sep="\t", index=False)
        md(g, f"{a.out_dir}/metrics_{truth}.md")
    # focus lines, truth + recommended
    foc = [x for x in a.focus.split(",") if x in lines]
    fsub = PL[(PL["line"].isin(foc)) & (PL["setting"] == a.recommended)].copy()
    fsub["line"] = fsub["line"].map(short)
    fp = fsub.pivot_table(index="line", columns="truth", values=["run_recall", "interval_precision", "gene_recall", "gene_precision"])
    fp.columns = [f"{x} {y}" for x, y in fp.columns]; fp = fp.reset_index()
    md(fp, f"{a.out_dir}/focus_lines_recommended.md")
    md(LT[LT["line"].isin([short(x) for x in foc])], f"{a.out_dir}/runs_focus_lines.md")
    lt_sum = LT.drop(columns=["line"]).agg(["mean", "min", "max"]).T.reset_index().rename(columns={"index": "quantity"})
    md(lt_sum, f"{a.out_dir}/runs_per_line_summary.md")
    md(C.describe().T.reset_index(), f"{a.out_dir}/cost_summary.md")
    # ---- runs: characterisation (all lines pooled)
    R = pd.concat(run_all)
    R["group"] = np.select([R["block_bp"] < 300, R["block_identity"] >= 0.85], ["noise-like (AW block < 300 bp)",
                           "real-like (AW block >= 300 bp, identity >= 0.85)"], "undecided (AW block >= 300 bp, identity < 0.85)")
    R["asmqc"] = R["primary_class"].replace(".", "aligned, not flagged")
    R.loc[R["frac_snps_flagged"] < 0.5, "asmqc"] = "aligned, not flagged"
    ch = []
    for d in DEFS:
        r = R[R["definition"] == d]
        for key, grp in [("all runs", r)] + [(g, x) for g, x in r.groupby("group")] + [(f"asmqc: {g}", x) for g, x in r.groupby("asmqc")]:
            n = grp["n_genic_snps"].sum()
            ch.append(dict(definition=d, subset=key, runs=len(grp), share_of_runs=len(grp) / max(1, len(r)),
                           ts_tv=grp["ts"].sum() / max(1, grp["tv"].sum()), cds_share=grp["cds_snps"].sum() / max(1, n),
                           utr_share=grp["utr_snps"].sum() / max(1, n), intron_share=grp["intron_snps"].sum() / max(1, n),
                           median_block_bp=grp["block_bp"].median(), median_block_identity=grp["block_identity"].median(),
                           median_snps=grp["n_genic_snps"].median()))
    CH = pd.DataFrame(ch); CH.to_csv(f"{a.out_dir}/run_character.tsv", sep="\t", index=False); md(CH, f"{a.out_dir}/run_character.md")
    # cross-tab group x asmqc class
    ct = pd.crosstab([R["definition"], R["asmqc"]], R["group"], normalize="index").reset_index()
    md(ct, f"{a.out_dir}/run_group_by_asmqc_class.md")
    # background Ts/Tv
    bgr = []
    for L in lines:
        bgj = json.load(open(f"{a.run_dir}/{L}.snps_bg.json"))
        for d, v in bgj["background"].items():
            bgr.append(dict(line=L, definition=d, ts=v["ts"], tv=v["tv"], blk_lt300=v.get("frac_in_blocks_lt300", np.nan),
                            med_id=v.get("median_block_identity", np.nan)))
    BG = pd.DataFrame(bgr).groupby("definition").agg(ts=("ts", "sum"), tv=("tv", "sum"), frac_snps_in_blocks_lt300=("blk_lt300", "mean"),
                                                      median_block_identity=("med_id", "mean")).reset_index()
    BG["ts_tv"] = BG["ts"] / BG["tv"]
    md(BG.rename(columns={"definition": "genic AW SNPs outside runs of definition (all = every genic AW SNP)"}), f"{a.out_dir}/background_snps.md")
    # ---- duplicated-genotype pairs
    dup = []
    for pr in a.pairs.split(","):
        A, B = pr.split(":")
        if A not in lines or B not in lines:
            continue
        for X, Y in ((A, B), (B, A)):
            for d in DEFS:
                rx = R[(R["line"] == X) & (R["definition"] == d)]; ry = R[(R["line"] == Y) & (R["definition"] == d)]
                rep_ = np.zeros(len(rx), bool)
                for c in rx["chrom"].unique():
                    mx = (rx["chrom"] == c).values; y = ry[ry["chrom"] == c].sort_values("start")
                    ys, ye = y["start"].values, np.maximum.accumulate(y["end"].values) if len(y) else y["end"].values
                    xs, xe = rx.loc[mx, "start"].values, rx.loc[mx, "end"].values
                    j = np.searchsorted(ys, xe, "left")
                    k = np.searchsorted(ye, xs, "right")
                    rep_[mx] = j > k
                rx = rx.assign(rep=rep_)
                for key, grp in [("all runs", rx)] + [(g, x) for g, x in rx.groupby("group")] + [(f"asmqc: {g}", x) for g, x in rx.groupby("asmqc")]:
                    dup.append(dict(line=short(X), other=short(Y), definition=d, subset=key, runs=len(grp),
                                    share_also_in_other=grp["rep"].mean() if len(grp) else np.nan))
    DU = pd.DataFrame(dup); DU.to_csv(f"{a.out_dir}/duplicate_pairs.tsv", sep="\t", index=False); md(DU, f"{a.out_dir}/duplicate_pairs.md")
    # ---- estimate reliability (replacements with a quick alignment)
    E = pd.concat(est_rows)
    for c in ["est_snps", "aw_event_snps", "est_longest_run", "aw_event_longest_run", "est_max_in_10bp", "aw_event_max_in_10bp",
              "est_max_in_100bp", "aw_event_max_in_100bp", "deleted_bp", "inserted_bp", "pred_snps_same_pos", "aw_event_covered_bp", "est_identity"]:
        E[c] = pd.to_numeric(E[c], errors="coerce")
    E = E[E["aw_event_covered_bp"] == E["end"] - E["start"]]
    er = []
    for key, grp in [("all estimated", E), (">= 10 bp deleted", E[E["deleted_bp"] >= 10]), (">= 100 bp deleted", E[E["deleted_bp"] >= 100]),
                     ("ratio 0.5-2, >= 10 bp", E[(E["class"] == "replacement_similar_length") & (E["deleted_bp"] >= 10)])]:
        if len(grp) < 5:
            continue
        est_run = grp["est_max_in_10bp"] >= 5; aw_run = grp["aw_event_max_in_10bp"] >= 5
        est_r1 = grp["est_max_in_100bp"] >= 10; aw_r1 = grp["aw_event_max_in_100bp"] >= 10
        er.append(dict(subset=key, events=len(grp), spearman_snps=spearmanr(grp["est_snps"], grp["aw_event_snps"]).statistic,
                       median_est_snps=grp["est_snps"].median(), median_aw_snps=grp["aw_event_snps"].median(),
                       median_abs_diff_snps=(grp["est_snps"] - grp["aw_event_snps"]).abs().median(),
                       sum_est_over_sum_aw=grp["est_snps"].sum() / max(1, grp["aw_event_snps"].sum()),
                       spearman_longest_run=spearmanr(grp["est_longest_run"], grp["aw_event_longest_run"]).statistic,
                       same_position_share_of_est=grp["pred_snps_same_pos"].sum() / max(1, grp["est_snps"].sum()),
                       same_position_share_of_aw=grp["pred_snps_same_pos"].sum() / max(1, grp["aw_event_snps"].sum()),
                       run5in10_est_precision=(est_run & aw_run).sum() / max(1, est_run.sum()),
                       run5in10_est_recall=(est_run & aw_run).sum() / max(1, aw_run.sum()),
                       run10in100_est_precision=(est_r1 & aw_r1).sum() / max(1, est_r1.sum()),
                       run10in100_est_recall=(est_r1 & aw_r1).sum() / max(1, aw_r1.sum()),
                       aw_has_no_snps_share=(grp["aw_event_snps"] == 0).mean()))
    ER = pd.DataFrame(er); ER.to_csv(f"{a.out_dir}/estimate_reliability.tsv", sep="\t", index=False); md(ER, f"{a.out_dir}/estimate_reliability.md")
    if not os.path.exists(f"{a.run_dir}/{lines[0]}.genes.tsv"):
        return
    # ---- genes flagged in many lines (only the lines given; NOT a panel-wide survey)
    GF = pd.concat(gene_flag)
    cnt = GF.groupby("gene_id").size().rename("lines_flagged")
    GA = []
    for L in lines:
        ga = pd.read_csv(f"{a.run_dir}/{L}.genes_aw.tsv", sep="\t"); ga["line"] = L; GA.append(ga)
    GA = pd.concat(GA)
    aw_cnt = GA[GA[f"runs_{a.truth}"] > 0].groupby("gene_id").size().rename(f"lines_with_AW_run_{a.truth}")
    meta = GA.groupby("gene_id").agg(chrom=("chrom", "first"), genic_bp=("genic_bp", "first"))
    names = pd.read_csv(f"{a.run_dir}/{lines[0]}.genes.tsv", sep="\t", usecols=["gene_id", "gene_name", "start", "end"]).set_index("gene_id")
    TG = meta.join(names).join(cnt).join(aw_cnt).fillna(0)
    TG = TG.sort_values([f"lines_with_AW_run_{a.truth}", "lines_flagged", "genic_bp"], ascending=[False, False, True]).reset_index()
    TG.to_csv(f"{a.out_dir}/genes_flag_counts.tsv", sep="\t", index=False)
    TG["start"] = TG["start"].astype(int); TG["end"] = TG["end"].astype(int)
    md(TG.head(50), f"{a.out_dir}/top50_genes.md")
    # distribution: in how many lines are genes flagged / with AW runs
    n = len(lines)
    dist = dict(lines=n, genes=len(TG), genes_flagged_in_any=int((TG["lines_flagged"] > 0).sum()),
                genes_flagged_in_half=int((TG["lines_flagged"] >= n / 2).sum()), genes_flagged_in_90pct=int((TG["lines_flagged"] >= 0.9 * n).sum()),
                genes_AW_run_in_any=int((TG[f"lines_with_AW_run_{a.truth}"] > 0).sum()),
                genes_AW_run_in_half=int((TG[f"lines_with_AW_run_{a.truth}"] >= n / 2).sum()),
                genes_AW_run_in_90pct=int((TG[f"lines_with_AW_run_{a.truth}"] >= 0.9 * n).sum()))
    json.dump(dist, open(f"{a.out_dir}/gene_recurrence.json", "w"), indent=1)
    print(json.dumps(dist, indent=1))


if __name__ == "__main__":
    main()
