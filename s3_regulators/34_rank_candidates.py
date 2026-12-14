"""s3-34：低温経路で軟化（細胞壁の遺伝子）を動かす転写因子の候補を順位づけし、H3 の材料をまとめる（解析3）。

転写因子ごとに次を数える。
  n_LT_cellwall / n_LT_sugar : 研究をまたいで正に共発現する「低温だけで上がる 細胞壁 / 糖化」の遺伝子の数
  motif_support              : その転写因子のファミリーが結合する配列（analysis.yaml の tf_motif_map）を、
                               共発現する細胞壁の標的が持つ割合 ÷ 低温だけで上がる細胞壁の遺伝子全体で持つ割合
  tf_class                   : 転写因子自身の分類（低温だけ・両方 なら、低温で誘導される調節因子として自然）
  P6_cool_max                : P6 で涼温（8〜12°C）の最大の上がり方（log2）
順位は n_LT_cellwall_disc（区別できる研究での細胞壁の標的の数）、n_LT_cellwall、tf_class、motif_support の順に並べる。

陽性対照：CTS1 と BAM3.3・BAM3.5 が正に共発現する組として残っているか。残っていなければ手法を見直す（H3 は保留）。

H3 の判定（細胞壁と糖化で、共発現する転写因子が分かれるか）には、「区別できる研究」だけを使う。
  低温だけで上がる糖化の遺伝子と細胞壁の遺伝子の平均の動き（研究内で標準化した値の平均）の、試料単位の
  スピアマン相関が |r| < r_min（共発現の閾値）の研究。こうした研究なら、片方の群とまったく同じ動きをする転写因子でも、
  もう一方の群とは閾値を超えない。1つの涼温条件しか無い研究や、どれも右肩上がりの時系列では2つの群が一緒に動くので、
  転写因子がどちらと共発現するかを区別できない。
  区別できる研究のうち min_studies 以上の論文で正の相関（r ≥ r_min）があり、負の相関が無い組だけを H3 の集計に使う
  （1研究だけだと、12試料ほどでは偶然 r ≥ r_min を超える組が出るため）。

使い方: python s3_regulators/34_rank_candidates.py
出力  : results/s3/candidates.tsv、results/s3/h3_evidence.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import (ROOT, expression, gene_families, gene_labels, load_config, log, out_dir, p6_lfc,  # noqa: E402
                           positive_control_targets, strip_ver, within_z)


def main() -> None:
    cfg = load_config("analysis.yaml")
    out = out_dir("s3")
    need = [out / "tf_list.tsv", out / "coexpr_pairs.tsv", ROOT / "results/s1/gene_classes.tsv"]
    miss = [str(p) for p in need if not p.exists()]
    if miss:
        sys.exit(f"入力がありません: {miss}")
    tf = pd.read_csv(out / "tf_list.tsv", sep="\t").set_index("gene")["tf_family"]
    pairs = pd.read_csv(out / "coexpr_pairs.tsv", sep="\t")
    pos = pairs[pairs["sign"] == "+"]
    cls = pd.read_csv(ROOT / "results/s1/gene_classes.tsv", sep="\t", index_col=0)["class"]
    cls.index = strip_ver(cls.index)
    fam = gene_families()
    cat = fam["category"] if fam is not None else pd.Series(dtype=str)
    tclass = pos["target"].map(cls).fillna("なし")
    tcat = pos["target"].map(cat).fillna("")
    pos = pos.assign(t_class=tclass, t_cat=tcat)
    lt_cw_all = set(cls.index[(cls == "低温だけ")]) & set(cat.index[cat == "細胞壁"])

    cnt = None
    mp = out / "motif_counts.tsv"
    if mp.exists():
        cnt = pd.read_csv(mp, sep="\t", index_col=0)
    mmap = cfg.get("tf_motif_map", {})
    m6 = p6_lfc(min_tpm=cfg["thresholds"]["min_tpm"])
    cool = [t for t in cfg["h1"]["cool_temps"] if m6 is not None and t in m6.columns]
    labels = gene_labels()

    rows = []
    for t, d in pos.groupby("tf"):
        cw = d[(d["t_class"] == "低温だけ") & (d["t_cat"] == "細胞壁")]["target"]
        sg = d[(d["t_class"] == "低温だけ") & (d["t_cat"] == "糖化")]["target"]
        fam_ = tf.get(t, "")
        ms = np.nan
        motifs = [m for m in mmap.get(fam_, []) if cnt is not None and m in cnt.columns]
        if motifs and len(cw):
            has = (cnt[motifs] > 0).any(axis=1)
            base = has.reindex(list(lt_cw_all)).mean()
            ms = round(float(has.reindex(cw).mean() / base), 2) if base and base > 0 else np.nan
        rows.append({"tf": t, "label": labels.get(t, ""), "tf_family": fam_, "tf_class": cls.get(t, "なし"),
                     "n_LT_cellwall": len(cw), "n_LT_sugar": len(sg), "n_targets_all": len(d),
                     "motif_support": ms,
                     "P6_cool_max": round(float(m6.loc[t, cool].max()), 2) if cool and t in m6.index else np.nan,
                     "LT_cellwall_targets": ",".join(cw[:15])})
    cand = pd.DataFrame(rows)
    if cand.empty:
        sys.exit("正に共発現する組がありません")
    cand["tf_lt"] = cand["tf_class"].isin(["低温だけ", "両方"]).astype(int)
    cand = cand.sort_values(["n_LT_cellwall", "tf_lt", "motif_support"], ascending=[False, False, False])

    # 区別できる研究
    cc = cfg["coexpression"]
    lt_sg = [g for g in cls.index[(cls == "低温だけ")] if cat.get(g) == "糖化"]
    lt_cw = [g for g in cls.index[(cls == "低温だけ")] if cat.get(g) == "細胞壁"]
    prog = []
    for s in cc["datasets"]:
        x, smp = expression(s)
        if x is None:
            continue
        z = within_z(x[x.std(axis=1) > 0])
        a, b = z.reindex([g for g in lt_sg if g in z.index]), z.reindex([g for g in lt_cw if g in z.index])
        if len(a) < 3 or len(b) < 3:
            continue
        # 共発現と同じ尺度（試料単位のスピアマン相関）で、2つの群の平均の動きを比べる
        r = float(a.mean().rank().corr(b.mean().rank()))
        prog.append({"dataset": s, "n_samples": z.shape[1], "n_sugar": len(a), "n_cellwall": len(b), "r_programs": round(r, 3),
                     "discriminating": bool(abs(r) < cc["r_min"])})
    prog = pd.DataFrame(prog)
    prog.to_csv(out / "program_correlation.tsv", sep="\t", index=False)
    disc = [d for d in prog.loc[prog["discriminating"], "dataset"]] if len(prog) else []
    log("区別できる研究: " + (", ".join(disc) or "なし") + "（program_correlation.tsv）")
    # 区別できる研究で、論文単位で数えて min_studies 以上（区別できる論文がそれより少なければその数）で支持される組
    paper_of = cc.get("paper_of") or {}
    dpapers = {}
    for d in disc:
        if f"r_{d}" in pos.columns:
            dpapers.setdefault(paper_of.get(d, d), []).append(f"r_{d}")
    if dpapers:
        need = min(cc["min_studies"], len(dpapers))
        sup = sum(((pos[c] >= cc["r_min"]).any(axis=1)).astype(int) for c in dpapers.values())
        opp = sum(((pos[c] <= -cc["r_min"]).any(axis=1)).astype(int) for c in dpapers.values())
        pos_d = pos[(sup >= need) & (opp == 0)]
    else:
        pos_d = pos.iloc[0:0]
    dcnt = pos_d.groupby("tf").apply(lambda d: pd.Series({
        "n_LT_cellwall_disc": int(((d["t_class"] == "低温だけ") & (d["t_cat"] == "細胞壁")).sum()),
        "n_LT_sugar_disc": int(((d["t_class"] == "低温だけ") & (d["t_cat"] == "糖化")).sum())})) if len(pos_d) else \
        pd.DataFrame(columns=["n_LT_cellwall_disc", "n_LT_sugar_disc"])
    cand = cand.merge(dcnt, left_on="tf", right_index=True, how="left").fillna({"n_LT_cellwall_disc": 0, "n_LT_sugar_disc": 0})
    cand = cand.sort_values(["n_LT_cellwall_disc", "n_LT_cellwall", "tf_lt", "motif_support"], ascending=False)
    cand.drop(columns="tf_lt", errors="ignore").to_csv(out / "candidates.tsv", sep="\t", index=False)

    pc = cfg["positive_control"]
    targets = positive_control_targets(cfg)
    rec = pos[(pos["tf"] == pc["tf"]) & (pos["target"].isin(targets))]
    t_cw = set(cand.loc[cand["n_LT_cellwall_disc"] >= 2, "tf"])
    t_sg = set(cand.loc[cand["n_LT_sugar_disc"] >= 2, "tf"])
    jac = len(t_cw & t_sg) / max(1, len(t_cw | t_sg))
    ev = {"positive_control_recovered": len(rec) > 0,
          "positive_control_pairs": ";".join(f"{a}-{b}(r={r})" for a, b, r in rec[["tf", "target", "r_mean"]].itertuples(index=False)),
          "discriminating_datasets": ",".join(disc), "n_discriminating": len(disc),
          "n_tf_cellwall": len(t_cw), "n_tf_sugar": len(t_sg), "jaccard_tf_sets": round(jac, 3),
          "cts1_with_cellwall": pc["tf"] in t_cw,
          "cellwall_specific_tfs": ",".join(sorted(t_cw - t_sg)[:20])}
    pd.DataFrame([ev]).to_csv(out / "h3_evidence.tsv", sep="\t", index=False)
    log(f"陽性対照（CTS1–BAM3）: {'回収できた' if ev['positive_control_recovered'] else '回収できない'}")
    log(f"細胞壁と共発現する転写因子 {len(t_cw)}、糖化と共発現する転写因子 {len(t_sg)}、重なり Jaccard {jac:.2f}")
    log(f"完了: {out}/candidates.tsv, h3_evidence.tsv")


if __name__ == "__main__":
    main()
