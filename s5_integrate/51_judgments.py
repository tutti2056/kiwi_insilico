"""s5-51：s1〜s4 の結果を集め、計画書の判定基準で H1〜H4 を判定し、品種ごとのまとめ表を作る（解析5）。

判定基準（計画書「仮説の判定基準」と config/analysis.yaml）
  H1 : 低温シグネチャーが P6 か P20 で、エチレンシグネチャーが P4 と P9 で再現（AUC ≥ 0.65、補正p < 0.05）し、
       2つのシグネチャーの Jaccard < 0.2
  H2 : 遺伝子の側（最大応答の温度の95%区間が重ならない、または室温・エチレンなしで上がる割合が群で違う）と、
       果実の側（項目ごとに速さが最大の温度か、20°C での相対的な速さが違う）の両方で差がある
  H3 : 陽性対照（CTS1–BAM3）を回収したうえで、細胞壁とだけ共発現する転写因子がある（重なり Jaccard < 0.5）、
       または低温だけで上がる細胞壁と糖化の遺伝子で、モチーフを持つ割合が違う（補正p < 0.05）
  H4 : 熟度で補正しても、低温応答の大きさの品種差が補正前の半分以上残る（s4）

使い方: python s5_integrate/51_judgments.py
出力  : results/s5/judgments.md、results/s5/cultivar_summary.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, load_config, log, out_dir  # noqa: E402

R = ROOT / "results"


def rd(p: Path) -> pd.DataFrame | None:
    return pd.read_csv(p, sep="\t") if p.exists() and p.stat().st_size > 1 else None


def judge_h1(lines: list) -> str:
    h = rd(R / "s1/h1_summary.tsv")
    if h is None:
        lines.append("- 結果がありません（s1 を実行）")
        return "未実行"
    m = h.iloc[0]
    lines.append(f"- 低温シグネチャーの再現：P6 の涼温 = {m['LT_P6_cool']}、補足表 = {m['LT_tables'] or 'なし'}")
    lines.append(f"- エチレンシグネチャーの再現（研究ごと）：{m['ETH_by_dataset'] or 'なし'}")
    lines.append(f"- 2つのシグネチャーの重なり（Jaccard）：{m['jaccard']}")
    sens = h.iloc[1:]
    if len(sens):
        same = (sens["H1"] == m["H1"]).mean()
        lines.append(f"- 閾値を変えても同じ判定になった割合：{same:.0%}（{len(sens)} 通り）")
    cam = rd(R / "s1/camera.tsv")
    if cam is not None:
        ok = cam[((cam["signature"] == "ETH") & (cam["axis"] == "ethylene")) | ((cam["signature"] == "LT") & (cam["axis"] == "lowtemp"))]
        ok = ok[(ok["direction"] == "Up") & (ok["padj_BH"] < 0.05)]
        lines.append(f"- CAMERA で有意に上がった比較：{', '.join(ok['dataset'] + ' ' + ok['contrast']) or 'なし'}")
    return m["H1"]


def judge_h2(lines: list, cfg: dict) -> str:
    gene_side, fruit_side = None, None
    pk = rd(R / "s2/family_peak_summary.tsv")
    if pk is not None and "intervals_overlap" in pk:
        for _, r in pk.iterrows():
            lines.append(f"- 最大応答の温度（{'平滑化あり' if r['smoothed'] else '平滑化なし'}）：糖化 {r['median_糖化']:.1f}°C "
                         f"[{r['lo95_糖化']:.1f}, {r['hi95_糖化']:.1f}]、細胞壁 {r['median_細胞壁']:.1f}°C "
                         f"[{r['lo95_細胞壁']:.1f}, {r['hi95_細胞壁']:.1f}]、区間の重なり = {r['intervals_overlap']}")
        gene_side = bool((~pk["intervals_overlap"].astype(bool)).all())
    fr = rd(R / "s2/family_fraction_up.tsv")
    if fr is not None and "padj_BH" in fr:
        sig = fr[fr["padj_BH"] < cfg["thresholds"]["padj"]]
        for _, r in fr.iterrows():
            lines.append(f"- {r['comparison']}：上がる割合 糖化 {r['up_糖化']}、細胞壁 {r['up_細胞壁']}、補正p = {r['padj_BH']:.3g}")
        gene_side = bool(gene_side) or len(sig) > 0
    ft = rd(R / "s2/fruit_temperature.tsv")
    if ft is not None and len(ft):
        diffs = []
        for (g, mcp), d in ft.groupby(["group", "mcp"]):
            d = d.set_index("item")
            g = f"{g}（1-MCP {'あり' if mcp else 'なし'}）"
            if "soft" in d.index and ("SSC" in d.index or "starch_loss" in d.index):
                o = "SSC" if "SSC" in d.index else "starch_loss"
                pdiff = abs(float(d.loc["soft", "peak_temp"]) - float(d.loc[o, "peak_temp"]))
                wdiff = abs(float(d.loc["soft", "rate_warm_rel"]) - float(d.loc[o, "rate_warm_rel"])) \
                    if np.isfinite(d.loc["soft", "rate_warm_rel"]) and np.isfinite(d.loc[o, "rate_warm_rel"]) else 0
                differ = pdiff >= 5 or wdiff >= 0.3
                diffs.append(differ)
                lines.append(f"- 果実 {g}：速さが最大の温度 軟化 {d.loc['soft','peak_temp']:g}°C・{o} {d.loc[o,'peak_temp']:g}°C、"
                             f"20°C 付近の相対的な速さ 軟化 {d.loc['soft','rate_warm_rel']}・{o} {d.loc[o,'rate_warm_rel']} → {'違う' if differ else '同じ程度'}")
        fruit_side = any(diffs) if diffs else None
    ld = rd(R / "s2/fruit_lead.tsv")
    if ld is not None and len(ld):
        n_lead = (~ld["verdict"].str.contains("はっきりしない")).sum()
        lines.append(f"- 系列ごとの先行の判定（95%区間が0を含まない）：{n_lead}/{len(ld)} 組で先行あり")
    if gene_side is None and fruit_side is None:
        return "未実行"
    if gene_side and fruit_side:
        return "支持"
    if gene_side or fruit_side:
        return "一部支持（" + ("遺伝子" if gene_side else "果実") + "の側だけ）"
    return "支持されない"


def judge_h3(lines: list, cfg: dict) -> str:
    ev = rd(R / "s3/h3_evidence.tsv")
    if ev is None:
        lines.append("- 結果がありません（s3 を実行）")
        return "未実行"
    e = ev.iloc[0]
    lines.append(f"- 陽性対照（CTS1–BAM3）：{'回収できた' if e['positive_control_recovered'] else '回収できない'} {e.get('positive_control_pairs', '') or ''}")
    lines.append(f"- 糖化と細胞壁の遺伝子を区別できる研究：{e.get('discriminating_datasets') or 'なし'}（これだけで集計）")
    lines.append(f"- 細胞壁と共発現する転写因子 {e['n_tf_cellwall']}、糖化と共発現する転写因子 {e['n_tf_sugar']}、重なり Jaccard {e['jaccard_tf_sets']}")
    lines.append(f"- CTS1 が細胞壁の遺伝子とも共発現するか：{e['cts1_with_cellwall']}")
    vs = rd(R / "s3/motif_set_vs_set.tsv")
    motif_diff = False
    if vs is not None and len(vs):
        v = vs[(vs["set_a"] == "LT_cellwall") & (vs["set_b"] == "LT_sugar")]
        s = v[v["padj_BH"] < cfg["thresholds"]["padj"]]
        motif_diff = len(s) > 0
        lines.append(f"- 低温だけで上がる 細胞壁 対 糖化 でモチーフの割合が違うもの：{', '.join(s['method'] + ':' + s['motif']) or 'なし'}")
    if int(e.get("n_discriminating", 0) or 0) == 0:
        return "保留（糖化と細胞壁の遺伝子を区別できる研究が無い）"
    if not bool(e["positive_control_recovered"]):
        return "保留（陽性対照を回収できない。閾値やデータを見直す）"
    separate = isinstance(e.get("cellwall_specific_tfs"), str) and len(e["cellwall_specific_tfs"]) > 0 \
        and float(e["jaccard_tf_sets"]) < 0.5
    return "支持" if (separate or motif_diff) else "支持されない"


def main() -> None:
    cfg = load_config("analysis.yaml")
    out = out_dir("s5")
    md = ["# 仮説の判定", "", "計画書の判定基準に従って自動でまとめたもの。数値の根拠は各 results/ の表を見ること。", ""]
    verdicts = {}
    for h, f in (("H1 経路の分離（RQ1）", judge_h1), ("H2 糖化と軟化の切り離し（RQ2）", judge_h2),
                 ("H3 低温経路の調節因子（RQ3）", judge_h3)):
        lines = []
        v = f(lines) if f is judge_h1 else f(lines, cfg)
        verdicts[h] = v
        md += [f"## {h}：{v}", ""] + lines + [""]
    ev = rd(R / "s4/h4_evidence.tsv")
    lines = []
    if ev is not None:
        e = ev.iloc[0]
        lines.append(f"- 熟度と低温応答の両方が分かる品種：{e['n_cultivars_with_both']}（{e.get('cultivars', '')}）")
        lines.append(f"- 補正前のばらつき {e['sd_before']}、補正後 {e['sd_after']}、比 {e['ratio_after_before']}")
        if isinstance(e.get("note"), str):
            lines.append(f"- {e['note']}")
        v = e["H4"]
    else:
        v = "未実行"
    verdicts["H4 感受性か熟度か（RQ4）"] = v
    md += [f"## H4 感受性か熟度か（RQ4）：{v}", ""] + lines + [""]
    md += ["## まとめ", "", "| 仮説 | 判定 |", "| --- | --- |"] + [f"| {k} | {v} |" for k, v in verdicts.items()]
    (out / "judgments.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    rows = []
    ft = rd(R / "s2/fruit_temperature.tsv")
    if ft is not None and len(ft):
        ft = ft.sort_values("mcp", ascending=False).drop_duplicates(["group", "item"])   # 1-MCP ありを優先
        p = ft.pivot_table(index="group", columns="item", values="peak_temp")
        w = ft.pivot_table(index="group", columns="item", values="rate_warm_rel")
        for g in p.index:
            rec = {"group": g}
            for it in p.columns:
                rec[f"peak_temp_{it}"] = p.loc[g, it]
                rec[f"warm_rel_{it}"] = w.loc[g, it] if it in w.columns else np.nan
            rows.append(rec)
    cs = pd.DataFrame(rows)
    li = rd(R / "s4/lt_induction.tsv")
    if li is not None and len(cs):
        cs["cultivar"] = cs["group"].str.split(" ", n=1).str[1]
        cs = cs.merge(li[["cultivar", "induction", "lo95", "hi95"]].rename(
            columns={"induction": "LT_induction", "lo95": "LT_lo95", "hi95": "LT_hi95"}), on="cultivar", how="left")
    cs.to_csv(out / "cultivar_summary.tsv", sep="\t", index=False)
    log("判定: " + "、".join(f"{k.split()[0]}={v}" for k, v in verdicts.items()))
    log(f"完了: {out}/judgments.md, cultivar_summary.tsv")


if __name__ == "__main__":
    main()
