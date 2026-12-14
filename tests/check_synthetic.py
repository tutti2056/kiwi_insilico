"""偽データで、仕込んだ信号が取り出せたかを確かめる（tests/run_synthetic.sh の最後に呼ばれる）。"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"
GENES = [f"Acc{i + 1:05d}" for i in range(800)]
GENES[100], GENES[500] = "Acc28966", "Acc12510"
fails = []


def check(cond: bool, msg: str) -> None:
    print(("OK   " if cond else "失敗 ") + msg)
    if not cond:
        fails.append(msg)


sig = pd.read_csv(R / "s1/signatures.tsv", sep="\t")
eth, lt = set(sig[sig.signature == "ETH"].gene), set(sig[sig.signature == "LT"].gene)
check(len(eth & set(GENES[0:60])) >= 55, "ETH にエチレンだけの遺伝子が入る")
check(len(eth & set(GENES[180:200])) == 0, "ETH から時間の経過だけの遺伝子が除かれる")
check(len(lt & set(GENES[100:180])) >= 75, "LT に低温だけの遺伝子が入る")
h1 = pd.read_csv(R / "s1/h1_summary.tsv", sep="\t").iloc[0]
check(h1["H1"] == "支持", f"H1 が支持される（{h1['H1']}）")

pk = pd.read_csv(R / "s2/family_peak_summary.tsv", sep="\t").iloc[0]
check(10 <= pk["median_糖化"] <= 14 and 2 <= pk["median_細胞壁"] <= 8,
      f"最大応答の温度 糖化 {pk['median_糖化']}°C、細胞壁 {pk['median_細胞壁']}°C")
check(not bool(pk["intervals_overlap"]), "2つの群の区間が重ならない")
fr = pd.read_csv(R / "s2/family_fraction_up.tsv", sep="\t").set_index("comparison")
r = fr.loc["P21 roomtemp_vs_D0"]
check(r["frac_糖化"] > r["frac_細胞壁"] and r["padj_BH"] < 0.05, "室温・エチレンなしで上がる割合は糖化の方が高い")
ft = pd.read_csv(R / "s2/fruit_temperature.tsv", sep="\t")
d = ft[(ft.group == "P25 Sanuki Gold") & (ft.mcp)].set_index("item")
check(5 <= d.loc["soft", "peak_temp"] <= 10, f"果実の軟化は涼温で最も速い（{d.loc['soft', 'peak_temp']}°C）")
check(d.loc["SSC", "rate_warm_rel"] > d.loc["soft", "rate_warm_rel"], "SSC は 20°C でも軟化より相対的に速い")
check((R / "s2/score_fruit_meta.tsv").stat().st_size > 1, "経路スコアと果実の対応のメタ解析が出る")

ev = pd.read_csv(R / "s3/h3_evidence.tsv", sep="\t").iloc[0]
check(bool(ev["positive_control_recovered"]), "陽性対照（CTS1–BAM3）を回収できる")
check(GENES[501] in str(ev["cellwall_specific_tfs"]), "細胞壁とだけ共発現する転写因子（TF 501）が見つかる")
check(not bool(ev["cts1_with_cellwall"]), "CTS1 は細胞壁の遺伝子とは共発現しない")
me = pd.read_csv(R / "s3/motif_enrichment.tsv", sep="\t")
x = me[(me.set == "LT_sugar") & (me.method == "regex") & (me.motif == "DRE_CRT")].iloc[0]
check(x["padj_BH"] < 0.05, "低温の糖化の遺伝子の上流に DRE が多い")
x = me[(me.set == "LT_cellwall") & (me.method == "pwm") & (me.motif.str.contains("ANAC"))]
check(len(x) > 0 and x.iloc[0]["padj_BH"] < 0.05, "PWM でも細胞壁の遺伝子の上流に NAC の結合配列が多い")

mh = pd.read_csv(R / "s4/maturity_harvest.tsv", sep="\t").set_index("dataset")["maturity_singscore"]
order = list(mh.sort_values().index)
check(order == ["P6temp", "P20_HY", "P9", "P4", "P20_JT", "P21", "P12"], f"収穫時の熟度の順が仕込んだ順になる（{order}）")
h4 = pd.read_csv(R / "s4/h4_evidence.tsv", sep="\t").iloc[0]
check(int(h4["n_cultivars_with_both"]) >= 3 and "判定できない" not in str(h4["H4"]),
      f"P20 の2品種が加わって H4 を判定できる（{h4['n_cultivars_with_both']} 品種、{h4['H4']}）")
d20 = pd.read_csv(R / "rnaseq/P20_JT/de_CT_vs_RT.tsv", sep="\t", index_col=0)
check(d20.loc["Acc12510", "padj"] < 0.05 and d20.loc["Acc12510", "log2FoldChange"] > 1, "P20 の取り込みで CTS1 が涼温で上がる")
pts = pd.read_csv(R / "s2/score_fruit_points.tsv", sep="\t")
check({"P20_JT", "P20_HY"} <= set(pts["dataset"]), "P20 の2品種が果実の値と対応づけられる")
po = pd.read_csv(R / "s1/published_overlap.tsv", sep="\t").set_index("name")
x = po.loc["P4_d3_upET_downMCP"]
check(x["recall"] > 0.4 and x["odds_ratio"] > 10, f"論文のリストとの突き合わせで仕込んだ一致が出る（再現率 {x['recall']:.2f}、オッズ比 {x['odds_ratio']:.0f}）")
ee = pd.read_csv(R / "s2/early_ethylene_onset.tsv", sep="\t", index_col=0)
check("P10+P17" in set(ee["table"]), "P10・P17 の同じ実験の時系列を1本にまとめられる")
t2g = pd.read_csv(ROOT / "refs/red5_acc/tx2gene.tsv", sep="\t", header=None, names=["tx", "gene"])
check(len(t2g) == 51 and t2g["gene"].nunique() == 50 and t2g["tx"].str.fullmatch(r"Acc\d{5}\.\d").all()
      and set(t2g.loc[t2g["gene"] == "Acc00050", "tx"]) == {"Acc00050.1", "Acc00050.2"},
      "Red5 の PSR 番号の参照を Acc 番号の名前に直せる（51 転写産物 → 50 遺伝子）")
check((R / "s5/judgments.md").exists(), "判定のまとめが出る")
if fails:
    print(f"\n{len(fails)} 件の確認が失敗しました")
    sys.exit(1)
print("\n仕込んだ信号はすべて取り出せました")
