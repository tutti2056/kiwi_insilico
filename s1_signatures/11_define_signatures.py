"""s1-11：エチレン・低温シグネチャーを P21 で作る（解析1、RQ1）。

定義（config/analysis.yaml の signature_def と thresholds）
  ETH : プロピレン5日 対 収穫時 で上がり、20°C・1-MCP 下4週 対 収穫時 では上がらない遺伝子
        （同じ時期の無処理区が無いので、時間の経過で上がる遺伝子を除く）
  LT  : 5°C 対 20°C（1-MCP 下）で上がり、5°C 対 収穫時 でも上がる遺伝子
        （20°C で下がっただけの遺伝子を除く）
  補助 LT_P6 : P6（Hort16A）で、涼温（8〜12°C）のどれかで収穫時より上がり、16°C より 0.5 以上高い遺伝子。
        品種の比較（s4）で、讃岐ゴールドの応答を「讃岐ゴールドで作ったのではない物差し」で測るために使う
  分類 : ETH と LT の両方 = 両方、片方だけ = エチレンだけ／低温だけ

使い方: python s1_signatures/11_define_signatures.py
出力  : results/s1/
  signatures.tsv          … gene, signature（ETH, LT, LT_P6）主な閾値のもの
  gene_classes.tsv        … 遺伝子ごとの分類（エチレンだけ・低温だけ・両方・なし）と倍率
  signature_sensitivity.tsv … 閾値を変えたときの遺伝子数と重なり（Jaccard）
  signatures_<padj>_<lfc>.tsv … 閾値ごとのシグネチャー
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import direction, load_config, load_de, log, out_dir, p6_lfc  # noqa: E402

CLASS = {(True, False): "エチレンだけ", (False, True): "低温だけ", (True, True): "両方", (False, False): "なし"}


def jaccard(a: set, b: set) -> float:
    return len(a & b) / max(1, len(a | b))


def define(de: dict, padj: float, lfc: float) -> tuple[set, set, pd.DataFrame]:
    up = {k: direction(v, padj, lfc) > 0 for k, v in de.items()}
    genes = de["ethylene"].index.union(de["lowtemp"].index)
    g = lambda k: up[k].reindex(genes, fill_value=False)  # noqa: E731
    eth = g("ethylene") & ~g("roomtemp_vs_D0")
    lt = g("lowtemp") & g("lowtemp_vs_D0")
    cls = pd.Series([CLASS[(bool(e), bool(l))] for e, l in zip(eth, lt)], index=genes)
    return set(genes[eth]), set(genes[lt]), cls


def lt_from_p6(cfg: dict, lfc: float) -> set:
    m = p6_lfc(min_tpm=cfg["thresholds"]["min_tpm"])
    if m is None:
        return set()
    cool = [t for t in cfg["h1"]["cool_temps"] if t in m.columns]
    if not cool:
        return set()
    best = m[cool].max(axis=1)
    ok = best >= lfc
    if 16.0 in m.columns:
        ok &= (best - m[16.0]) >= 0.5
    return set(m.index[ok])


def main() -> None:
    cfg = load_config("analysis.yaml")
    sd = cfg["signature_def"]
    de = {k: load_de(sd["dataset"], sd[k]) for k in ("ethylene", "lowtemp", "lowtemp_vs_D0", "roomtemp_vs_D0")}
    miss = [k for k, v in de.items() if v is None]
    if miss:
        sys.exit(f"{sd['dataset']} の比較がありません: {miss}（s0_rnaseq/05_deseq2.R を先に）")
    out = out_dir("s1")
    th = cfg["thresholds"]

    sens = []
    for s in th["sensitivity"]:
        e, l, _ = define(de, s["padj"], s["lfc"])
        lp6 = lt_from_p6(cfg, s["lfc"])
        tag = f"{s['padj']}_{s['lfc']}"
        rows = [(g, "ETH") for g in sorted(e)] + [(g, "LT") for g in sorted(l)] + [(g, "LT_P6") for g in sorted(lp6)]
        pd.DataFrame(rows, columns=["gene", "signature"]).to_csv(out / f"signatures_{tag}.tsv", sep="\t", index=False)
        sens.append({"padj": s["padj"], "lfc": s["lfc"], "n_ETH": len(e), "n_LT": len(l), "n_both": len(e & l),
                     "jaccard_ETH_LT": round(jaccard(e, l), 3), "n_LT_P6": len(lp6),
                     "jaccard_LT_LT_P6": round(jaccard(l, lp6), 3) if lp6 else np.nan})
    pd.DataFrame(sens).to_csv(out / "signature_sensitivity.tsv", sep="\t", index=False)

    eth, lt, cls = define(de, th["padj"], th["lfc"])
    lp6 = lt_from_p6(cfg, th["lfc"])
    rows = [(g, "ETH") for g in sorted(eth)] + [(g, "LT") for g in sorted(lt)] + [(g, "LT_P6") for g in sorted(lp6)]
    pd.DataFrame(rows, columns=["gene", "signature"]).to_csv(out / "signatures.tsv", sep="\t", index=False)
    tab = pd.DataFrame({"class": cls})
    for k, v in de.items():
        tab[f"lfc_{k}"] = v["log2FoldChange"].reindex(tab.index).round(2)
        tab[f"padj_{k}"] = v["padj"].reindex(tab.index)
    tab.index.name = "gene"
    tab.to_csv(out / "gene_classes.tsv", sep="\t")
    log(f"ETH {len(eth)}、LT {len(lt)}、両方 {len(eth & lt)}、Jaccard {jaccard(eth, lt):.3f}、LT_P6 {len(lp6)}")
    log("分類: " + ", ".join(f"{k}={v}" for k, v in cls.value_counts().items()))
    log(f"完了: {out}/signatures.tsv, gene_classes.tsv, signature_sensitivity.tsv")


if __name__ == "__main__":
    main()
