"""s1-13：シグネチャーが別の研究・品種で再現するかを、順位で調べる（解析1、RQ1・H1）。

各検証の比較で遺伝子を倍率（縮小した倍率があればそれ）で並べ、シグネチャーの遺伝子が上側に偏るかを
AUC（0.5 で偏りなし、1 で全部が最上位）と Mann–Whitney の片側検定で調べる。
反復の無い P6 と、補足表しか無い P20 もこの方法なら使える。
※ この検定は遺伝子間の相関を考えないので p 値は小さく出やすい。判定は AUC（効果量）を主に読み、
   反復のある研究は s1/12 の CAMERA の結果と並べて読む。

使い方: python s1_signatures/13_validate_ranked.py
出力  : results/s1/
  validation_ranked.tsv   … 比較 × シグネチャー の AUC・p・補正p
  h1_summary.tsv          … H1 の判定（主な閾値と、感度分析の閾値ごと）
  validation_auc.png      … AUC の図
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import (RES, auc_and_p, bh, load_config, load_de, log, out_dir, p6_lfc,  # noqa: E402
                           rank_stat, read_gene_sets, setup_plot)


def contrasts(cfg: dict) -> list[dict]:
    """検証に使う比較の一覧（倍率の Series 付き）。"""
    out = []
    for v in cfg["validation"]:
        if v["contrast"] == "auto_temperatures":
            m = p6_lfc(v["dataset"], cfg["thresholds"]["min_tpm"])
            if m is None:
                continue
            for t in m.columns:
                out.append({"dataset": v["dataset"], "contrast": f"T{t:g}_vs_H", "axis": v["axis"],
                            "temp": t, "stat": m[t]})
            continue
        d = load_de(v["dataset"], v["contrast"])
        if d is not None:
            out.append({"dataset": v["dataset"], "contrast": v["contrast"], "axis": v["axis"], "temp": np.nan,
                        "stat": rank_stat(d)})
    tc = RES / "table_contrasts.tsv"
    if tc.exists():
        for _, r in pd.read_csv(tc, sep="\t").iterrows():
            d = load_de(r["dataset"], r["contrast"])
            if d is not None and r["axis"] in ("lowtemp", "ethylene"):
                out.append({"dataset": r["dataset"], "contrast": r["contrast"], "axis": r["axis"],
                            "temp": np.nan, "stat": rank_stat(d)})
    return out


def evaluate(cons: list[dict], sets: dict[str, set]) -> pd.DataFrame:
    rows = []
    for c in cons:
        for name in ("ETH", "LT"):
            s = sets.get(name, set())
            auc, p, n = auc_and_p(c["stat"], pd.Series(True, index=list(s)))
            rows.append({"dataset": c["dataset"], "contrast": c["contrast"], "axis": c["axis"], "temp": c["temp"],
                         "signature": name, "matched_axis": (name == "ETH") == (c["axis"] == "ethylene"),
                         "n_genes_found": n, "AUC": auc, "p_greater": p})
    t = pd.DataFrame(rows)
    t["padj_BH"] = bh(t["p_greater"])
    return t


def h1(t: pd.DataFrame, sets: dict, cfg: dict) -> dict:
    a = cfg["h1"]["auc_min"]
    ok = (t["AUC"] >= a) & (t["padj_BH"] < cfg["thresholds"]["padj"]) & t["matched_axis"]
    t = t.assign(ok=ok)
    cool = cfg["h1"]["cool_temps"]
    lt = t[(t["signature"] == "LT")]
    lt_p6 = lt[(lt["dataset"] == "P6temp") & lt["temp"].isin(cool)]["ok"].any()
    lt_tables = lt[(lt["dataset"] != "P6temp") & (lt["axis"] == "lowtemp")].groupby("dataset")["ok"].any()
    eth_all = t[(t["signature"] == "ETH") & (t["axis"] == "ethylene")].groupby("dataset")["ok"].any()
    need = cfg["h1"].get("eth_datasets", ["P4", "P9"])
    eth = eth_all.reindex(need)
    e, l = sets.get("ETH", set()), sets.get("LT", set())
    jac = len(e & l) / max(1, len(e | l))
    lt_pass = bool(lt_p6 or lt_tables.any())
    eth_pass = bool(eth.notna().all() and eth.fillna(False).astype(bool).all())
    # 「データが無い」と「再現しなかった」を分ける。必須の研究の結果が無いのに再現しなかったものも無ければ、判定できない
    missing = [k for k, v in eth.items() if pd.isna(v)]
    have_lt = bool((lt["dataset"] == "P6temp").any() or len(lt_tables))
    eth_failed = bool((eth.dropna().astype(bool) == False).any())  # noqa: E712
    if lt_pass and eth_pass and jac < cfg["h1"]["jaccard_max"]:
        verdict = "支持"
    elif (missing or not have_lt) and not eth_failed and (lt_pass or not have_lt) and jac < cfg["h1"]["jaccard_max"]:
        lack = missing + ([] if have_lt else ["低温の検証データ"])
        verdict = f"判定できない（{'・'.join(lack)} の結果が無い）"
    else:
        verdict = "支持されない"
    return {"LT_P6_cool": bool(lt_p6), "LT_tables": ";".join(f"{k}={bool(v)}" for k, v in lt_tables.items()),
            "ETH_by_dataset": ";".join(f"{k}={bool(v)}" for k, v in eth_all.items()), "jaccard": round(jac, 3),
            "ETH_missing": ",".join(missing), "LT_reproduced": lt_pass, "ETH_reproduced": eth_pass, "H1": verdict}


def main() -> None:
    cfg = load_config("analysis.yaml")
    out = out_dir("s1")
    if not (out / "signatures.tsv").exists():
        sys.exit("results/s1/signatures.tsv がありません（11 を先に）")
    cons = contrasts(cfg)
    if not cons:
        sys.exit("検証に使える比較がありません（s0_rnaseq を先に）")
    sets = read_gene_sets(out / "signatures.tsv")
    t = evaluate(cons, sets)
    t.round(4).to_csv(out / "validation_ranked.tsv", sep="\t", index=False)

    summ = []
    for s in cfg["thresholds"]["sensitivity"]:
        f = out / f"signatures_{s['padj']}_{s['lfc']}.tsv"
        if f.exists():
            ss = read_gene_sets(f)
            summ.append({"padj": s["padj"], "lfc": s["lfc"], **h1(evaluate(cons, ss), ss, cfg)})
    main_h1 = h1(t, sets, cfg)
    summ.insert(0, {"padj": "主", "lfc": "主", **main_h1})
    pd.DataFrame(summ).to_csv(out / "h1_summary.tsv", sep="\t", index=False)
    log(f"H1（主な閾値）: {main_h1['H1']}  低温の再現={main_h1['LT_reproduced']} "
        f"エチレンの再現={main_h1['ETH_reproduced']} Jaccard={main_h1['jaccard']}")

    plt = setup_plot()
    piv = t.pivot_table(index=["dataset", "contrast"], columns="signature", values="AUC")
    fig, ax = plt.subplots(figsize=(4.5, 0.32 * len(piv) + 1.2))
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=0.2, vmax=0.8, aspect="auto")
    ax.set_xticks(range(len(piv.columns)))
    ax.set_xticklabels(piv.columns)
    ax.set_yticks(range(len(piv)))
    ax.set_yticklabels([f"{a} {b}" for a, b in piv.index], fontsize=7)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            ax.text(j, i, f"{piv.values[i, j]:.2f}", ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, label="AUC")
    ax.set_title("シグネチャーの再現（AUC）", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "validation_auc.png", dpi=150)
    log(f"完了: {out}/validation_ranked.tsv, h1_summary.tsv")


if __name__ == "__main__":
    main()
