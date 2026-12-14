"""s2-23：経路スコアと果実の変化を、同じ研究・同じ時点の組で対応させる（解析2、RQ2）。

研究ごとに、群（条件・時点）の平均スコア（ETH・LT・MAT）と、同じ群の果実の進み具合（軟化・酸の減少・SSC・デンプン分解）の
スピアマン相関を計算し、ランダム効果のメタ解析（DerSimonian–Laird、フィッシャーの z 変換）でまとめる。
研究をまたいで点をまとめて1つの相関にすることはしない（研究の差が見かけの相関を作るため）。

使い方: python s2_pathways_fruit/23_score_vs_fruit.py
入力  : results/s1/scores_long.tsv、果実の表（config/fruit_columns.yaml）、
        config/sample_fruit_map.tsv（RNA-seq の群 と 果実の表の行 の対応。手で作る。README 参照）
出力  : results/s2/score_fruit_points.tsv … 対応させた群ごとのスコアと進み具合
        results/s2/score_fruit_corr.tsv   … 研究 × シグネチャー × 項目 の相関
        results/s2/score_fruit_meta.tsv   … メタ解析の結果（4群以上の研究だけ使う）
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, log, out_dir  # noqa: E402

spec = importlib.util.spec_from_file_location("fp", Path(__file__).with_name("21_fruit_progress.py"))
fp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fp)


def progress_table(d: pd.DataFrame) -> pd.DataFrame:
    """果実の表の各行に、進み具合（0〜1）を付ける（21 と同じ定義）。"""
    out = []
    for g, dg in d.groupby("group"):
        ext = {it: (dg[col].min() if s < 0 else dg[col].max()) for it, (col, s) in fp.ITEMS.items()}
        for _, s in dg.groupby("treatment", dropna=False):
            s = s.sort_values("day").copy()
            for it, (col, sign) in fp.ITEMS.items():
                x0 = s[col].iloc[0]
                den = (x0 - ext[it]) if sign < 0 else (ext[it] - x0)
                s[it] = ((x0 - s[col]) if sign < 0 else (s[col] - x0)) / den if np.isfinite(den) and den > 0 else np.nan
            out.append(s)
    return pd.concat(out) if out else d


def dl_meta(r: np.ndarray, n: np.ndarray) -> dict:
    z, v = np.arctanh(np.clip(r, -0.999, 0.999)), 1 / (n - 3)
    w = 1 / v
    zf = np.sum(w * z) / np.sum(w)
    q = np.sum(w * (z - zf) ** 2)
    tau2 = max(0.0, (q - (len(z) - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w))) if len(z) > 1 else 0.0
    ws = 1 / (v + tau2)
    zr = np.sum(ws * z) / np.sum(ws)
    se = np.sqrt(1 / np.sum(ws))
    return {"r_pooled": np.tanh(zr), "lo95": np.tanh(zr - 1.96 * se), "hi95": np.tanh(zr + 1.96 * se),
            "p": 2 * norm.sf(abs(zr / se)), "tau2": tau2, "I2": max(0.0, (q - (len(z) - 1)) / q) if q > 0 else 0.0}


def main() -> None:
    out = out_dir("s2")
    sp = ROOT / "results/s1/scores_long.tsv"
    mp = ROOT / "config/sample_fruit_map.tsv"
    if not sp.exists():
        sys.exit("results/s1/scores_long.tsv がありません（s1 を先に）")
    if not mp.exists():
        sys.exit("config/sample_fruit_map.tsv がありません（RNA-seq の群と果実の表の対応を書く。README 参照）")
    sc = pd.read_csv(sp, sep="\t")
    sc = sc[sc["method"] == "z_mean"].groupby(["dataset", "group", "signature"])["score"].mean().unstack("signature")
    fr = progress_table(fp.load_fruit(False))
    mp = pd.read_csv(mp, sep="\t", dtype=str)
    pts = []
    for _, r in mp.iterrows():
        m = fr[(fr["study"].astype(str) == r["fruit_study"]) & (fr["cultivar"].astype(str) == r["fruit_cultivar"])
               & (fr["treatment"].astype(str) == r["fruit_treatment"]) & (fr["day"] == float(r["fruit_day"]))]
        if m.empty or (r["dataset"], r["group"]) not in sc.index:
            log(f"対応が見つかりません: {r.to_dict()}")
            continue
        rec = {"dataset": r["dataset"], "group": r["group"], **sc.loc[(r["dataset"], r["group"])].to_dict()}
        rec.update({it: float(m[it].mean()) for it in fp.ITEMS})
        pts.append(rec)
    pts = pd.DataFrame(pts)
    if pts.empty:
        sys.exit("対応させた点がありません")
    pts.round(4).to_csv(out / "score_fruit_points.tsv", sep="\t", index=False)
    sigs = [c for c in ("ETH", "LT", "LT_P6", "MAT") if c in pts.columns]
    corr = []
    for ds, d in pts.groupby("dataset"):
        for s in sigs:
            for it in fp.ITEMS:
                x = d[[s, it]].dropna()
                if len(x) < 3 or x[it].nunique() < 2:
                    continue
                rho = spearmanr(x[s], x[it]).statistic
                corr.append({"dataset": ds, "signature": s, "item": it, "n_groups": len(x), "spearman": round(rho, 3)})
    corr = pd.DataFrame(corr)
    corr.to_csv(out / "score_fruit_corr.tsv", sep="\t", index=False)
    meta = []
    for (s, it), d in corr.groupby(["signature", "item"]):
        d = d[d["n_groups"] >= 4]
        if len(d) == 0:
            continue
        res = dl_meta(d["spearman"].to_numpy(float), d["n_groups"].to_numpy(float))
        meta.append({"signature": s, "item": it, "n_studies": len(d), "studies": ",".join(d["dataset"]),
                     **{k: round(v, 3) for k, v in res.items()}})
    pd.DataFrame(meta).to_csv(out / "score_fruit_meta.tsv", sep="\t", index=False)
    if meta:
        log("メタ解析:\n" + pd.DataFrame(meta).to_string(index=False))
    log(f"完了: {out}/score_fruit_corr.tsv, score_fruit_meta.tsv")


if __name__ == "__main__":
    main()
