"""s2-22：糖化の遺伝子群と細胞壁の遺伝子群で、温度への応答が違うかを比べる（解析2、RQ2・H2 の遺伝子の側）。

(a) 最大の応答を示す温度（P6、Hort16A）
    収穫時から2倍以上上がる遺伝子について、上がり方が最大の温度を求め、2つの群で分布を比べる。
    群の中央値の 95% 区間は遺伝子を入れ替えるブートストラップで出す。隣り合う温度で平滑化しても同じかを確かめる。
(b) エチレンなしの室温・1-MCP 下で上がる遺伝子の割合
    P21：20°C・1-MCP 下4週 対 収穫時、5°C 4週 対 収穫時
    P4 ：1-MCP 下で 3・5・7日 対 0日（どれかで上がれば「上がる」）
    補足資料から取り込んだ研究（P20 の金棠・紅陽）：涼温 対 室温、涼温 対 収穫時、室温 対 収穫時
    群ごとの割合を Fisher の正確検定で比べる（BH で補正）。

使い方: python s2_pathways_fruit/22_family_response.py [--boot 2000]
入力  : results/s0_names/gene_families.tsv、results/rnaseq/ の各研究、results/s1/gene_classes.tsv（あれば）
出力  : results/s2/
  family_peak_temp.tsv      … 遺伝子ごとの最大応答の温度
  family_peak_summary.tsv   … 群ごとの中央値と区間、差の区間（平滑化なし・あり）
  family_fraction_up.tsv    … 比較 × 群 の「上がる」割合と検定
  family_response.png
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import (RES, bh, direction, gene_families, load_config, load_de, log,  # noqa: E402
                           out_dir, p6_lfc, setup_plot)

CATS = ("糖化", "細胞壁")


def peak_table(m: pd.DataFrame, lfc: float, smooth: bool) -> pd.DataFrame:
    """応答する遺伝子（平滑化前に2倍以上）を選び、最大の温度は平滑化した値でも求められるようにする。"""
    resp = m[m.max(axis=1) >= lfc]
    mm = resp.T.rolling(3, center=True, min_periods=2).mean().T if smooth else resp
    return pd.DataFrame({"peak_temp": mm.idxmax(axis=1).astype(float), "max_lfc": resp.max(axis=1).round(2)})


def boot_median(x: np.ndarray, n: int, rng) -> tuple[float, float]:
    if len(x) < 3:
        return np.nan, np.nan
    b = np.median(rng.choice(x, (n, len(x)), replace=True), axis=1)
    return tuple(np.quantile(b, [0.025, 0.975]))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()
    cfg = load_config("analysis.yaml")
    th = cfg["thresholds"]
    fam = gene_families()
    if fam is None:
        sys.exit("results/s0_names/gene_families.tsv がありません（s0_names/06 を先に）")
    out = out_dir("s2")
    rng = np.random.default_rng(1)

    # (a) 最大応答の温度
    m = p6_lfc(min_tpm=th["min_tpm"])
    summ, peaks = [], []
    if m is not None:
        for smooth in (False, True):
            pk = peak_table(m, th["lfc"], smooth).join(fam[["family", "category"]], how="inner")
            if not smooth:
                pk.assign(smoothed=False).to_csv(out / "family_peak_temp.tsv", sep="\t", index_label="gene")
                peaks = pk
            xs = {c: pk.loc[pk["category"] == c, "peak_temp"].to_numpy() for c in CATS}
            rec = {"smoothed": smooth}
            for c in CATS:
                lo, hi = boot_median(xs[c], a.boot, rng)
                rec.update({f"n_{c}": len(xs[c]), f"median_{c}": np.median(xs[c]) if len(xs[c]) else np.nan,
                            f"lo95_{c}": lo, f"hi95_{c}": hi})
            if all(len(xs[c]) >= 3 for c in CATS):
                d = (np.median(rng.choice(xs["糖化"], (a.boot, len(xs["糖化"]))), axis=1)
                     - np.median(rng.choice(xs["細胞壁"], (a.boot, len(xs["細胞壁"]))), axis=1))
                rec.update({"diff_median(糖化−細胞壁)": float(np.median(d)),
                            "diff_lo95": float(np.quantile(d, 0.025)), "diff_hi95": float(np.quantile(d, 0.975)),
                            "p_mannwhitney": float(mannwhitneyu(xs["糖化"], xs["細胞壁"]).pvalue)})
                rec["intervals_overlap"] = not (rec[f"hi95_糖化"] < rec[f"lo95_細胞壁"] or rec[f"hi95_細胞壁"] < rec[f"lo95_糖化"])
            summ.append(rec)
        pd.DataFrame(summ).to_csv(out / "family_peak_summary.tsv", sep="\t", index=False)
        log("最大応答の温度（群の中央値）:\n" + pd.DataFrame(summ).round(2).to_string(index=False))
    else:
        log("P6temp の TPM がないので (a) は飛ばします")

    # (b) 上がる遺伝子の割合
    comps = []
    for c in ("roomtemp_vs_D0", "lowtemp_vs_D0", "lowtemp"):
        d = load_de("P21", c)
        if d is not None:
            comps.append((f"P21 {c}", direction(d, th["padj"], th["lfc"]) > 0))
    ups = [direction(load_de("P4", c), th["padj"], th["lfc"]) > 0 for c in ("mcp_time_d3", "mcp_time_d5", "mcp_time_d7")
           if load_de("P4", c) is not None]
    if ups:
        comps.append(("P4 1-MCP 下の時間変化", pd.concat(ups, axis=1).fillna(False).any(axis=1)))
    tc = RES / "table_contrasts.tsv"
    if tc.exists():
        for _, r in pd.read_csv(tc, sep="\t").iterrows():
            if r["axis"] in ("lowtemp", "lowtemp_vs_D0", "roomtemp"):
                comps.append((f"{r['dataset']} {r['contrast']}", direction(load_de(r["dataset"], r["contrast"]),
                                                                          th["padj"], th["lfc"]) > 0))
    fr = []
    for name, up in comps:
        rec = {"comparison": name}
        cnt = {}
        for c in CATS:
            g = fam.index[fam["category"] == c].intersection(up.index)
            u = int(up.reindex(g).fillna(False).sum())
            cnt[c] = (u, len(g) - u)
            rec.update({f"up_{c}": f"{u}/{len(g)}", f"frac_{c}": round(u / max(1, len(g)), 3)})
        if all(sum(v) > 0 for v in cnt.values()):
            odds, p = fisher_exact([list(cnt["糖化"]), list(cnt["細胞壁"])])
            rec.update({"odds_ratio": round(odds, 2), "p_fisher": p})
        fr.append(rec)
    fr = pd.DataFrame(fr)
    if len(fr) and "p_fisher" in fr:
        fr["padj_BH"] = bh(fr["p_fisher"])
    fr.to_csv(out / "family_fraction_up.tsv", sep="\t", index=False)
    if len(fr):
        log("上がる遺伝子の割合:\n" + fr.to_string(index=False))

    plt = setup_plot()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    if len(peaks):
        for c, col in zip(CATS, ("#1D9E75", "#D85A30")):
            x = peaks.loc[peaks["category"] == c, "peak_temp"]
            axes[0].hist(x, bins=np.arange(-1, 18, 2), alpha=0.6, color=col, label=f"{c}（{len(x)}）")
        axes[0].set_xlabel("最大の応答を示す温度（°C、P6）")
        axes[0].set_ylabel("遺伝子数")
        axes[0].legend()
    if len(fr):
        x = np.arange(len(fr))
        axes[1].bar(x - 0.2, fr["frac_糖化"], 0.4, color="#1D9E75", label="糖化")
        axes[1].bar(x + 0.2, fr["frac_細胞壁"], 0.4, color="#D85A30", label="細胞壁")
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(fr["comparison"], rotation=30, ha="right", fontsize=7)
        axes[1].set_ylabel("上がる遺伝子の割合")
        axes[1].legend()
    fig.suptitle("糖化と細胞壁の遺伝子群の温度応答", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "family_response.png", dpi=150)
    log(f"完了: {out}/family_peak_summary.tsv, family_fraction_up.tsv")


if __name__ == "__main__":
    main()
