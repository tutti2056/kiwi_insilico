"""s2-21：果実の軟化・酸の減少・糖化（SSC・デンプン）の進み具合を、温度ごとに比べる（解析2、RQ2・H2 の果実の側）。

進み具合（0〜1、計画書の定義）：論文・品種ごとに
  軟化       = (初期硬度 − 硬度) / (初期硬度 − その論文・品種の最小硬度)
  酸の減少   = (初期TA − TA)   / (初期TA − 最小TA)
  SSC        = (SSC − 初期SSC) / (最大SSC − 初期SSC)
  デンプン分解 = (初期デンプン − デンプン) / (初期デンプン − 最小デンプン)
曲線   y(t) = A·(1 − exp(−(t/τ)^β))（ワイブル型。点が4未満なら β=2 に固定）
指標   t10（開始日）、t50（半分到達日）、速さ = 1/t50（A < 0.5 なら 0 = 未到達）
       t50 が最後の観測日より後（曲線を延ばして求めた値）なら t50_beyond_data に印を付ける。観測期間の長い低温の系列ほど
       こうなりやすいので、温度どうしの比較では印の付いた値を割り引いて読む
区間   残差のブートストラップで t50 と「先行」（t50 の差）の 95% 区間を出す。区間が 0 を含まないときだけ「先行」とする
温度応答 エチレンなし（1-MCP 有無は分けて）の系列で、項目ごとに「速さが最大の温度」と「20°C 付近の速さ／最大の速さ」を出す

使い方: python s2_pathways_fruit/21_fruit_progress.py [--boot 200] [--min-points 3] [--by-figure]
入力  : config/fruit_columns.yaml の file（既定 data/fruit_values.csv）
出力  : results/s2/
  fruit_series.tsv       … 系列 × 項目 の t10・t50（95%区間）・速さ
  fruit_lead.tsv         … 系列ごとの「軟化 対 SSC」などの先行（t50 の差と区間）
  fruit_temperature.tsv  … 論文・品種・項目ごとの速さが最大の温度と 20°C での相対的な速さ
  fruit_rate_vs_temp.png
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, load_config, log, out_dir, setup_plot  # noqa: E402

warnings.filterwarnings("ignore")
ITEMS = {"soft": ("firmness", -1), "TA_loss": ("TA", -1), "SSC": ("SSC", +1), "starch_loss": ("starch", -1)}
LABEL = {"soft": "軟化", "TA_loss": "酸の減少", "SSC": "SSC", "starch_loss": "デンプン分解"}
PAIRS = [("soft", "SSC"), ("soft", "starch_loss"), ("TA_loss", "SSC")]


def weib(t, A, tau, beta):
    return A * (1.0 - np.exp(-np.power(np.maximum(t, 0) / tau, beta)))


def fit_curve(t, y):
    ok = np.isfinite(y)
    t, y = t[ok], np.clip(y[ok], -0.2, 1.2)
    if len(t) < 3 or np.nanmax(y) < 0.1:
        return None
    try:
        if len(t) >= 4:
            p, _ = curve_fit(weib, t, y, p0=[min(1, max(y)), max(t) / 2, 2.0],
                             bounds=([0.1, 0.3, 0.5], [1.2, 2000, 8]), maxfev=20000)
        else:
            f2 = lambda tt, A, tau: weib(tt, A, tau, 2.0)  # noqa: E731
            p2, _ = curve_fit(f2, t, y, p0=[min(1, max(y)), max(t) / 2], bounds=([0.1, 0.3], [1.2, 2000]))
            p = np.array([p2[0], p2[1], 2.0])
        return p, t, y
    except Exception:
        return None


def t_at(p, q: float) -> float:
    A, tau, beta = p
    return float(tau * (-np.log(1 - q / A)) ** (1 / beta)) if A > q else np.inf


def boot_t50(p, t, y, n_boot, rng) -> np.ndarray:
    res = y - weib(t, *p)
    out = []
    for _ in range(n_boot):
        yb = weib(t, *p) + rng.choice(res, len(res), replace=True)
        f = fit_curve(t, yb)
        out.append(t_at(f[0], 0.5) if f else np.nan)
    return np.array(out)


def load_fruit(by_figure: bool) -> pd.DataFrame:
    fc = load_config("fruit_columns.yaml")
    f = ROOT / fc["file"]
    if not f.exists():
        sys.exit(f"{f} がありません（論文の図表から読み取った値を入れる。README 参照）")
    raw = pd.read_csv(f)
    cols = {k: v for k, v in fc["columns"].items() if v in raw.columns}
    d = raw[list(cols.values())].rename(columns={v: k for k, v in cols.items()})
    for k in ("figure", "treatment", "ethylene", "mcp", "harvest_date", "cultivar"):
        if k not in d.columns:
            d[k] = ""
    for k in ("temp", "day", "firmness", "SSC", "TA", "starch"):
        d[k] = pd.to_numeric(d[k], errors="coerce") if k in d.columns else np.nan
    noe = {str(x) for x in fc.get("no_ethylene", [])}
    nom = {str(x) for x in fc.get("no_mcp", [])}
    d["eth_free"] = d["ethylene"].astype(str).isin(noe)
    d["mcp_yes"] = ~d["mcp"].astype(str).isin(nom)
    fig = d["figure"].astype(str).str.split("/").str[0].str.rstrip("abcdABCD")
    d["group"] = d["study"].astype(str) + " " + d["cultivar"].astype(str) + ((" " + fig) if by_figure else "")
    return d


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--min-points", type=int, default=3)
    ap.add_argument("--by-figure", action="store_true", help="進み具合の「1」を図ごとに決める")
    a = ap.parse_args()
    d = load_fruit(a.by_figure)
    rng = np.random.default_rng(1)
    rows, leads = [], []
    for g, dg in d.groupby("group"):
        ext = {it: (dg[col].min() if s < 0 else dg[col].max()) for it, (col, s) in ITEMS.items()}
        for name, s in dg.groupby("treatment", dropna=False):
            s = s.sort_values("day")
            if len(s) < a.min_points:
                continue
            t = (s["day"] - s["day"].iloc[0]).to_numpy(float)
            boots = {}
            for it, (col, sign) in ITEMS.items():
                x = s[col].to_numpy(float)
                if not np.isfinite(x[0]) or np.isfinite(x).sum() < a.min_points:
                    continue
                den = (x[0] - ext[it]) if sign < 0 else (ext[it] - x[0])
                if not np.isfinite(den) or den <= 0:
                    continue
                y = ((x[0] - x) if sign < 0 else (x - x[0])) / den
                f = fit_curve(t, y)
                rec = {"group": g, "study": s["study"].iloc[0], "cultivar": s["cultivar"].iloc[0], "series": name,
                       "temp": s["temp"].iloc[0], "eth_free": bool(s["eth_free"].iloc[0]),
                       "mcp": bool(s["mcp_yes"].iloc[0]), "item": it, "n_points": int(np.isfinite(y).sum()),
                       "last_day": t.max()}
                if f is None:
                    rec.update({"t50_beyond_data": False, "t10": np.nan, "t50": np.inf if np.nanmax(y) < 0.5 else np.nan, "rate": 0.0,
                                "t50_lo": np.nan, "t50_hi": np.nan, "A": np.nan, "beta": np.nan})
                    rows.append(rec)
                    continue
                p, tt, yy = f
                t50 = t_at(p, 0.5)
                b = boot_t50(p, tt, yy, a.boot, rng) if a.boot > 0 else np.array([])
                boots[it] = b
                fin = b[np.isfinite(b)]
                rec.update({"t50_beyond_data": bool(np.isfinite(t50) and t50 > t.max()),
                            "A": round(p[0], 3), "beta": round(p[2], 2), "t10": round(t_at(p, 0.1), 1),
                            "t50": round(t50, 1) if np.isfinite(t50) else np.inf,
                            "rate": round(1 / t50, 4) if np.isfinite(t50) and t50 > 0 else 0.0,
                            "t50_lo": round(np.quantile(fin, 0.025), 1) if len(fin) > 10 else np.nan,
                            "t50_hi": round(np.quantile(fin, 0.975), 1) if len(fin) > 10 else np.nan})
                rows.append(rec)
            for x1, x2 in PAIRS:
                if x1 in boots and x2 in boots:
                    diff = boots[x1] - boots[x2]
                    diff = diff[np.isfinite(diff)]
                    if len(diff) < 20:
                        continue
                    lo, hi = np.quantile(diff, [0.025, 0.975])
                    verdict = f"{LABEL[x2]}が先行" if lo > 0 else f"{LABEL[x1]}が先行" if hi < 0 else "差ははっきりしない"
                    leads.append({"group": g, "series": name, "temp": s["temp"].iloc[0],
                                  "eth_free": bool(s["eth_free"].iloc[0]), "mcp": bool(s["mcp_yes"].iloc[0]),
                                  "pair": f"{x1}−{x2}", "t50_diff_median": round(float(np.median(diff)), 1),
                                  "lo95": round(lo, 1), "hi95": round(hi, 1), "verdict": verdict})
    out = out_dir("s2")
    ser = pd.DataFrame(rows)
    if ser.empty:
        sys.exit("当てはめられた系列がありません（列名と点数を確認）")
    ser.to_csv(out / "fruit_series.tsv", sep="\t", index=False)
    pd.DataFrame(leads).to_csv(out / "fruit_lead.tsv", sep="\t", index=False)

    tr = []
    ef = ser[ser["eth_free"] & ser["temp"].notna()]
    for (g, it, mcp), dd in ef.groupby(["group", "item", "mcp"]):
        if dd["temp"].nunique() < 3:
            continue
        m = dd.groupby("temp")["rate"].max()
        if m.max() <= 0:
            continue
        warm = m[m.index >= 18]
        # 速さが最大の温度の t50 が、観測の最後の日より後（曲線を延ばして求めた値）なら印を付ける
        pk = dd[dd["temp"] == m.idxmax()].sort_values("rate").iloc[-1]
        tr.append({"group": g, "item": it, "mcp": mcp, "n_temps": len(m), "peak_temp": float(m.idxmax()),
                   "peak_t50_beyond_data": bool(pk.get("t50_beyond_data", False)),
                   "n_t50_beyond_data": int(dd["t50_beyond_data"].fillna(False).astype(bool).sum()),
                   "max_rate": round(m.max(), 4),
                   "rate_warm_rel": round(float(warm.iloc[-1] / m.max()), 2) if len(warm) else np.nan,
                   "temps": ",".join(f"{x:g}" for x in m.index)})
    tr = pd.DataFrame(tr)
    tr.to_csv(out / "fruit_temperature.tsv", sep="\t", index=False)
    log(f"{len(ser)} 系列×項目 → {out/'fruit_series.tsv'}")
    if len(tr):
        log("速さが最大の温度（項目ごと）:\n" + tr.pivot_table(index="group", columns="item", values="peak_temp").to_string())

        plt = setup_plot()
        groups = list(dict.fromkeys(tr["group"]))
        fig, axes = plt.subplots(1, len(groups), figsize=(3.6 * len(groups), 3.4), squeeze=False)
        colors = {"soft": "#D85A30", "TA_loss": "#BA7517", "SSC": "#1D9E75", "starch_loss": "#185FA5"}
        for ax, g in zip(axes[0], groups):
            dd = ef[ef["group"] == g]
            for it, c in colors.items():
                m = dd[dd["item"] == it].groupby("temp")["rate"].max()
                if len(m):
                    ax.plot(m.index, m.values, marker="o", color=c, label=LABEL[it])
            ax.set_title(g, fontsize=9)
            ax.set_xlabel("貯蔵温度（°C）")
            ax.grid(alpha=0.3)
        axes[0][0].set_ylabel("速さ（1/t50、1/日）")
        axes[0][-1].legend(fontsize=7)
        fig.suptitle("エチレンなしの貯蔵での、項目ごとの進む速さ", fontsize=10)
        fig.tight_layout()
        fig.savefig(out / "fruit_rate_vs_temp.png", dpi=150)
    log(f"完了: {out}/fruit_series.tsv, fruit_lead.tsv, fruit_temperature.tsv")


if __name__ == "__main__":
    main()
