"""解析7-3：温度を切り替えるタイミングの予測（当てはめたモデルを使う）。

貯蔵温度 T1 で d 日置いたあと、追熟温度 T2 に移す（必要なら T2 に移した直後にエチレン処理）。
組み合わせを総当たりで計算し、次の指標を出します。
  days_to_eat     : 硬度が「食べ頃」（--f-eat、既定 8 N）まで下がる日
  SSC_at_eat      : そのときの SSC（%）
  storable_days   : 硬度が「出荷できる下限」（--f-ship、既定 20 N）を保つ日数（貯蔵性）
  sugar_lead      : 食べ頃の時点で、糖化の進み −軟化の進み（どちらも0〜1。正なら糖化が先行）

使い方:
  python appendix_model/scenarios.py --fit results/model/fit_P25_RainbowRed_ext.json
  python appendix_model/scenarios.py --fit ... --t2 20 --eth2 100 --eth2-days 1 --f-eat 8 --f-ship 20
出力（results/model/scenarios_<fitの名前>_T2<温度>[_eth<濃度>x<日数>d]/）:
  grid.tsv          … 全組み合わせの指標
  heatmap.png       … T1 × 切り替え日 の地図（SSC_at_eat、days_to_eat、storable_days）
  best.tsv          … 貯蔵性の条件（--min-storable 日以上）を満たす中で SSC_at_eat が高い順の上位
  example_curves.png… 上位3つと「ずっと T2」の時間変化
注意：モデルは図の読み取り値に当てはめたもので、当てはめに使った範囲（温度・日数）の外は外挿です。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from model import Params, Schedule, simulate  # noqa: E402
from common.util import ROOT, log, setup_matplotlib  # noqa: E402


def schedule(T1: float, d: float, T2: float, eth2: float, eth_days: float) -> Schedule:
    if d <= 0:
        if eth2 > 0:
            return Schedule([0.0, eth_days], [T2, T2], [eth2, 0.0], [False, False])
        return Schedule.constant(T2)
    if eth2 > 0:
        return Schedule([0.0, d, d + eth_days], [T1, T2, T2], [0.0, eth2, 0.0], [False, False, False])
    return Schedule([0.0, d], [T1, T2], [0.0, 0.0], [False, False])


def metrics(r: dict, F0: float, SSC0: float, p: Params, f_eat: float, f_ship: float) -> dict:
    t, F, S = r["t"], r["firmness"], r["SSC"]
    i_eat = np.argmax(F <= f_eat) if np.any(F <= f_eat) else None
    stor = t[np.argmax(F < f_ship)] if np.any(F < f_ship) else np.inf
    if i_eat is None:
        return {"days_to_eat": np.inf, "SSC_at_eat": np.nan, "storable_days": stor, "sugar_lead": np.nan}
    soft = (F0 - F[i_eat]) / max(F0 - p.Ffix, 1e-9)
    sug = (S[i_eat] - SSC0) / max(p.dSSC, 1e-9)
    return {"days_to_eat": float(t[i_eat]), "SSC_at_eat": float(S[i_eat]), "storable_days": float(stor),
            "sugar_lead": float(sug - soft)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True, help="fit.py が出した JSON")
    ap.add_argument("--F0", type=float, default=None, help="収穫時の硬度（省略時は当てはめたデータの値）")
    ap.add_argument("--SSC0", type=float, default=None)
    ap.add_argument("--t1", type=float, nargs="+", default=[0, 2, 4, 5, 6, 8, 10, 12, 15])
    ap.add_argument("--switch", type=float, nargs="+", default=list(range(0, 57, 7)))
    ap.add_argument("--t2", type=float, default=20.0)
    ap.add_argument("--eth2", type=float, default=0.0, help="T2 に移した直後のエチレン濃度（µL/L）")
    ap.add_argument("--eth2-days", type=float, default=1.0)
    ap.add_argument("--horizon", type=float, default=56.0, help="計算する日数（当てはめた範囲の8週を既定にする）")
    ap.add_argument("--f-eat", type=float, default=8.0)
    ap.add_argument("--f-ship", type=float, default=20.0)
    ap.add_argument("--min-storable", type=float, default=28.0)
    a = ap.parse_args()

    fit = json.loads(Path(a.fit).read_text(encoding="utf-8"))
    p = Params(**fit["params"])
    if a.F0 is None or a.SSC0 is None:
        df = pd.read_csv(ROOT / "data" / "fig_values.csv")
        d0 = df[(df["論文ID"] == fit["paper"]) & (df["品種"] == fit["cultivar"]) & (df["日数"] == 0)]
        a.F0 = a.F0 or float(d0["硬度(N)"].mean())
        a.SSC0 = a.SSC0 or float(d0["SSC(%)"].mean())
    log(f"収穫時: 硬度 {a.F0:.1f} N、SSC {a.SSC0:.1f}%")
    if a.f_eat <= p.Ffix + 1.0:
        log(f"注意：食べ頃の硬度 {a.f_eat:g} N が、モデルの最終硬度 Ffix={p.Ffix:.1f} N に近すぎます。"
            f"食べ頃にほぼ届かないので --f-eat を {p.Ffix + 2:.0f} N 以上にしてください"
            "（論文ごとに硬度の測り方が違うため）。")
    t = np.linspace(0, a.horizon, int(a.horizon * 2) + 1)
    rows = []
    for T1 in a.t1:
        for d in a.switch:
            r = simulate(p, schedule(T1, d, a.t2, a.eth2, a.eth2_days), a.F0, a.SSC0, t)
            rows.append({"T1": T1, "switch_day": d, "T2": a.t2, "eth2": a.eth2,
                         **metrics(r, a.F0, a.SSC0, p, a.f_eat, a.f_ship)})
    g = pd.DataFrame(rows)
    suffix = f"_T2{a.t2:g}" + (f"_eth{a.eth2:g}x{a.eth2_days:g}d" if a.eth2 > 0 else "")
    out = ROOT / "results" / "model" / f"scenarios_{Path(a.fit).stem}{suffix}"
    out.mkdir(parents=True, exist_ok=True)
    g.to_csv(out / "grid.tsv", sep="\t", index=False)
    ok = g[(g["storable_days"] >= a.min_storable) & np.isfinite(g["days_to_eat"])]
    best = ok.sort_values(["SSC_at_eat", "days_to_eat"], ascending=[False, True]).head(15)
    best.to_csv(out / "best.tsv", sep="\t", index=False)

    plt = setup_matplotlib()
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    for ax, col, lab in [(axes[0], "SSC_at_eat", f"食べ頃（{a.f_eat:g} N）の SSC（%）"),
                         (axes[1], "days_to_eat", "食べ頃までの日数"),
                         (axes[2], "storable_days", f"{a.f_ship:g} N 以上を保つ日数")]:
        m = g.pivot(index="T1", columns="switch_day", values=col).replace(np.inf, np.nan)
        im = ax.imshow(m.values, aspect="auto", origin="lower", cmap="viridis")
        ax.set_xticks(range(len(m.columns)))
        ax.set_xticklabels([f"{c:g}" for c in m.columns], fontsize=7)
        ax.set_yticks(range(len(m.index)))
        ax.set_yticklabels([f"{i:g}" for i in m.index], fontsize=8)
        ax.set_xlabel(f"{a.t2:g}°C に移す日")
        ax.set_ylabel("貯蔵温度 T1（°C）")
        ax.set_title(lab, fontsize=10)
        fig.colorbar(im, ax=ax)
    fig.suptitle(f"{fit['paper']} {fit['cultivar']}：貯蔵温度と切り替え日の組み合わせ"
                 + (f"（移した直後にエチレン {a.eth2:g} µL/L {a.eth2_days:g}日）" if a.eth2 > 0 else ""), fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "heatmap.png", dpi=150)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    cases = [(None, 0, "ずっと T2")] + [(r.T1, r.switch_day, f"{r.T1:g}°C で {r.switch_day:g} 日→{a.t2:g}°C")
                                       for r in best.head(3).itertuples()]
    for T1, d, lab in cases:
        r = simulate(p, schedule(T1 if T1 is not None else a.t2, d, a.t2, a.eth2, a.eth2_days), a.F0, a.SSC0, t)
        axes[0].plot(r["t"], r["firmness"], label=lab)
        axes[1].plot(r["t"], r["SSC"], label=lab)
    axes[0].axhline(a.f_eat, color="gray", ls=":", lw=1)
    axes[0].axhline(a.f_ship, color="gray", ls="--", lw=1)
    axes[0].set_ylabel("硬度（N）"); axes[1].set_ylabel("SSC（%）")
    for ax in axes:
        ax.set_xlabel("日数"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "example_curves.png", dpi=150)
    if len(best):
        b = best.iloc[0]
        log(f"候補1位: {b['T1']:g}°C で {b['switch_day']:g} 日 → {a.t2:g}°C、食べ頃 {b['days_to_eat']:.0f} 日目、"
            f"SSC {b['SSC_at_eat']:.1f}%、{a.f_ship:g} N 以上 {b['storable_days']:.0f} 日")
    else:
        log(f"貯蔵性 {a.min_storable:g} 日以上を満たす組み合わせがありません（--min-storable を下げて再実行）")
    log(f"完了: {out}")


if __name__ == "__main__":
    main()
