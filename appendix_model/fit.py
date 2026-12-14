"""解析7-2：モデルを論文の図から読み取った値（data/fig_values.csv）に当てはめる。

使い方:
  python appendix_model/fit.py --paper P25 --cultivar "Rainbow Red"          # 拡張モデル（低温の山あり）
  python appendix_model/fit.py --paper P25 --cultivar "Rainbow Red" --base   # P29 そのまま（比較用）
  python appendix_model/fit.py --paper P25 --cultivar Hayward --starts 8
オプション:
  --paper, --cultivar : 使うデータ（同じ論文・品種の全温度・1-MCP区をまとめて当てはめる）
  --base              : 低温活性化の項を 0 に固定（P29 の元の形）
  --starts N          : 初期値を変えて N 回当てはめ、一番よいものを採る（局所解よけ。既定 4）
  --max-day D         : D 日以降のデータを使わない（腐敗で途切れたデータなどに）
出力（results/model/）:
  fit_<paper>_<品種>_<ext|base>.json … 推定値、決定係数、AIC、使ったデータ点数
  fit_<paper>_<品種>_<ext|base>.png  … 観測値（点）とモデル（線）
  fit_<...>_residuals.tsv           … 点ごとの観測値・予測値

拡張モデルと元のモデルの AICc（小さな標本用に補正した AIC）を比べると、「5〜10°Cの山」をモデルに入れる必要があるかを
数字で示せます（AICc が 2 以上小さい方を支持、10 以上なら強く支持）。拡張モデルは推定するパラメータが 6 個多く、
データ点が数十だと補正前の AIC では拡張モデルが有利に出すぎる（n=60 で補正の差は約 8）。
エチレン処理の系列は処理の濃度・時間が表に無いので使わない（プロピレンは連続処理として目安の濃度で入れる）。
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from model import Params, Schedule, simulate  # noqa: E402
from common.util import ROOT, log  # noqa: E402

# 推定するパラメータ: 名前 → (初期値, 下限, 上限, 対数で動かすか)
FREE_EXT = {
    "Enz0": (5.0, 0.01, 100.0, True),
    "kp": (0.00092, 1e-5, 0.05, True),
    "ka": (0.0079, 1e-5, 0.5, True),
    "Ffix": (2.0, 0.1, 15.0, False),
    "klt": (0.005, 1e-6, 1.0, True),
    "T_opt": (8.0, 2.0, 16.0, False),
    "width": (4.0, 1.0, 12.0, False),
    "mcp_block": (0.8, 0.0, 1.0, False),
    "Amy0": (5.0, 0.01, 100.0, True),
    "kb_a": (0.0005, 1e-7, 0.1, True),
    "ka_a": (0.005, 1e-6, 0.5, True),
    "klt_a": (0.005, 1e-6, 1.0, True),
    "T_opt_a": (8.0, 2.0, 16.0, False),
    "width_a": (4.0, 1.0, 12.0, False),
    "ks": (0.002, 1e-6, 1.0, True),
    "dSSC": (8.0, 1.0, 16.0, False),
}
BASE_FIXED_ZERO = ["klt", "T_opt", "width", "klt_a", "T_opt_a", "width_a"]


def _no_values(key: str) -> set[str]:
    """config/fruit_columns.yaml の「処理なし」とみなす値（s2/21 と同じ読み方にそろえる）。"""
    try:
        from common.util import load_config
        return {str(x) for x in load_config("fruit_columns.yaml").get(key, [])} | {"nan", ""}
    except Exception:
        return {"なし", "none", "", "-", "nan"}


NO_MCP, NO_ETH = _no_values("no_mcp"), _no_values("no_ethylene")


def load_series(paper: str, cultivar: str, max_day: float | None) -> list[dict]:
    df = pd.read_csv(ROOT / "data" / "fig_values.csv")
    df = df[(df["論文ID"] == paper) & (df["品種"] == cultivar)]
    df = df[pd.to_numeric(df["温度(°C)"], errors="coerce").notna()]
    if df.empty:
        sys.exit(f"{paper} / {cultivar} のデータがありません。data/fig_values.csv の 論文ID・品種 を確認してください。")
    out = []
    for name, d in df.groupby("処理名", sort=False):
        d = d.sort_values("日数")
        if max_day is not None:
            d = d[d["日数"] <= max_day]
        if len(d) < 2 or pd.isna(d["硬度(N)"].iloc[0]) or pd.isna(pd.to_numeric(d["SSC(%)"], errors="coerce").iloc[0]):
            # 0日目の硬度か SSC が無いと初期値が決まらない（SSC が NaN のままだと SSC が黙って当てはめから外れる）
            log(f"  系列 {name}: 0日目の硬度か SSC が無いので使いません")
            continue
        eth_txt = str(d["エチレン"].iloc[0])
        eth = 0.0
        if "プロピレン" in eth_txt:
            eth = 50.0   # プロピレン 5000 µL/L はエチレン換算で約 1/100 の効力とされる → 目安の値
        elif eth_txt not in NO_ETH:
            # エチレン処理の系列は濃度と処理時間（多くは 24 時間だけ）が表に無く、ずっと 0 として扱うと誤るので使わない
            log(f"  系列 {name}: エチレン「{eth_txt}」の処理条件が分からないので使いません")
            continue
        mcp = str(d["1-MCP"].iloc[0]) not in NO_MCP
        out.append({
            "name": name, "T": float(d["温度(°C)"].iloc[0]), "eth": eth, "mcp": mcp,
            "t": d["日数"].to_numpy(float),
            "F": pd.to_numeric(d["硬度(N)"], errors="coerce").to_numpy(float),
            "S": pd.to_numeric(d["SSC(%)"], errors="coerce").to_numpy(float),
        })
    return out


def make_params(x: np.ndarray, names: list[str], spec: dict, fixed: dict) -> Params:
    p = Params()
    for v, n in zip(x, names):
        setattr(p, n, float(np.exp(v)) if spec[n][3] else float(v))
    for n, v in fixed.items():
        setattr(p, n, v)
    return p


def residuals(x, names, spec, fixed, series, wF, wS):
    p = make_params(x, names, spec, fixed)
    res = []
    for s in series:
        try:
            r = simulate(p, Schedule.constant(s["T"], s["eth"], s["mcp"]), s["F"][0], s["S"][0], s["t"])
        except Exception:
            res.append(np.full(2 * len(s["t"]), 10.0))
            continue
        fm, sm = np.interp(s["t"], r["t"], r["firmness"]), np.interp(s["t"], r["t"], r["SSC"])
        rf = (fm - s["F"]) / wF
        rs = (sm - s["S"]) / wS
        res.append(np.nan_to_num(np.concatenate([rf[1:], rs[1:]]), nan=0.0))   # 0日目は初期値なので除く
    return np.concatenate(res)


def fit(series: list[dict], base: bool, starts: int, seed: int = 1, init: dict | None = None) -> dict:
    """init に推定値の dict（前回の当てはめ結果など）を渡すと、それを1回目の初期値にする。"""
    spec = dict(FREE_EXT)
    fixed = {}
    if base:
        for n in BASE_FIXED_ZERO:
            spec.pop(n)
        fixed = {"klt": 0.0, "klt_a": 0.0}
    names = list(spec)
    to_x = lambda n, v: np.log(v) if spec[n][3] else v  # noqa: E731
    lo = np.array([to_x(n, spec[n][1]) for n in names])
    hi = np.array([to_x(n, spec[n][2]) for n in names])
    start = {n: (init.get(n, spec[n][0]) if init else spec[n][0]) for n in names}
    x0 = np.clip(np.array([to_x(n, max(start[n], 1e-12) if spec[n][3] else start[n]) for n in names]),
                 lo + 1e-9 * (hi - lo), hi - 1e-9 * (hi - lo))
    allF = np.concatenate([s["F"] for s in series])
    allS = np.concatenate([s["S"] for s in series])
    wF = np.nanmax(allF) - np.nanmin(allF)          # 硬度と SSC を同じ重みにするため、それぞれの幅で割る
    wS = np.nanmax(allS) - np.nanmin(allS)
    rng = np.random.default_rng(seed)
    best = None
    for k in range(starts):
        xs = x0 if k == 0 else lo + (hi - lo) * rng.uniform(0.15, 0.85, len(names))
        r = least_squares(residuals, xs, bounds=(lo, hi), args=(names, spec, fixed, series, wF, wS),
                          max_nfev=300, x_scale="jac")
        log(f"  試行 {k + 1}/{starts}: 残差平方和 {2 * r.cost:.4f}")
        if best is None or r.cost < best.cost:
            best = r
    p = make_params(best.x, names, spec, fixed)
    # 欠けている観測値は残差 0 として当てはめに入れているので、データ数には数えない
    # （数えると n が水増しされ、ΔAIC が実際より大きく出る）
    n = int(sum(np.isfinite(s["F"][1:]).sum() + np.isfinite(s["S"][1:]).sum() for s in series))
    rss = float(np.sum(best.fun ** 2))
    k = len(names)
    aic = n * np.log(rss / n) + 2 * k
    # データ点が少ないとき（n / k が 40 未満）は AIC が複雑なモデルを選びすぎるので、小さな標本の補正をした AICc も出す
    aicc = aic + 2 * k * (k + 1) / (n - k - 1) if n - k - 1 > 0 else np.inf
    # 決定係数（硬度・SSC 別）
    obsF, preF, obsS, preS = [], [], [], []
    for s in series:
        r = simulate(p, Schedule.constant(s["T"], s["eth"], s["mcp"]), s["F"][0], s["S"][0], s["t"])
        obsF += list(s["F"][1:]); preF += list(np.interp(s["t"], r["t"], r["firmness"])[1:])
        obsS += list(s["S"][1:]); preS += list(np.interp(s["t"], r["t"], r["SSC"])[1:])
    r2 = lambda o, q: float(1 - np.nansum((np.array(o) - np.array(q)) ** 2) / np.nansum((np.array(o) - np.nanmean(o)) ** 2))  # noqa: E731
    return {"params": p.as_dict(), "free": names, "n_points": int(n), "n_params": k, "rss": rss, "AIC": float(aic),
            "AICc": float(aicc),
            "R2_firmness": r2(obsF, preF), "R2_SSC": r2(obsS, preS), "model": "base" if base else "extended"}


def plot(series, p: Params, title: str, dest: Path) -> pd.DataFrame:
    from common.util import setup_matplotlib
    plt = setup_matplotlib()
    temps = sorted({s["T"] for s in series})
    cmap = plt.get_cmap("coolwarm")
    color = {T: cmap((T - min(temps)) / max(1, max(temps) - min(temps))) for T in temps}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    rows = []
    for s in series:
        tt = np.linspace(0, s["t"].max(), 120)
        r = simulate(p, Schedule.constant(s["T"], s["eth"], s["mcp"]), s["F"][0], s["S"][0], tt)
        ls = "--" if s["mcp"] else "-"
        mk = "o" if not s["mcp"] else "s"
        for ax, key, obs in [(axes[0], "firmness", s["F"]), (axes[1], "SSC", s["S"])]:
            ax.plot(r["t"], r[key], ls, color=color[s["T"]], lw=1.6)
            ax.scatter(s["t"], obs, marker=mk, color=color[s["T"]], s=22,
                       facecolors="none" if s["mcp"] else color[s["T"]])
        rp = simulate(p, Schedule.constant(s["T"], s["eth"], s["mcp"]), s["F"][0], s["S"][0], s["t"])
        for i, t in enumerate(s["t"]):
            rows.append({"series": s["name"], "T": s["T"], "mcp": s["mcp"], "day": t,
                         "F_obs": s["F"][i], "F_pred": round(float(np.interp(t, rp["t"], rp["firmness"])), 2),
                         "SSC_obs": s["S"][i], "SSC_pred": round(float(np.interp(t, rp["t"], rp["SSC"])), 2)})
    axes[0].set_ylabel("硬度（N）"); axes[1].set_ylabel("SSC（%）")
    for ax in axes:
        ax.set_xlabel("日数"); ax.grid(alpha=0.3)
    handles = [plt.Line2D([], [], color=color[T], lw=2, label=f"{T:g}°C") for T in temps]
    handles += [plt.Line2D([], [], color="gray", ls="--", label="1-MCP")]
    axes[1].legend(handles=handles, fontsize=8)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(dest, dpi=150)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", default="P25")
    ap.add_argument("--cultivar", default="Rainbow Red")
    ap.add_argument("--base", action="store_true")
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--max-day", type=float, default=None)
    a = ap.parse_args()
    series = load_series(a.paper, a.cultivar, a.max_day)
    log(f"{a.paper} {a.cultivar}: {len(series)} 系列（{', '.join(s['name'] for s in series)}）")
    res = fit(series, a.base, a.starts)
    tag = f"{a.paper}_{a.cultivar.replace(' ', '')}_{'base' if a.base else 'ext'}"
    out = ROOT / "results" / "model"
    out.mkdir(parents=True, exist_ok=True)
    res.update({"paper": a.paper, "cultivar": a.cultivar, "max_day": a.max_day})
    (out / f"fit_{tag}.json").write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    p = Params(**res["params"])
    title = (f"{a.paper} {a.cultivar}（{'P29のまま' if a.base else '低温の山＋糖化を追加'}） "
             f"R²硬度={res['R2_firmness']:.2f} R²SSC={res['R2_SSC']:.2f} AIC={res['AIC']:.1f}")
    plot(series, p, title, out / f"fit_{tag}.png").to_csv(out / f"fit_{tag}_residuals.tsv", sep="\t", index=False)
    log(f"R²（硬度）={res['R2_firmness']:.3f}, R²（SSC）={res['R2_SSC']:.3f}, AIC={res['AIC']:.1f}")
    if not a.base:
        pp = res["params"]
        log(f"低温の山（軟化）: 中心 {pp['T_opt']:.1f}°C 幅 {pp['width']:.1f}、"
            f"（糖化）: 中心 {pp['T_opt_a']:.1f}°C 幅 {pp['width_a']:.1f}")
    log(f"完了: {out}/fit_{tag}.json, .png")


if __name__ == "__main__":
    main()
