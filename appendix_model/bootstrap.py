"""解析7-5：推定値の不確かさ（残差のブートストラップ）。

当てはめの残差を入れ替えた「作り直したデータ」に何度も当てはめ直し（初期値は元の推定値＋乱数で選んだ点）、
T_opt（軟化の山の中心）と T_opt_a（糖化の山の中心）などの幅（95%区間）を出します。
2つの山の区間が重ならなければ、「軟化と糖化で効く温度が違う」とより強く言えます。

使い方: python appendix_model/bootstrap.py --fit results/model/fit_P25_RainbowRed_ext.json [--n 50]
出力  : results/model/bootstrap_<名前>.tsv（各回の推定値）, bootstrap_<名前>_summary.tsv（中央値と95%区間）
時間  : 1回あたり当てはめ1回分（数十秒）× n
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
import fit as F  # noqa: E402
from common.util import ROOT, log  # noqa: E402

KEYS = ["T_opt", "width", "klt", "T_opt_a", "width_a", "klt_a", "Enz0", "mcp_block", "kp", "ka", "ks", "dSSC"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--starts", type=int, default=3, help="各回の初期値の数（1回目は元の推定値から）")
    a = ap.parse_args()
    j = json.loads(Path(a.fit).read_text(encoding="utf-8"))
    series = F.load_series(j["paper"], j["cultivar"], j.get("max_day"))
    res = pd.read_csv(Path(a.fit).with_name(Path(a.fit).stem + "_residuals.tsv"), sep="\t")
    res["rF"] = res["F_obs"] - res["F_pred"]
    res["rS"] = res["SSC_obs"] - res["SSC_pred"]
    pool_F = res.loc[res["day"] > 0, "rF"].dropna().to_numpy()
    pool_S = res.loc[res["day"] > 0, "rS"].dropna().to_numpy()
    rng = np.random.default_rng(42)
    rows = []
    for b in range(a.n):
        new = []
        for s in series:
            d = res[res["series"] == s["name"]].sort_values("day")
            s2 = dict(s)
            s2["F"] = d["F_pred"].to_numpy() + np.r_[0, rng.choice(pool_F, len(d) - 1)]
            s2["S"] = d["SSC_pred"].to_numpy() + np.r_[0, rng.choice(pool_S, len(d) - 1)]
            s2["F"][0], s2["S"][0] = s["F"][0], s["S"][0]
            # 元のデータで欠けていた日は欠けたままにする（埋めるとデータ点が増え、区間が実際より狭く出る）
            s2["F"][~np.isfinite(s["F"])] = np.nan
            s2["S"][~np.isfinite(s["S"])] = np.nan
            new.append(s2)
        r = F.fit(new, base=False, starts=a.starts, seed=b, init=j["params"])
        rows.append({k: r["params"][k] for k in KEYS})
        log(f"ブートストラップ {b + 1}/{a.n}")
    t = pd.DataFrame(rows)
    name = Path(a.fit).stem
    out = ROOT / "results" / "model"
    t.to_csv(out / f"bootstrap_{name}.tsv", sep="\t", index=False)
    summ = pd.DataFrame({"median": t.median(), "q2.5": t.quantile(0.025), "q97.5": t.quantile(0.975)})
    summ.to_csv(out / f"bootstrap_{name}_summary.tsv", sep="\t")
    log("\n" + summ.loc[["T_opt", "T_opt_a", "width", "width_a"]].round(2).to_string())


if __name__ == "__main__":
    main()
