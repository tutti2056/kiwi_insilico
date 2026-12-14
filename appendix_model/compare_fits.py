"""解析7-4：当てはめ結果をまとめて比べる（元のモデル 対 拡張モデル、品種どうし）。

使い方: python appendix_model/compare_fits.py
出力  : results/model/fit_summary.tsv
  ΔAICc = AICc(元のモデル) − AICc(拡張モデル)。2以上で拡張モデルを支持、10以上で強く支持。
  拡張モデルはパラメータが多く、データ点が少ないと補正前の ΔAIC は拡張モデルに有利に出すぎるので、判断は ΔAICc で行う。
  T_opt（軟化の低温の山の中心）と T_opt_a（糖化の山の中心）が離れていれば、
  「温度で軟化と糖化を切り離せる」ことを示す手がかりになる（推定の幅は bootstrap.py で確認）。
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import ROOT, log  # noqa: E402


def main() -> None:
    d = ROOT / "results" / "model"
    fits = {}
    for p in sorted(d.glob("fit_*.json")):
        j = json.loads(p.read_text(encoding="utf-8"))
        fits[(j["paper"], j["cultivar"], j["model"])] = j
    rows = []
    for (paper, cv, model), j in fits.items():
        if model != "extended":
            continue
        b = fits.get((paper, cv, "base"))
        pp = j["params"]
        rows.append({"paper": paper, "cultivar": cv, "n_points": j["n_points"],
                     "R2_firm_ext": round(j["R2_firmness"], 3), "R2_SSC_ext": round(j["R2_SSC"], 3),
                     "R2_firm_base": round(b["R2_firmness"], 3) if b else None,
                     "R2_SSC_base": round(b["R2_SSC"], 3) if b else None,
                     "dAIC(base-ext)": round(b["AIC"] - j["AIC"], 1) if b else None,
                     "dAICc(base-ext)": round(b["AICc"] - j["AICc"], 1) if b and "AICc" in b and "AICc" in j else None,
                     "T_opt_soft": round(pp["T_opt"], 1), "width_soft": round(pp["width"], 1),
                     "T_opt_sugar": round(pp["T_opt_a"], 1), "width_sugar": round(pp["width_a"], 1),
                     "klt_soft": pp["klt"], "klt_sugar": pp["klt_a"], "Enz0": round(pp["Enz0"], 2),
                     "mcp_block": round(pp["mcp_block"], 2), "Ffix": round(pp["Ffix"], 2), "dSSC": round(pp["dSSC"], 2)})
    if not rows:
        sys.exit("fit_*.json がありません（fit.py を先に）")
    t = pd.DataFrame(rows)
    t.to_csv(d / "fit_summary.tsv", sep="\t", index=False)
    log("\n" + t[["cultivar", "R2_firm_ext", "R2_SSC_ext", "R2_firm_base", "R2_SSC_base", "dAIC(base-ext)", "dAICc(base-ext)",
                  "T_opt_soft", "T_opt_sugar"]].to_string(index=False))


if __name__ == "__main__":
    main()
