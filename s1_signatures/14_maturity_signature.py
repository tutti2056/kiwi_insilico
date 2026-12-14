"""s1-14：熟度シグネチャーを P6mat（Hort16A の熟度系列）で作る（解析4、RQ4 の準備）。

無処理の果実だけを使い、熟度（開花後日数）の順に並べた平均発現が一方向に変わる遺伝子を選ぶ。
  上がる : 隣り合う熟度の差がすべて −tolerance 以上で、最初と最後の差が min_change 以上
  下がる : その逆
エチレン・低温シグネチャー（ETH, LT, LT_P6）と重なる遺伝子は除く（樹上で受けた低温などが混ざるのを避ける）。

使い方: python s1_signatures/14_maturity_signature.py
出力  : results/s1/maturity_signature.tsv（gene, direction, change）
        results/s1/maturity_calibration.tsv（P6mat の各熟度の singscore。s4 で開花後日数に換算するのに使う）
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import expression, load_config, log, out_dir, read_gene_sets, singscore_inputs  # noqa: E402


def main() -> None:
    cfg = load_config("analysis.yaml")
    mc = cfg["maturity"]
    out = out_dir("s1")
    x, smp = expression(mc["dataset"])
    if x is None:
        sys.exit(f"{mc['dataset']} の発現表がありません（s0_rnaseq を先に）")
    smp = smp[smp.get(mc["treat_col"], pd.Series(mc["untreated_value"], index=smp.index)).fillna(mc["untreated_value"])
              == mc["untreated_value"]]
    smp = smp[pd.to_numeric(smp["day"], errors="coerce").notna()]
    days = pd.to_numeric(smp["day"]).astype(float)
    if days.nunique() < 3:
        sys.exit("熟度が3段階以上ありません（samplesheet の day 列を確認）")
    x = x[smp.index]
    gm = x.T.groupby(days.values).mean().T.sort_index(axis=1)
    diffs = gm.diff(axis=1).iloc[:, 1:]
    total = gm.iloc[:, -1] - gm.iloc[:, 0]
    tol = mc["tolerance"]
    up = (diffs >= -tol).all(axis=1) & (total >= mc["min_change"])
    dn = (diffs <= tol).all(axis=1) & (total <= -mc["min_change"])
    sig = pd.DataFrame({"direction": np.where(up, "up", np.where(dn, "down", "")), "change": total.round(2)})
    sig = sig[sig["direction"] != ""]
    sp = out / "signatures.tsv"
    if sp.exists():
        excl = set().union(*read_gene_sets(sp).values())
        n0 = len(sig)
        sig = sig[~sig.index.isin(excl)]
        log(f"エチレン・低温シグネチャーと重なる {n0 - len(sig)} 遺伝子を除きました")
    sig.index.name = "gene"
    sig.to_csv(out / "maturity_signature.tsv", sep="\t")
    log(f"熟度シグネチャー: 上がる {int((sig['direction'] == 'up').sum())}、下がる {int((sig['direction'] == 'down').sum())}")

    spec = importlib.util.spec_from_file_location("sc", Path(__file__).with_name("15_scores.py"))
    sc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sc)
    # 換算表は s1/15 と同じ「全研究に共通する遺伝子の log2(TPM+1)」で計算する（研究をまたいで比べるため）
    xs = singscore_inputs().get(mc["dataset"])
    xs = xs[[c for c in smp.index if c in xs.columns]] if xs is not None else x
    s = sc.singscore(xs, set(sig.index[sig["direction"] == "up"]), set(sig.index[sig["direction"] == "down"]))
    cal = pd.DataFrame({"sample": s.index, "day": days.reindex(s.index).values, "singscore": s.values})
    cal.to_csv(out / "maturity_calibration.tsv", sep="\t", index=False)
    r = np.corrcoef(cal["day"], cal["singscore"])[0, 1] if len(cal) > 2 else np.nan
    log(f"P6mat の熟度スコアと開花後日数の相関 r = {r:.2f}（シグネチャーを作ったデータなので高く出るのは当然）")
    log(f"完了: {out}/maturity_signature.tsv, maturity_calibration.tsv")


if __name__ == "__main__":
    main()
