"""s4-41：品種差は「低温への感受性」か「収穫時の熟度」か（解析4、RQ4・H4）。

(1) 収穫時の熟度：各研究の収穫時の試料の熟度スコア（singscore、s1/15）を比べる。
    P6mat の熟度系列（開花後日数）で直線を引き、「Hort16A に換算した開花後日数」の目安も出す（範囲外は外挿）。
(2) 低温応答の大きさ：品種ごとの低温の比較で、低温シグネチャーの遺伝子の倍率の平均から、全遺伝子の倍率の平均を引いた値。
    シグネチャーを作った研究で測ると大きく出るので、讃岐ゴールド（P21）は P6 で作った LT_P6 で測る（analysis.yaml）。
    95% 区間はシグネチャーの遺伝子を入れ替えるブートストラップで出す。
(3) 熟度で補正：熟度スコアと低温応答の大きさが両方ある品種が3つ以上なら、直線で補正した残りのばらつき（自由度で補正した標準偏差）と
    補正前のばらつきを比べる。比が 0.5 以上なら「熟度で補正しても品種差が残る」（H4 支持）。
    品種数が少ないので検定はせず、効果量と区間で示し、結論は「示唆」にとどめる。
(4) 果実の側：品種ごとに、収穫時の硬度・SSC・収穫日と、エチレンなし 5〜10°C での軟化の速さを並べる（s2/21 の出力）。

使い方: python s4_maturity/41_maturity_vs_cultivar.py
出力  : results/s4/maturity_harvest.tsv、lt_induction.tsv、h4_evidence.tsv、fruit_maturity.tsv、maturity_vs_induction.png
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import (RES, ROOT, dataset_info, load_config, load_de, log, out_dir, p6_lfc, rank_stat,  # noqa: E402
                           read_gene_sets, setup_plot)


def induction(stat: pd.Series, genes: set, n_boot: int, rng) -> tuple[float, float, float, int]:
    s = stat.dropna()
    g = np.array([x for x in genes if x in s.index])
    if len(g) < 5:
        return np.nan, np.nan, np.nan, len(g)
    base = s.mean()
    val = s[g].mean() - base
    b = np.array([s[rng.choice(g, len(g))].mean() - base for _ in range(n_boot)])
    return float(val), float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975)), len(g)


def main() -> None:
    cfg = load_config("analysis.yaml")
    dsc = dataset_info()
    out = out_dir("s4")
    rng = np.random.default_rng(1)
    s1 = ROOT / "results/s1"

    # (1) 収穫時の熟度
    mh = []
    sp = s1 / "scores_long.tsv"
    if sp.exists():
        sc = pd.read_csv(sp, sep="\t")
        sc = sc[(sc["signature"] == "MAT") & (sc["method"] == "singscore")]
        cal = pd.read_csv(s1 / "maturity_calibration.tsv", sep="\t") if (s1 / "maturity_calibration.tsv").exists() else None
        slope = icpt = np.nan
        if cal is not None and cal["singscore"].nunique() > 1:
            slope, icpt = np.polyfit(cal["singscore"], cal["day"], 1)
        for ds, grp in cfg["harvest_groups"].items():
            v = sc[(sc["dataset"] == ds) & (sc["group"].astype(str) == str(grp))]["score"]
            if len(v) == 0:
                continue
            cv = dsc.get(ds, {}).get("cultivar", "")
            est = icpt + slope * v.mean() if np.isfinite(slope) else np.nan
            inside = cal is not None and cal["day"].min() <= est <= cal["day"].max()
            mh.append({"dataset": ds, "cultivar": cv, "harvest_group": grp, "n_samples": len(v),
                       "maturity_singscore": round(v.mean(), 4), "sd": round(v.std(ddof=1), 4) if len(v) > 1 else np.nan,
                       "Hort16A_DAFB_equiv": round(est, 0) if np.isfinite(est) else np.nan,
                       "within_calibration": bool(inside)})
    mh = pd.DataFrame(mh)
    mh.to_csv(out / "maturity_harvest.tsv", sep="\t", index=False)
    if len(mh):
        log("収穫時の熟度:\n" + mh.to_string(index=False))

    # (2) 低温応答の大きさ
    sets = read_gene_sets(s1 / "signatures.tsv") if (s1 / "signatures.tsv").exists() else {}
    entries = list(cfg.get("lowtemp_induction", []))
    tc = RES / "table_contrasts.tsv"
    if tc.exists():
        for _, r in pd.read_csv(tc, sep="\t").iterrows():
            if r["axis"] == "lowtemp":
                entries.append({"cultivar": r["cultivar"], "dataset": r["dataset"], "contrast": r["contrast"],
                                "signature": "LT"})
    li = []
    for e in entries:
        if e["contrast"] == "auto_cool_mean":
            m = p6_lfc(e["dataset"], cfg["thresholds"]["min_tpm"])
            cool = [t for t in cfg["h1"]["cool_temps"] if m is not None and t in m.columns]
            stat = m[cool].mean(axis=1) if cool else None
        else:
            d = load_de(e["dataset"], e["contrast"])
            stat = rank_stat(d) if d is not None else None
        genes = sets.get(e["signature"], set())
        if stat is None or not genes:
            continue
        v, lo, hi, n = induction(stat, genes, 2000, rng)
        li.append({**e, "n_genes": n, "induction": round(v, 3), "lo95": round(lo, 3), "hi95": round(hi, 3)})
    li = pd.DataFrame(li)
    li.to_csv(out / "lt_induction.tsv", sep="\t", index=False)
    if len(li):
        log("低温応答の大きさ:\n" + li.to_string(index=False))

    # (3) 熟度で補正
    ev = {"n_cultivars_with_both": 0, "sd_before": np.nan, "sd_after": np.nan, "ratio_after_before": np.nan,
          "H4": "判定できない"}
    if len(li) and len(mh):
        mm = mh.groupby("cultivar")["maturity_singscore"].mean()
        both = li.groupby("cultivar")["induction"].mean().to_frame().join(mm, how="inner").dropna()
        ev["n_cultivars_with_both"] = len(both)
        ev["cultivars"] = ",".join(both.index)
        if len(both) >= 3:
            y, x = both["induction"].to_numpy(), both["maturity_singscore"].to_numpy()
            b1, b0 = np.polyfit(x, y, 1)
            res = y - (b0 + b1 * x)
            sd0 = np.sqrt(np.sum((y - y.mean()) ** 2) / (len(y) - 1))
            sd1 = np.sqrt(np.sum(res ** 2) / (len(y) - 2))
            ev.update({"sd_before": round(sd0, 3), "sd_after": round(sd1, 3), "slope": round(b1, 3),
                       "ratio_after_before": round(sd1 / sd0, 2) if sd0 > 0 else np.nan})
            ev["H4"] = "支持（示唆）" if sd0 > 0 and sd1 / sd0 >= 0.5 else "支持されない（示唆）"
        else:
            ev["note"] = "熟度と低温応答の両方が分かる品種が3つ未満（P20 の生データがあれば増える）"
    pd.DataFrame([ev]).to_csv(out / "h4_evidence.tsv", sep="\t", index=False)
    log(f"H4: {ev['H4']}（両方が分かる品種 {ev['n_cultivars_with_both']}）")

    # (4) 果実の側
    fs = ROOT / "results/s2/fruit_series.tsv"
    if fs.exists():
        f = pd.read_csv(fs, sep="\t")
        f = f[(f["item"] == "soft") & f["eth_free"] & f["temp"].between(4, 11)]
        fm = f.groupby(["study", "cultivar"]).agg(lowtemp_soft_rate=("rate", "max"),
                                                  temps=("temp", lambda x: ",".join(f"{v:g}" for v in sorted(set(x)))))
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s2_pathways_fruit"))
        import importlib.util
        spec = importlib.util.spec_from_file_location("fp", ROOT / "s2_pathways_fruit/21_fruit_progress.py")
        fp = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(fp)
        raw = fp.load_fruit(False)
        d0 = raw[raw["day"] == raw.groupby(["study", "cultivar"])["day"].transform("min")]
        init = d0.groupby(["study", "cultivar"]).agg(F0=("firmness", "mean"), SSC0=("SSC", "mean"),
                                                     harvest_date=("harvest_date", "first"))
        fm.join(init, how="left").round(3).to_csv(out / "fruit_maturity.tsv", sep="\t")

    if len(li) and len(mh):
        plt = setup_plot()
        both = li.groupby("cultivar")[["induction", "lo95", "hi95"]].mean().join(
            mh.groupby("cultivar")["maturity_singscore"].mean(), how="left")
        fig, ax = plt.subplots(figsize=(5.5, 4))
        for cv, r in both.iterrows():
            x = r["maturity_singscore"] if np.isfinite(r["maturity_singscore"]) else np.nan
            if np.isfinite(x):
                ax.errorbar(x, r["induction"], yerr=[[r["induction"] - r["lo95"]], [r["hi95"] - r["induction"]]],
                            fmt="o", color="#185FA5", capsize=3)
                ax.annotate(cv, (x, r["induction"]), textcoords="offset points", xytext=(5, 5), fontsize=8)
        ax.set_xlabel("収穫時の熟度スコア（singscore）")
        ax.set_ylabel("低温応答の大きさ（倍率の差）")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(out / "maturity_vs_induction.png", dpi=150)
    log(f"完了: {out}/")


if __name__ == "__main__":
    main()
