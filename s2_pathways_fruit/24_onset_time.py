"""s2-24（補助）：エチレン・自然追熟の時系列で、遺伝子が動き始める時期を推定し、層（転写因子・糖化・細胞壁）ごとに並べる。

2通りで出します。
  (a) 検定による開始日 : 時点ごとの比較（DESeq2）で初めて padj<0.05 かつ |log2倍率|≥1 になった時点
  (b) 半分到達日       : 時間に沿った平均発現（VST）が、最初の値から最大変化の半分に届いた日（直線補間）
       → 採取間隔より細かい順番の目安になる（ただし外挿はしない）

対象データと「時間の軸」
  P4  : エチレン区・1-MCP区・対照区の 0, 3, 5, 7 日（処理24時間の後）。(a) はエチレン対対照
  P12 : 自然追熟 1〜13 日。(a) は各日対1日目
  P9  : エチレン区・対照区の 1, 4 日（2点だけなので (a) のみ）

使い方: python s2_pathways_fruit/24_onset_time.py
出力  : results/s2/
  onset_times.tsv          … 遺伝子×データの開始日（(a)と(b)）
  onset_focus.png          … 注目遺伝子の開始日を時間軸に並べた図
  onset_order_summary.tsv  … 層（転写因子・糖化・細胞壁・その他）× 分類（s1 の gene_classes）ごとの開始日の中央値
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import (ROOT, SIG_LFC, SIG_PADJ, gene_families, gene_labels, load_de,  # noqa: E402
                           load_matrix, load_samples, log, out_dir, strip_ver)

SERIES = {
    "P4": {"contrasts": [(0, "ethylene_d0"), (3, "ethylene_d3"), (5, "ethylene_d5"), (7, "ethylene_d7")],
           "profile_filter": ("treat", "E"), "time_offset": 1.0},   # 24時間処理の後が0日 → 処理開始からは +1日
    "P12": {"contrasts": [(3, "d3"), (5, "d5"), (7, "d7"), (9, "d9"), (11, "d11"), (13, "d13")],
            "profile_filter": None, "time_offset": 0.0},
    "P9": {"contrasts": [(1, "ethylene_1d"), (4, "ethylene_4d")], "profile_filter": None, "time_offset": 0.0,
           "no_profile": True},
    # P16（Yang 2025、20°C）：エチレン区は 1〜10 日、1-MCP 区は 1〜30 日。プロファイルは処理前（D0）も含める
    "P16_ETH": {"dataset": "P16", "contrasts": [(d, f"ethylene_d{d}") for d in (1, 2, 4, 6, 10)],
                "profile_filter": ("treat", ["none", "ETH"]), "time_offset": 0.0},
    "P16_MCP": {"dataset": "P16", "contrasts": [(d, f"mcp_time_d{d}") for d in (1, 2, 4, 6, 10, 18, 30)],
                "profile_filter": ("treat", ["none", "MCP"]), "time_offset": 0.0},
}


def onset_by_test(name: str, contrasts: list[tuple[float, str]]) -> pd.DataFrame:
    up, dn = {}, {}
    for t, c in contrasts:
        d = load_de(name, c)
        if d is None:
            continue
        sig = d["padj"].fillna(1) < SIG_PADJ
        for g in d.index[sig & (d["log2FoldChange"] >= SIG_LFC)]:
            up.setdefault(g, t)
        for g in d.index[sig & (d["log2FoldChange"] <= -SIG_LFC)]:
            dn.setdefault(g, t)
    return pd.DataFrame({"onset_up": pd.Series(up), "onset_down": pd.Series(dn)})


def half_time(times: np.ndarray, prof: np.ndarray) -> tuple[float, int]:
    """最初の値から、最大の変化（上下どちらか大きい方）の半分に届く時刻（直線補間）と向き。"""
    d = prof - prof[0]
    k = int(np.argmax(np.abs(d)))
    if abs(d[k]) < 1e-9:
        return np.nan, 0
    sgn = 1 if d[k] > 0 else -1
    target = d[k] / 2
    for i in range(1, k + 1):
        if (d[i] - target) * sgn >= 0:
            t0, t1, y0, y1 = times[i - 1], times[i], d[i - 1], d[i]
            return float(t0 + (target - y0) * (t1 - t0) / (y1 - y0)) if y1 != y0 else float(t1), sgn
    return float(times[k]), sgn


def onset_by_profile(name: str, filt, min_range: float = 1.0) -> pd.DataFrame:
    vst, smp = load_matrix(name, "vst"), load_samples(name)
    if vst is None or smp is None:
        return pd.DataFrame()
    smp = smp.loc[[s for s in vst.columns if s in smp.index]]
    if filt:
        col, val = filt
        smp = smp[smp[col].isin(val)] if isinstance(val, (list, tuple)) else smp[smp[col] == val]
    t = smp["day"].astype(float)
    prof = vst[smp.index].T.groupby(t.values).mean().T.sort_index(axis=1)
    times = prof.columns.to_numpy(dtype=float)
    rng = prof.max(axis=1) - prof.min(axis=1)
    keep = rng >= min_range                     # 変化が VST で1未満（約2倍未満）の遺伝子は対象外
    res = {}
    for g, row in prof[keep].iterrows():
        ht, sgn = half_time(times, row.to_numpy())
        res[g] = (ht, sgn)
    return pd.DataFrame(res, index=["half_time", "half_dir"]).T


def main() -> None:
    out = out_dir("s2")
    parts = []
    for name, cfg in SERIES.items():
        ds = cfg.get("dataset", name)
        a = onset_by_test(ds, cfg["contrasts"])
        b = pd.DataFrame() if cfg.get("no_profile") else onset_by_profile(ds, cfg["profile_filter"])
        if a.empty and b.empty:
            log(f"{name}: 結果なし（05_deseq2.R を先に）")
            continue
        df = a.join(b, how="outer")
        off = cfg["time_offset"]
        for c in df.columns:
            if c != "half_dir":
                df[c] = df[c] + off
        df.columns = [f"{name}_{c}" for c in df.columns]
        parts.append(df)
        log(f"{name}: 開始日を推定した遺伝子 {len(df)}")
    if not parts:
        sys.exit("時系列データの結果がありません。")
    tab = pd.concat(parts, axis=1)
    labels = gene_labels()
    tab.insert(0, "label", strip_ver(tab.index).map(labels).fillna(""))
    tab.index = strip_ver(tab.index)
    tab = tab[~tab.index.duplicated()]
    cls_p = ROOT / "results" / "s1" / "gene_classes.tsv"
    if cls_p.exists():
        cls = pd.read_csv(cls_p, sep="\t", index_col=0)["class"]
        tab.insert(1, "class", cls.reindex(tab.index))
    layer = pd.Series("その他", index=tab.index)
    fam = gene_families()
    if fam is not None:
        layer.update(fam["category"].reindex(tab.index).dropna())
    tfp = ROOT / "results" / "s3" / "tf_list.tsv"
    if tfp.exists():
        tf = pd.read_csv(tfp, sep="\t", index_col=0)
        layer[layer.index.isin(tf.index)] = "転写因子"
    else:
        log("※ results/s3/tf_list.tsv が無いので、転写因子の層は付きません（s3 のあとにもう一度実行。run_all.sh はそうする）")
    tab.insert(1, "layer", layer)
    tab.index.name = "gene"
    tab.to_csv(out / "onset_times.tsv", sep="\t")

    num = tab.select_dtypes("number").drop(columns=[c for c in tab.columns if c.endswith("half_dir")], errors="ignore")
    keys = [tab["layer"]] + ([tab["class"].fillna("なし")] if "class" in tab.columns else [])
    summ = num.groupby(keys).median().round(2)
    summ["n_genes"] = tab.groupby(keys).size()
    summ.to_csv(out / "onset_order_summary.tsv", sep="\t")

    try:
        from common.util import setup_matplotlib
        plt = setup_matplotlib()
        foc = tab[tab["label"] != ""]
        cols = [c for c in foc.columns if c.endswith(("onset_up", "half_time"))]
        if len(foc) and cols:
            fig, ax = plt.subplots(figsize=(9, 0.35 * len(foc) + 1.5))
            for j, c in enumerate(cols):
                ax.scatter(foc[c], range(len(foc)), label=c, s=30, marker="os^vD<>"[j % 7])
            ax.set_yticks(range(len(foc)))
            ax.set_yticklabels(foc["label"], fontsize=8)
            ax.set_xlabel("処理（収穫）からの日数")
            ax.legend(fontsize=7, loc="lower right")
            ax.grid(axis="x", alpha=0.3)
            fig.tight_layout()
            fig.savefig(out / "onset_focus.png", dpi=150)
    except Exception as e:  # 図が描けなくても表は残す
        log(f"図は作れませんでした: {e}")
    log(f"完了: {out}/onset_times.tsv")


if __name__ == "__main__":
    main()
