"""s1-15：全試料の経路スコアを計算する（解析1・2・4 の土台）。

2種類のスコアを出す。
  z_mean / z_median : 研究の中で遺伝子ごとに標準化した発現（VST）の平均・中央値。研究内の比較用
  singscore         : 1試料の中の順位だけで決まるスコア（Foroutan 2018 の考え方）。
                      他の試料や研究に左右されないので、研究をまたいだ比較（熟度）に使う。
                      ただし順位を付ける遺伝子の集まりをそろえないと水準がずれるので、全研究に共通する遺伝子の
                      log2(TPM+1) で計算する（common.rnaseq.singscore_inputs）。
                      値は −0.5〜0.5（下がる遺伝子の集合もあれば −1〜1）
シグネチャー: ETH、LT、LT_P6（s1/11）、MAT（s1/14 の熟度。上がる・下がるの両方）

使い方: python s1_signatures/15_scores.py
出力  : results/s1/scores_long.tsv（dataset, sample, group, treat, day, temp, signature, method, score）
        results/s1/scores_<データ名>.png
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import (dataset_info, expression, load_config, log, out_dir, read_gene_sets, setup_plot,  # noqa: E402
                           singscore_inputs, within_z)


def singscore(x: pd.DataFrame, up: set, down: set | None = None) -> pd.Series:
    """各試料（列）について、up の遺伝子が上位にあるほど高いスコア。"""
    r = x.rank(axis=0, method="average")
    n_all = len(x)

    def part(genes: set, rr: pd.DataFrame) -> pd.Series | None:
        g = [i for i in genes if i in rr.index]
        n = len(g)
        if n < 3:
            return None
        lo, hi = (n + 1) / 2, n_all - (n - 1) / 2
        return (rr.loc[g].mean(axis=0) - lo) / (hi - lo) - 0.5

    s_up = part(up, r)
    s_dn = part(down or set(), n_all + 1 - r)
    if s_up is None and s_dn is None:
        return pd.Series(np.nan, index=x.columns)
    return (s_up if s_up is not None else 0) + (s_dn if s_dn is not None else 0)


def main() -> None:
    cfg = load_config("analysis.yaml")
    ds = dataset_info()
    out = out_dir("s1")
    sets = read_gene_sets(out / "signatures.tsv") if (out / "signatures.tsv").exists() else {}
    mat = {}
    mp = out / "maturity_signature.tsv"
    if mp.exists():
        m = pd.read_csv(mp, sep="\t", index_col=0)
        mat = {"up": set(m.index[m["direction"] == "up"]), "down": set(m.index[m["direction"] == "down"])}
    if not sets and not mat:
        sys.exit("シグネチャーがありません（11・14 を先に）")
    rows = []
    ssin = singscore_inputs()
    for name in ds:
        x, smp = expression(name)
        if x is None:
            continue
        x = x[(x.max(axis=1) > x.min(axis=1))]
        xs = ssin.get(name)
        xs = xs[[c for c in x.columns if c in xs.columns]] if xs is not None else x
        z = within_z(x)
        meta = smp.reindex(x.columns)
        for sname, genes in list(sets.items()) + ([("MAT", None)] if mat else []):
            if sname == "MAT":
                ss = singscore(xs, mat["up"], mat["down"])
                zu = z.reindex([g for g in mat["up"] if g in z.index]).mean()
                zd = z.reindex([g for g in mat["down"] if g in z.index]).mean()
                # 片方の集合が空でも NaN にならないように（空の側は 0 として扱う）
                zz = zu.fillna(0) - zd.fillna(0) if not (zu.isna().all() and zd.isna().all()) else zu
                zm = zz
            else:
                g = [i for i in genes if i in z.index]
                if len(g) < 3:
                    continue
                ss = singscore(xs, set(g))
                zz, zm = z.loc[g].mean(), z.loc[g].median()
            for method, v in (("z_mean", zz), ("z_median", zm), ("singscore", ss)):
                for smp_id, val in v.items():
                    r = meta.loc[smp_id]
                    rows.append({"dataset": name, "sample": smp_id, "group": r.get("group", ""),
                                 "treat": r.get("treat", ""), "day": r.get("day", ""), "temp": r.get("temp", ""),
                                 "signature": sname, "method": method, "score": round(float(val), 4)})
        log(f"{name}: {x.shape[1]} 試料のスコアを計算しました")
    t = pd.DataFrame(rows)
    t.to_csv(out / "scores_long.tsv", sep="\t", index=False)

    plt = setup_plot()
    for name, d in t[t["method"] == "z_mean"].groupby("dataset"):
        sigs = list(dict.fromkeys(d["signature"]))
        fig, axes = plt.subplots(1, len(sigs), figsize=(3.2 * len(sigs), 3.2), squeeze=False)
        for ax, s in zip(axes[0], sigs):
            dd = d[d["signature"] == s]
            order = list(dict.fromkeys(dd.sort_values(["day", "group"])["group"]))
            for i, g in enumerate(order):
                v = dd[dd["group"] == g]["score"]
                ax.scatter([i] * len(v), v, s=14, color="#185FA5")
                ax.plot([i - 0.25, i + 0.25], [v.mean()] * 2, color="#0C447C")
            ax.set_xticks(range(len(order)))
            ax.set_xticklabels(order, rotation=60, ha="right", fontsize=7)
            ax.set_title(f"{name} {s}", fontsize=9)
            ax.axhline(0, color="gray", lw=0.6)
        axes[0][0].set_ylabel("スコア（研究内で標準化した発現の平均）", fontsize=8)
        fig.tight_layout()
        fig.savefig(out / f"scores_{name}.png", dpi=130)
        plt.close(fig)
    log(f"完了: {out}/scores_long.tsv")


if __name__ == "__main__":
    main()
