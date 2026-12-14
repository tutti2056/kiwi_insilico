"""s3-32：転写因子と、糖化・細胞壁の遺伝子の共発現を、研究をまたいで一貫するものだけ残す（解析3、RQ3）。

研究ごとにスピアマン相関を計算し、min_studies 以上の論文で同じ向きに |r| ≥ r_min になり、
逆向きに強く相関する論文が無い組だけを残す（合意）。同じ論文の複数のデータ（P20 の金棠と紅陽など）は
同じ研究室・同じ設計で独立ではないので、1つとして数える（analysis.yaml の paper_of）。研究の試料数（8〜21）が少ないため、
回帰や相互情報量によるネットワーク推定ではなく、研究をまたいだ再現で偽の関係を減らす。
試料の並びを研究ごとにランダムに入れ替えて同じ手順を繰り返し、偶然に残る組の数（偽発見の目安）を見積もる。

対象  : 転写因子（s3/31）× 糖化・細胞壁の遺伝子（s0_names の gene_families）と陽性対照の標的
使い方: python s3_regulators/32_consensus_coexpr.py
出力  : results/s3/coexpr_pairs.tsv（tf, target, r_<研究>…, n_pos, n_neg, sign, r_mean）
        results/s3/coexpr_null.tsv（並べ替えで残った組の数と、偽発見の割合の目安）
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, expression, gene_families, load_config, log, out_dir, positive_control_targets  # noqa: E402


def zrank(x: pd.DataFrame) -> pd.DataFrame:
    r = x.rank(axis=1)
    r = r.sub(r.mean(axis=1), axis=0)
    sd = r.std(axis=1, ddof=1).replace(0, np.nan)
    return r.div(sd, axis=0)


def corr_block(tf: pd.DataFrame, tg: pd.DataFrame) -> pd.DataFrame:
    n = tf.shape[1]
    return pd.DataFrame(tf.to_numpy() @ tg.to_numpy().T / (n - 1), index=tf.index, columns=tg.index)


def consensus(mats: dict[str, pd.DataFrame], r_min: float, k: int, paper_of: dict | None = None) -> pd.DataFrame:
    """論文ごとに「どれかのデータで |r| ≥ r_min」を数え、k 論文以上で同じ向き・逆向きの論文なし、の組を残す。"""
    paper_of = paper_of or {}
    names = list(mats)
    st = np.stack([mats[n].to_numpy() for n in names])           # データ × TF × 標的
    papers = list(dict.fromkeys(paper_of.get(n, n) for n in names))
    p_pos = np.stack([np.nansum(st[[i for i, n in enumerate(names) if paper_of.get(n, n) == p]] >= r_min, axis=0) > 0
                      for p in papers])
    p_neg = np.stack([np.nansum(st[[i for i, n in enumerate(names) if paper_of.get(n, n) == p]] <= -r_min, axis=0) > 0
                      for p in papers])
    pos = (p_pos & ~p_neg).sum(axis=0)
    neg = (p_neg & ~p_pos).sum(axis=0)
    conflict = (p_pos & p_neg).sum(axis=0)
    keep = (((pos >= k) & (neg == 0)) | ((neg >= k) & (pos == 0))) & (conflict == 0)
    i, j = np.where(keep)
    any_m = mats[names[0]]
    out = pd.DataFrame({"tf": any_m.index[i], "target": any_m.columns[j]})
    for n in names:
        out[f"r_{n}"] = np.round(mats[n].to_numpy()[i, j], 3)
    out["n_pos"], out["n_neg"] = pos[i, j], neg[i, j]
    out["sign"] = np.where(out["n_pos"] > 0, "+", "−")
    z = np.arctanh(np.clip(st[:, i, j], -0.999, 0.999))
    out["r_mean"] = np.round(np.tanh(np.nanmean(z, axis=0)), 3)
    return out


def main() -> None:
    cfg = load_config("analysis.yaml")
    cc = cfg["coexpression"]
    out = out_dir("s3")
    tfp = out / "tf_list.tsv"
    if not tfp.exists():
        sys.exit("results/s3/tf_list.tsv がありません（31 を先に）")
    tfs = set(pd.read_csv(tfp, sep="\t")["gene"])
    fam = gene_families()
    targets = set(fam.index) if fam is not None else set()
    targets |= positive_control_targets(cfg)
    targets -= tfs
    mats, used = {}, []
    data = {}
    for s in cc["datasets"]:
        x, _ = expression(s)
        if x is None or x.shape[1] < 6:
            continue
        x = x[x.std(axis=1) > 0]
        a, b = x.reindex([g for g in tfs if g in x.index]), x.reindex([g for g in targets if g in x.index])
        if len(a) == 0 or len(b) == 0:
            continue
        data[s] = (zrank(a), zrank(b))
        used.append(s)
    n_papers = len({(cc.get("paper_of") or {}).get(s, s) for s in used})
    if n_papers < cc["min_studies"]:
        sys.exit(f"共発現に使える論文が {n_papers} しかありません（{cc['min_studies']} 以上必要）")
    tf_all = sorted(set().union(*[d[0].index for d in data.values()]))
    tg_all = sorted(set().union(*[d[1].index for d in data.values()]))
    for s, (a, b) in data.items():
        mats[s] = corr_block(a, b).reindex(index=tf_all, columns=tg_all)
        log(f"{s}: {a.shape[1]} 試料、転写因子 {len(a)} × 標的 {len(b)}")
    res = consensus(mats, cc["r_min"], cc["min_studies"], cc.get("paper_of"))
    rng = np.random.default_rng(1)
    null = []
    for _ in range(cc["permutations"]):
        pm_ = {}
        for s, (a, b) in data.items():
            perm = rng.permutation(b.shape[1])
            bb = pd.DataFrame(b.to_numpy()[:, perm], index=b.index, columns=b.columns)
            pm_[s] = corr_block(a, bb).reindex(index=tf_all, columns=tg_all)
        null.append(len(consensus(pm_, cc["r_min"], cc["min_studies"], cc.get("paper_of"))))
    fdr = float(np.mean(null)) / max(1, len(res))
    pd.DataFrame({"observed": [len(res)], "null_mean": [np.mean(null)], "null_max": [np.max(null)],
                  "fdr_estimate": [round(fdr, 3)], "datasets": [",".join(used)]}).to_csv(
        out / "coexpr_null.tsv", sep="\t", index=False)
    res.to_csv(out / "coexpr_pairs.tsv", sep="\t", index=False)
    log(f"合意した組 {len(res)}（並べ替えでの平均 {np.mean(null):.1f}、偽発見の割合の目安 {fdr:.2f}）")
    log(f"完了: {out}/coexpr_pairs.tsv")


if __name__ == "__main__":
    main()
