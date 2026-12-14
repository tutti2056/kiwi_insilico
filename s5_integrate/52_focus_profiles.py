"""s5-52：注目遺伝子（BAM・軟化酵素・転写因子）の発現を、全データ横並びで描く。

使い方: python s5_integrate/52_focus_profiles.py [遺伝子ID ...]
        （省略すると config/focus_genes.tsv と解析1の BAM 全部）
出力  : results/s5/profiles/<遺伝子ID>.png  … データごとに条件別の TPM（点は反復）
        results/s5/focus_tpm_long.tsv       … 図の元データ
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, dataset_info, gene_labels, load_matrix, load_samples, log, out_dir  # noqa: E402

DATASETS = ["P21", "P6temp", "P6mat", "P4", "P9", "P12"]


def main() -> None:
    ids = sys.argv[1:]
    if not ids:
        ids = [r["gene_id"] for r in csv.DictReader(open(ROOT / "config/focus_genes.tsv", encoding="utf-8"), delimiter="\t")]
        bt = ROOT / "results/s0_names/bam_name_table.tsv"
        if bt.exists():
            ids += [r["red5_gene"] for r in csv.DictReader(open(bt, encoding="utf-8"), delimiter="\t")]
    ids = list(dict.fromkeys(ids))
    labels = gene_labels()
    long = []
    for name in DATASETS + [d for d in dataset_info() if d not in DATASETS]:
        tpm, smp = load_matrix(name, "tpm"), load_samples(name)
        if tpm is None or smp is None:
            continue
        tpm.index = [i.split(".")[0] for i in tpm.index]
        for g in ids:
            if g not in tpm.index:
                continue
            for s, v in tpm.loc[g].items():
                if s in smp.index:
                    long.append({"gene": g, "label": labels.get(g, g), "dataset": name, "sample": s,
                                 "group": smp.loc[s, "group"], "day": smp.loc[s].get("day", ""), "TPM": v})
    if not long:
        sys.exit("発現の表がありません（05 を先に）")
    df = pd.DataFrame(long)
    out = out_dir("s5")
    (out / "profiles").mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "focus_tpm_long.tsv", sep="\t", index=False)

    from common.util import setup_matplotlib
    plt = setup_matplotlib()
    for g, dg in df.groupby("gene"):
        dsets = list(dict.fromkeys(dg["dataset"]))
        fig, axes = plt.subplots(1, len(dsets), figsize=(3.2 * len(dsets), 3.2), squeeze=False)
        for ax, ds in zip(axes[0], dsets):
            d = dg[dg["dataset"] == ds]
            order = list(dict.fromkeys(d.sort_values(["day", "group"])["group"]))
            m = d.groupby("group")["TPM"].mean().reindex(order)
            ax.bar(range(len(order)), m.values, color="#9FE1CB")
            for i, grp in enumerate(order):
                v = d[d["group"] == grp]["TPM"]
                ax.scatter([i] * len(v), v, s=10, color="#085041", zorder=3)
            ax.set_xticks(range(len(order)))
            ax.set_xticklabels(order, rotation=60, ha="right", fontsize=7)
            ax.set_title(ds, fontsize=9)
            ax.set_ylabel("TPM", fontsize=8)
        fig.suptitle(f"{g}  {labels.get(g, '')}"[:90], fontsize=9)
        fig.tight_layout()
        fig.savefig(out / "profiles" / f"{g}.png", dpi=130)
        plt.close(fig)
    log(f"完了: {out}/profiles/（{df['gene'].nunique()} 遺伝子）")


if __name__ == "__main__":
    main()
