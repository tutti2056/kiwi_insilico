"""s0-7：補足資料の「全遺伝子 × 全試料」の発現量の表（P20 など）を、生データのある研究と同じ形に直す。

数え上げ（counts）が無く、正規化済みの発現量（TPM・FPKM など）しか無いので、DESeq2 は使えない。
log2(値+1) にして、limma の eBayes と同じ考え方の t 検定（遺伝子どうしで分散の情報を分け合う）で群を比べる。
分散は全群の試料から見積もる（比べる2群だけより自由度が大きい）。

使い方: python s0_rnaseq/07_import_expression.py
設定  : config/import_expression.yaml
出力  : results/rnaseq/<dataset>/
          gene_tpm.tsv（元の値）、gene_vst.tsv（log2(値+1)。発現している遺伝子だけ）、samples_used.tsv、
          de_<比較名>.tsv（gene, log2FoldChange, lfc_shrunk=NA, t, pvalue, padj）
        results/rnaseq/table_contrasts.tsv に、比較の一覧（データ・比較名・品種・軸）を足す
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import RES, ROOT, load_config, log, moderated_t, strip_ver  # noqa: E402


def read_table(f: Path, sheet) -> pd.DataFrame:
    if f.suffix in (".xlsx", ".xls"):
        return pd.read_excel(f, sheet_name=sheet or 0)
    return pd.read_csv(f, sep="\t" if f.suffix in (".tsv", ".txt") else ",")


def main() -> None:
    p = ROOT / "config" / "import_expression.yaml"
    if not p.exists():
        sys.exit("config/import_expression.yaml がありません")
    cfg = load_config("import_expression.yaml")["datasets"]
    th = load_config("analysis.yaml")["thresholds"]
    rows = []
    for name, d in cfg.items():
        f = ROOT / d["file"]
        if not f.exists():
            log(f"{name}: {f} がありません（飛ばします）")
            continue
        raw = read_table(f, d.get("sheet"))
        ids = strip_ver(raw[d["id_col"]].astype(str).str.strip())
        cols = [c for c in raw.columns if str(c).split("-")[0] in d["groups"]]
        if len(cols) == 0:
            sys.exit(f"{name}: 発現量の列が読めません（列名を確認）")
        x = raw[cols].apply(pd.to_numeric, errors="coerce")
        n_bad = int(x.isna().sum().sum() - raw[cols].isna().sum().sum())
        if n_bad:
            log(f"{name}: 数値として読めない値が {n_bad} 個あります（0 として扱います。元の表を確認）")
        x.index = ids
        x = x[~x.index.duplicated()].fillna(0)
        meta = []
        for c in cols:
            g = str(c).split("-")[0]
            meta.append({"sample": str(c), "group": g, **d["groups"][g], "cultivar": d.get("cultivar", "")})
        meta = pd.DataFrame(meta)
        x.columns = meta["sample"]
        dest = RES / name
        dest.mkdir(parents=True, exist_ok=True)
        x.rename_axis("gene").to_csv(dest / "gene_tpm.tsv", sep="\t")
        meta.to_csv(dest / "samples_used.tsv", sep="\t", index=False)
        expressed = x.max(axis=1) >= th["min_tpm"]
        lx = np.log2(x[expressed] + 1)
        lx.round(4).rename_axis("gene").to_csv(dest / "gene_vst.tsv", sep="\t")
        sums = x.sum().round(0)
        log(f"{name}: {x.shape[0]} 遺伝子 × {x.shape[1]} 試料（発現 {int(expressed.sum())}）、列の合計 {int(sums.min())}〜{int(sums.max())}")
        for num, den, cname, axis in d["contrasts"]:
            a = meta.loc[meta["group"] == num, "sample"].tolist()
            b = meta.loc[meta["group"] == den, "sample"].tolist()
            keep = x[a + b].max(axis=1) >= th["min_tpm"]          # 比べる2群のどちらかで発現している遺伝子
            # 分散は全群の試料から見積もる（limma で全群を1つの式に当てはめるのと同じ。自由度が増える）
            r = moderated_t(np.log2(x.loc[keep] + 1), a, b, groups=meta.set_index("sample")["group"])
            r.insert(1, "lfc_shrunk", np.nan)
            r.rename_axis("gene").sort_values("padj").to_csv(dest / f"de_{cname}.tsv", sep="\t")
            up = int(((r["padj"] < th["padj"]) & (r["log2FoldChange"] >= th["lfc"])).sum())
            dn = int(((r["padj"] < th["padj"]) & (r["log2FoldChange"] <= -th["lfc"])).sum())
            log(f"  {cname}: 上がる {up} / 下がる {dn}（事前の自由度 d0 = {r.attrs['d0']:.1f}）")
            rows.append({"dataset": name, "contrast": cname, "cultivar": d.get("cultivar", ""), "axis": axis,
                         "n_genes": int(keep.sum()), "has_padj": True, "source": "expression_table"})
    if not rows:
        log("取り込んだ表はありません")
        return
    tc = RES / "table_contrasts.tsv"
    new = pd.DataFrame(rows)
    if tc.exists():
        old = pd.read_csv(tc, sep="\t")
        old = old[~old["dataset"].isin(new["dataset"])]
        new = pd.concat([old, new], ignore_index=True)
    new.to_csv(tc, sep="\t", index=False)
    log(f"完了: {tc}")


if __name__ == "__main__":
    main()
