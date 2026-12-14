"""s0-6：生データの無い研究（P20 など）の補足表を、他の研究と同じ形の de_*.tsv に直す。

使い方: python s0_rnaseq/06_import_tables.py
設定  : config/import_tables.yaml
出力  : results/rnaseq/<dataset>/de_<contrast>.tsv（gene, log2FoldChange, lfc_shrunk=NA, padj）
        results/rnaseq/table_contrasts.tsv（取り込んだ比較の一覧。品種と軸を書く）
注意  : Red5 以外のID（Achn 番号など）は、s0_names/05_crossmap_all.py の相互ベストヒット表か、
        自分で用意した対応表で Red5 に直す。直せなかった遺伝子は数を表示して捨てる。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import RES, ROOT, load_config, log, strip_ver  # noqa: E402


def read_any(p: Path, sheet=None) -> pd.DataFrame:
    if p.suffix in (".xlsx", ".xls"):
        return pd.read_excel(p, sheet_name=sheet or 0)
    return pd.read_csv(p, sep="\t" if p.suffix in (".tsv", ".txt") else ",")


def to_red5(ids: pd.Series, spec: dict) -> pd.Series:
    t = spec.get("id_type", "red5")
    ids = ids.astype(str).str.strip()
    if t == "red5":
        return pd.Series(strip_ver(ids), index=ids.index)
    if t == "hongyang_v1":
        rbh = ROOT / "results/s0_names/red5_hongyang_rbh.tsv"
        if not rbh.exists():
            sys.exit("Achn 番号を直す対応表がありません（s0_names/05_crossmap_all.py を先に）。")
        m = pd.read_csv(rbh, sep="\t")
        m = m[m["reciprocal"] == "yes"].set_index("hongyang_v1")["red5_gene"]
        return ids.map(m)
    m = pd.read_csv(ROOT / spec["id_map"], sep="\t", dtype=str)
    m = m.drop_duplicates(m.columns[0]).set_index(m.columns[0])[m.columns[1]]
    return ids.map(m)


def main() -> None:
    p = ROOT / "config" / "import_tables.yaml"
    specs = load_config("import_tables.yaml").get("tables", []) if p.exists() else []
    rows = []
    for s in specs:
        f = ROOT / s["file"]
        if not f.exists():
            log(f"{s['dataset']} {s['contrast']}: {f} がありません（飛ばします）")
            continue
        d = read_any(f, s.get("sheet"))
        lfc = pd.to_numeric(d[s["lfc_col"]], errors="coerce")
        if not s.get("lfc_is_log2", True):
            lfc = np.log2(lfc.where(lfc > 0))
        padj = pd.to_numeric(d[s["padj_col"]], errors="coerce") if s.get("padj_col") else np.nan
        red5 = to_red5(d[s["id_col"]], s)
        out = pd.DataFrame({"gene": red5, "log2FoldChange": lfc, "lfc_shrunk": np.nan, "padj": padj})
        n0 = len(out)
        out = out.dropna(subset=["gene", "log2FoldChange"])
        # 1つの Red5 遺伝子に複数のIDが当たったら、倍率の絶対値が大きい方を残す
        out = out.loc[out["log2FoldChange"].abs().sort_values(ascending=False).index].drop_duplicates("gene")
        dest = RES / s["dataset"]
        dest.mkdir(parents=True, exist_ok=True)
        out.to_csv(dest / f"de_{s['contrast']}.tsv", sep="\t", index=False)
        log(f"{s['dataset']} {s['contrast']}: {len(out)}/{n0} 遺伝子を Red5 に直しました")
        rows.append({"dataset": s["dataset"], "contrast": s["contrast"], "cultivar": s.get("cultivar", ""),
                     "axis": s.get("axis", "other"), "n_genes": len(out),
                     "has_padj": bool(np.isfinite(out["padj"]).any())})
    if rows:
        RES.mkdir(parents=True, exist_ok=True)
        new, tc = pd.DataFrame(rows), RES / "table_contrasts.tsv"
        if tc.exists():
            old = pd.read_csv(tc, sep="\t")
            new = pd.concat([old[~old["dataset"].isin(new["dataset"])], new], ignore_index=True)
        new.to_csv(tc, sep="\t", index=False)
        log(f"完了: {RES/'table_contrasts.tsv'}")
    else:
        log("取り込んだ表はありません")


if __name__ == "__main__":
    main()
