"""s1-16：論文の補足資料にある差次的発現遺伝子のリストと、再解析の結果を突き合わせる（品質確認）。

同じ生データを、論文とは別のゲノム・定量・検定で解析し直しているので、選ばれる遺伝子は完全には一致しない。
ここでは「どのくらい一致すれば再解析を信用してよいか」の目安として、次を出す。
  再現率 recall    = 両方に入った数 / 論文のリストの数（Red5 に直せたもの）
  適合率 precision = 両方に入った数 / 再解析のリストの数
  オッズ比と Fisher の正確確率検定（母集団 = 再解析で検定した遺伝子）
recall が低くてもオッズ比が十分大きければ、方向は合っていて閾値の違いが主な原因と考えられる。

入力  : config/published_lists.yaml、results/rnaseq/<データ>/de_*.tsv、results/s1/signatures.tsv
出力  : results/s1/published_overlap.tsv, published_overlap.md
使い方: python s1_signatures/16_published_overlap.py
"""
from __future__ import annotations

import operator
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, direction, load_config, load_de, log, out_dir, strip_ver  # noqa: E402

OPS = {">": operator.gt, ">=": operator.ge, "<": operator.lt, "<=": operator.le, "==": operator.eq}


def rbh_map() -> pd.Series | None:
    p = ROOT / "results/s0_names/red5_hongyang_rbh.tsv"
    if not p.exists():
        return None
    m = pd.read_csv(p, sep="\t")
    return m[m["reciprocal"] == "yes"].set_index("hongyang_v1")["red5_gene"]


def read_list(spec: dict) -> tuple[set[str], int] | None:
    """論文のリストを読んで Red5 の ID の集合にする。戻り値は（集合, 論文のリストの元の数）。"""
    ids: set[str] = set()
    for part in spec["parts"]:
        f = ROOT / part["file"]
        if not f.exists():
            log(f"{spec['name']}: {part['file']} がありません（飛ばします）")
            return None
        d = pd.read_excel(f, sheet_name=part.get("sheet", 0), header=None)
        col = d.iloc[:, part["id_col"]].astype(str).str.strip()
        keep = col.str.match(spec.get("id_pattern", r".+"))
        if part.get("filter"):
            c, op, v = part["filter"]
            val = pd.to_numeric(d.iloc[:, c], errors="coerce")
            keep &= OPS[op](val, v).fillna(False)
        ids |= set(col[keep])
    n_raw = len(ids)
    if spec.get("id_type", "red5") == "hongyang_v1":
        m = rbh_map()
        if m is None:
            log(f"{spec['name']}: Achn 番号を直す対応表がありません（s0_names/05_crossmap_all.py を先に）。飛ばします")
            return None
        ids = set(pd.Series(sorted(ids)).map(m).dropna())
    else:
        ids = set(strip_ver(pd.Index(sorted(ids))))
    return ids, n_raw


def ours(compare: dict, cfg: dict) -> tuple[set[str], set[str]] | None:
    """再解析の側の集合と母集団。"""
    padj, lfc = cfg["thresholds"]["padj"], cfg["thresholds"]["lfc"]
    if "signature" in compare:
        p = ROOT / "results/s1/signatures.tsv"
        if not p.exists():
            return None
        s = pd.read_csv(p, sep="\t")
        sd = cfg["signature_def"]
        uni = set()
        for k in ("ethylene", "lowtemp"):
            de = load_de(sd["dataset"], sd[k])
            if de is not None:
                uni |= set(de.index)
        return set(s.loc[s["signature"] == compare["signature"], "gene"]), uni
    sel, uni = None, None
    for ds, con, way in compare["all_of"]:
        de = load_de(ds, con)
        if de is None:
            return None
        d = direction(de, padj, lfc)
        hit = set(d.index[d == (1 if way == "up" else -1)])
        sel = hit if sel is None else sel & hit
        uni = set(de.index) if uni is None else uni & set(de.index)
    return sel, uni


def main() -> None:
    cfg = load_config("analysis.yaml")
    p = ROOT / "config/published_lists.yaml"
    specs = load_config("published_lists.yaml").get("lists", []) if p.exists() else []
    rows = []
    for spec in specs:
        pub = read_list(spec)
        o = ours(spec["compare"], cfg)
        if pub is None or o is None:
            if o is None:
                log(f"{spec['name']}: 再解析の結果がまだありません（飛ばします）")
            continue
        (P, n_raw), (Q, U) = pub, o
        P_in = P & U
        a = len(P_in & Q)
        b = len(P_in - Q)
        c = len(Q - P_in)
        d_ = len(U) - a - b - c
        orr, pv = fisher_exact([[a, b], [c, d_]], alternative="greater") if len(U) else (np.nan, np.nan)
        rows.append({
            "name": spec["name"], "paper": spec["paper"],
            "n_published": n_raw, "n_published_mapped": len(P), "n_published_tested": len(P_in),
            "n_ours": len(Q), "n_overlap": a,
            "recall": a / len(P_in) if P_in else np.nan,
            "precision": a / len(Q) if Q else np.nan,
            "jaccard": a / len(P_in | Q) if (P_in | Q) else np.nan,
            "odds_ratio": orr, "pvalue": pv, "note": spec.get("note", ""),
        })
    out = out_dir("s1")
    if not rows:
        log("比べられるリストがありませんでした")
        return
    t = pd.DataFrame(rows)
    t.to_csv(out / "published_overlap.tsv", sep="\t", index=False)
    lines = ["# 論文のリストと再解析の一致（s1/16）", "",
             "| リスト | 論文の数（Red5に直せた／検定された） | 再解析の数 | 両方 | 再現率 | 適合率 | オッズ比 | p |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['name']} | {r['n_published']}（{r['n_published_mapped']}／{r['n_published_tested']}） | {r['n_ours']} | "
                     f"{r['n_overlap']} | {r['recall']:.2f} | {r['precision']:.2f} | {r['odds_ratio']:.1f} | {r['pvalue']:.1e} |")
    lines += ["", "目安：オッズ比が 10 以上なら方向はよく合っている。再現率が 0.3 未満なら、閾値・ゲノム・定量の違いを確かめる。"]
    (out / "published_overlap.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"完了: {out}/published_overlap.tsv, published_overlap.md（{len(rows)} リスト）")


if __name__ == "__main__":
    main()
