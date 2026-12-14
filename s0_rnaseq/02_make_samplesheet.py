"""解析2・3-2：ラン情報から、サンプルごとの条件表（samplesheet）を作る。

使い方: python s0_rnaseq/02_make_samplesheet.py [データ名 ...] [--force]
出力  : metadata/<データ名>_samplesheet.tsv

config/datasets.yaml の rules（正規表現）で、サンプル名から条件・時点・温度を割り当てます。
当てる文字列は sample_title・experiment_title・library_name と、取れれば sample_alias・sample_description・isolate をつないだもの。
どのルールにも当たらなかったサンプルは group が「要確認」になります。
その場合は ENA のサンプル名（sample_title 列）と論文の方法を見て、表を手で直してください。
一度手で直した表は、--force を付けない限り上書きしません。

datasets.yaml に sample_table（例 config/samples/P16.tsv）を書いた研究は、ルールの代わりにその表で割り当てます。
表の1列目 sample_id には、ラン（SRR/DRR）・実験（SRX/DRX）・試料（SAMN/SRS）のどの番号を書いてもよく、
残りの列は group, treat, temp, day, ethylene, mcp（無い列は空欄扱い）。前の解析の試料表をそのまま流用できます。
"""
from __future__ import annotations

import csv
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import load_config, log, path  # noqa: E402

META_KEYS = ["group", "treat", "temp", "day", "ethylene", "mcp"]


def assign(text: str, rules: list[dict]) -> dict:
    for i, r in enumerate(rules):
        if re.search(r["pattern"], text):
            d = {k: r.get(k, "") for k in META_KEYS}
            d["matched_rule"] = i
            return d
    return {**{k: "" for k in META_KEYS}, "group": "要確認", "matched_rule": ""}


def read_sample_table(p: Path) -> dict[str, dict]:
    """手で書いた試料表 {番号: {group, treat, ...}}。"""
    tab = {}
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        sid = (r.get("sample_id") or r.get("sample") or "").strip()
        if sid and str(r.get("include", "1")).strip().lower() not in ("0", "false", "no", "n"):
            tab[sid] = {k: (r.get(k) or "").strip() for k in META_KEYS}
    return tab


def build(name: str, d: dict, force: bool = False) -> Path | None:
    runs = path("metadata", f"{name}_runs.tsv")
    out = path("metadata", f"{name}_samplesheet.tsv")
    if not runs.exists():
        log(f"{name}: {runs} がありません（01 を先に実行）")
        return None
    if out.exists() and not force:
        log(f"{name}: {out} は既にあります（手で直した内容を守るため上書きしません。作り直すときは --force）")
        return out
    rows = list(csv.DictReader(open(runs, encoding="utf-8"), delimiter="\t"))
    rules = d.get("rules") or []
    table = None
    if d.get("sample_table"):
        tp = path(d["sample_table"])
        if tp.exists():
            table = read_sample_table(tp)
            log(f"{name}: 試料表 {tp} で割り当てます（{len(table)} 行）")
        else:
            log(f"{name}: sample_table の {tp} がありません。ルールで割り当てます（無ければ全部「要確認」）")
    recs = []
    for r in rows:
        text = " ".join(r.get(k, "") or "" for k in ("sample_title", "experiment_title", "library_name",
                                                     "sample_alias", "sample_description", "isolate"))
        if table is not None:
            keys = [r.get(k, "") for k in ("run_accession", "experiment_accession", "sample_accession", "secondary_sample_accession")]
            hit = next((table[k] for k in keys if k and k in table), None)
            a = ({**hit, "matched_rule": "table"} if hit and hit.get("group")
                 else {**{k: "" for k in META_KEYS}, "group": "要確認", "matched_rule": ""})
        else:
            a = assign(text, rules) if rules else {**{k: "" for k in META_KEYS}, "group": "要確認", "matched_rule": ""}
        if not r.get("fastq_ftp") and r.get("fastq_1"):
            # NGDC など手で落とした研究：runs.tsv の fastq_1・fastq_2（手元のパス）をそのまま使う
            f1, f2 = r["fastq_1"].strip(), (r.get("fastq_2") or "").strip()
            layout = "PAIRED" if f2 else "SINGLE"
            recs.append({"sample": r["run_accession"], **a, "text": text.strip(), "layout": layout,
                         "fastq_1": f1, "fastq_2": f2, "url_1": "", "url_2": "", "md5_1": "", "md5_2": ""})
            continue
        urls = [u for u in (r.get("fastq_ftp") or "").split(";") if u]
        md5s = (r.get("fastq_md5") or "").split(";")
        # 対になったリードは _1, _2 で終わる。単独の余りファイルは除く
        pe = [u for u in urls if re.search(r"_[12]\.f(ast)?q\.gz$", u)]
        files = pe if len(pe) == 2 else urls[:1]
        layout = "PAIRED" if len(files) == 2 else "SINGLE"
        run = r["run_accession"]
        rec = {"sample": run, **a, "text": text.strip(), "layout": layout,
               "fastq_1": f"data_raw/{name}/{run}_1.fastq.gz" if layout == "PAIRED" else f"data_raw/{name}/{run}.fastq.gz",
               "fastq_2": f"data_raw/{name}/{run}_2.fastq.gz" if layout == "PAIRED" else "",
               "url_1": files[0] if files else "", "url_2": files[1] if len(files) > 1 else "",
               "md5_1": "", "md5_2": ""}
        for i, u in enumerate(files[:2], 1):
            j = urls.index(u)
            rec[f"md5_{i}"] = md5s[j] if j < len(md5s) else ""
        recs.append(rec)
    cnt = Counter(r["group"] for r in recs)
    for r in recs:
        r["replicate"] = ""
    for g in cnt:
        for i, r in enumerate(sorted([x for x in recs if x["group"] == g], key=lambda x: x["sample"]), 1):
            r["replicate"] = i
    cols = ["sample", "group", "treat", "temp", "day", "ethylene", "mcp", "replicate", "layout",
            "fastq_1", "fastq_2", "url_1", "url_2", "md5_1", "md5_2", "text", "matched_rule"]
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(recs)
    log(f"{name}: " + ", ".join(f"{g}={n}" for g, n in sorted(cnt.items())) + f" → {out}")
    if "要確認" in cnt:
        log(f"  ※ {cnt['要確認']} サンプルが要確認です。{out} の group 列を手で埋めてください。")
    return out


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    force = "--force" in sys.argv
    ds = load_config("datasets.yaml")["datasets"]
    for name in args or list(ds):
        if ds[name].get("source") == "tables":
            continue
        build(name, ds[name], force)


if __name__ == "__main__":
    main()
