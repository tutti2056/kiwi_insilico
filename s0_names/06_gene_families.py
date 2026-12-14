"""解析1-6：糖化の酵素と細胞壁（軟化）の酵素を、Red5 の全遺伝子からドメインで拾い出す。

config/gene_families.tsv に書いた Pfam ドメインを持つ遺伝子を、ファミリーと分類（糖化／細胞壁）に割り当てます。
複数のドメインを書いたファミリー（例：エクスパンシン）は、その全部を持つ遺伝子だけを入れます。
pfam_none 列に書いたドメインを持つ遺伝子は除きます（例：PMEI から、PMEI ドメインも持つタイプ I の PME を除く）。
解析2・3 の 12（品種をまたぐ比較）と 13（早い時期と遅い時期の比較）で使います。

使い方: python s0_names/06_gene_families.py [スレッド数=8]
必要  : hmmer（hmmsearch）、01・02 の出力（work/s0_names/red5_longest.faa）
出力  : results/s0_names/gene_families.tsv（gene, family, category, i_evalue）
"""
from __future__ import annotations

import csv
import gzip
import subprocess
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import ROOT, log, path, strip_version  # noqa: E402

API = "https://www.ebi.ac.uk/interpro/api/entry/pfam/{acc}?annotation=hmm"


def get_hmm(acc: str) -> Path:
    dest = path("refs", "pfam", f"{acc}.hmm")
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    log(f"Pfam {acc} を取得中")
    with urllib.request.urlopen(API.format(acc=acc), timeout=120) as r:
        raw = r.read()
    dest.write_bytes(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)
    return dest


def parse_domtbl(p: Path, evalue: float = 1e-5, min_cov: float = 0.4) -> dict[str, float]:
    hits: dict[str, float] = {}
    for line in open(p, encoding="utf-8"):
        if line.startswith("#"):
            continue
        c = line.split()
        if len(c) < 22:
            continue
        cov = (int(c[16]) - int(c[15]) + 1) / int(c[5])
        if float(c[12]) <= evalue and cov >= min_cov:
            g = strip_version(c[0])
            hits[g] = min(hits.get(g, 1.0), float(c[12]))
    return hits


def assign(fams: list[dict], hits_by_pfam: dict[str, dict[str, float]]) -> list[dict]:
    rows = []
    for f in fams:
        accs = [a.strip() for a in f["pfam_all"].split(",") if a.strip()]
        genes = set.intersection(*[set(hits_by_pfam.get(a, {})) for a in accs]) if accs else set()
        for a in (x.strip() for x in (f.get("pfam_none") or "").split(",") if x.strip()):
            genes -= set(hits_by_pfam.get(a, {}))
        for g in sorted(genes):
            rows.append({"gene": g, "family": f["family"], "category": f["category"],
                         "i_evalue": max(hits_by_pfam[a][g] for a in accs)})
    # 1つの遺伝子が2つのファミリーに入った場合は両方残し、注意を出す
    dup = defaultdict(list)
    for r in rows:
        dup[r["gene"]].append(r["family"])
    for g, fs in dup.items():
        if len(fs) > 1:
            log(f"注意：{g} は {fs} の両方に入りました")
    return rows


def main() -> None:
    threads = sys.argv[1] if len(sys.argv) > 1 else "8"
    prot = ROOT / "work/s0_names/red5_longest.faa"
    if not prot.exists():
        sys.exit("work/s0_names/red5_longest.faa がありません（01・02 を先に）")
    fams = list(csv.DictReader(open(ROOT / "config/gene_families.tsv", encoding="utf-8"), delimiter="\t"))
    accs = sorted({a.strip() for f in fams for col in ("pfam_all", "pfam_none")
                   for a in (f.get(col) or "").split(",") if a.strip()})
    hits_by_pfam = {}
    for acc in accs:
        hmm = get_hmm(acc)
        tbl = path("work", "s0_names", f"fam_{acc}.domtbl")
        subprocess.run(["hmmsearch", "--cpu", threads, "--domtblout", str(tbl), "-E", "1e-3", str(hmm), str(prot)],
                       check=True, stdout=subprocess.DEVNULL)
        hits_by_pfam[acc] = parse_domtbl(tbl)
        log(f"{acc}: {len(hits_by_pfam[acc])} 遺伝子")
    rows = assign(fams, hits_by_pfam)
    out = path("results", "s0_names", "gene_families.tsv")
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["gene", "family", "category", "i_evalue"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    cnt = defaultdict(int)
    for r in rows:
        cnt[r["family"]] += 1
    log("ファミリーごとの遺伝子数: " + ", ".join(f"{k}={v}" for k, v in cnt.items()) + f" → {out}")


if __name__ == "__main__":
    main()
