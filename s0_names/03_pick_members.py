"""hmmsearch の domtblout から BAM ファミリーの遺伝子を選び、FASTA にまとめる。

使い方（03_search_and_tree.sh の中から呼ばれます）:
  python 03_pick_members.py <domtblout> <proteome.faa> <out.faa> [E値の上限=1e-10] [ドメイン被覆率の下限=0.5]
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import read_fasta, write_fasta  # noqa: E402


def parse_domtbl(p: str, evalue: float, min_cov: float) -> dict[str, float]:
    """{タンパク質ID: 一番よいドメインのi-Evalue}。HMM長に対する被覆率でも絞る。"""
    hits: dict[str, float] = {}
    for line in open(p, encoding="utf-8"):
        if line.startswith("#"):
            continue
        c = line.split()
        if len(c) < 22:
            continue
        tid, qlen = c[0], int(c[5])
        i_eval = float(c[12])
        hmm_from, hmm_to = int(c[15]), int(c[16])
        cov = (hmm_to - hmm_from + 1) / qlen
        if i_eval <= evalue and cov >= min_cov:
            hits[tid] = min(hits.get(tid, 1.0), i_eval)
    return hits


def main() -> None:
    domtbl, proteome, out = sys.argv[1:4]
    evalue = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-10
    min_cov = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
    hits = parse_domtbl(domtbl, evalue, min_cov)
    seqs = read_fasta(proteome)
    write_fasta({k: seqs[k] for k in sorted(hits) if k in seqs}, out)
    print(f"{Path(proteome).name}: BAM候補 {len(hits)} 個", file=sys.stderr)


if __name__ == "__main__":
    main()
