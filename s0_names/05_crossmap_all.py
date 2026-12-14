"""解析1-5：Red5（Acc番号）と Hongyang v1（Achn番号）の全遺伝子対応表を作る。

P21 などが Achn 番号で報告した遺伝子を、解析2・3（Red5で定量）で探すのに使います。
相互ベストヒット（RBH）で、一致率と被覆率も残します。

出力: results/s0_names/red5_hongyang_rbh.tsv
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import load_config, log, path, strip_version  # noqa: E402

import importlib.util

spec = importlib.util.spec_from_file_location("nt", Path(__file__).with_name("04_name_table.py"))
nt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nt)


def main() -> None:
    cfg = load_config()
    W = path(cfg["paths"]["work"], "s0_names", "x").parent
    R = path(cfg["paths"]["results"], "s0_names", "x").parent
    r2h = nt.best_by_query(nt.read_hits(W / "red5_vs_hongyang.tsv"))
    h2r = nt.best_by_query(nt.read_hits(W / "hongyang_vs_red5.tsv"))
    if not r2h:
        sys.exit("Hongyang v1 との検索結果がありません（Hongyang のFASTAを置いて 03 を再実行）。")
    n = 0
    with open(R / "red5_hongyang_rbh.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["red5_gene", "hongyang_v1", "pident", "qcov", "reciprocal"])
        for r, h in sorted(r2h.items()):
            back = h2r.get(h["sseqid"], {}).get("sseqid")
            w.writerow([strip_version(r), h["sseqid"], f"{h['pident']:.1f}", f"{h['qcov']:.2f}",
                        "yes" if back == r else "no"])
            n += back == r
    log(f"相互ベストヒット {n} 組 → {R/'red5_hongyang_rbh.tsv'}")


if __name__ == "__main__":
    main()
