"""全解析で使う小さな道具（設定の読み込み、FASTAの読み書き、ログ）。"""
from __future__ import annotations

import gzip
import os
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def load_config(name: str = "config.yaml") -> dict:
    with open(ROOT / "config" / name, encoding="utf-8") as f:
        return yaml.safe_load(f)


def path(*parts: str) -> Path:
    """kiwi_insilico/ からの相対パスを絶対パスにし、親フォルダを作る。"""
    p = ROOT.joinpath(*parts)
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def log(msg: str) -> None:
    print(f"[kiwi] {msg}", file=sys.stderr, flush=True)


def open_text(p: str | os.PathLike, mode: str = "rt"):
    p = str(p)
    if p.endswith(".gz"):
        return gzip.open(p, mode, encoding="utf-8") if "t" in mode else gzip.open(p, mode)
    return open(p, mode, encoding="utf-8")


def read_fasta(p: str | os.PathLike) -> dict[str, str]:
    """FASTAを {ID: 配列} にする。IDはヘッダの最初の空白までの文字列。"""
    seqs: dict[str, list[str]] = {}
    cur = None
    with open_text(p) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def read_fasta_headers(p: str | os.PathLike) -> dict[str, str]:
    """{ID: ヘッダ全文}。Ensemblのヘッダには gene: や transcript: が入っている。"""
    out = {}
    with open_text(p) as f:
        for line in f:
            if line.startswith(">"):
                h = line[1:].rstrip("\n")
                out[h.split()[0]] = h
    return out


def write_fasta(seqs: dict[str, str], p: str | os.PathLike, width: int = 60) -> None:
    with open(p, "w", encoding="utf-8") as f:
        for k, s in seqs.items():
            f.write(f">{k}\n")
            for i in range(0, len(s), width):
                f.write(s[i:i + width] + "\n")


def ensembl_gene_of(header: str) -> str | None:
    """Ensemblのヘッダ（... gene:CEY00_Acc00001 ...）から遺伝子IDを取り出し、Acc00001 の形にそろえる。"""
    for tok in header.split():
        if tok.startswith("gene:"):
            return strip_version(tok[5:])
    return None


# Red5 の遺伝子は、論文や Plant & Food Research の注釈では Acc00001 の形だが、公的データベース（GenBank・ENA）に
# 登録したときに locus_tag の頭「CEY00_」が付き、Ensembl Plants もその形（CEY00_Acc00001）で配っている。
# 転写産物・タンパク質には GenBank の番号（PSR95635 など）が付く。プロジェクトの中では遺伝子を Acc の形にそろえる。
RED5_LOCUS_PREFIX = "CEY00_"


def strip_version(x: str) -> str:
    """遺伝子IDを、プロジェクトの中で使う形にそろえる。
    gene:CEY00_Acc28966.1 → Acc28966（Ensembl の接頭辞・GenBank の locus_tag の頭・版番号を外す）。
    Hongyang v3 の Actinidia27300.1 / Actinidia27300.t1 → Actinidia27300、Achn 番号も同じ扱い"""
    if not x:
        return x
    for pre in ("gene:", "transcript:"):
        if x.startswith(pre):
            x = x[len(pre):]
    if x.startswith(RED5_LOCUS_PREFIX + "Acc"):
        x = x[len(RED5_LOCUS_PREFIX):]
    return x.split(".")[0] if (x[:3] in ("Acc", "Ach") or x.startswith("Actinidia")) else x


def setup_matplotlib():
    """日本語フォントを探して設定し、pyplot を返す（見つからなくても動く）。"""
    import logging

    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager
    import matplotlib.pyplot as plt
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    have = {f.name for f in font_manager.fontManager.ttflist}
    for name in ["Noto Sans CJK JP", "Noto Sans JP", "IPAexGothic", "IPAGothic", "Hiragino Sans",
                 "Yu Gothic", "Meiryo", "TakaoGothic"]:
        if name in have:
            plt.rcParams["font.family"] = name
            break
    plt.rcParams["axes.unicode_minus"] = False
    return plt
