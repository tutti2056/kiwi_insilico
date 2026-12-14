"""解析1-1：参照配列（Red5・シロイヌナズナ）と Pfam の BAM HMM をダウンロードする。

使い方:  python s0_names/01_download_refs.py
出力:    refs/red5/*.fa.gz, refs/red5/*.gff3.gz, refs/tair/*.pep.all.fa.gz, refs/pfam/PF01373.hmm

Ensembl Plants の "current" フォルダを見て、該当ファイル名を自動で探します。
すでにあるファイルは取り直しません。
"""
from __future__ import annotations

import gzip
import re
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import load_config, log, path  # noqa: E402

SUBDIR = {"pep": "fasta/{sp}/pep/", "cdna": "fasta/{sp}/cdna/", "dna": "fasta/{sp}/dna/", "gff3": "gff3/{sp}/"}
PATTERN = {
    "pep": r"{prefix}\.pep\.all\.fa\.gz",
    "cdna": r"{prefix}\.cdna\.all\.fa\.gz",
    "dna": r"{prefix}\.dna\.toplevel\.fa\.gz",
    "gff3": r"{prefix}\.\d+\.gff3\.gz",
}


def list_dir(url: str) -> list[str]:
    with urllib.request.urlopen(url, timeout=120) as r:
        html = r.read().decode("utf-8", "replace")
    return re.findall(r'href="([^"?/][^"]*)"', html)


def fetch(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        log(f"あり: {dest.name}")
        return
    log(f"取得中: {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as f:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)
    tmp.rename(dest)


def main() -> None:
    cfg = load_config()
    refs = cfg["paths"]["refs"]
    for key in ("red5", "tair"):
        ref = cfg["references"][key]
        for kind in ref["files"]:
            sub = SUBDIR[kind].format(sp=ref["species"])
            url_dir = f"{ref['base'].rstrip('/')}/{sub}"
            pat = re.compile(PATTERN[kind].format(prefix=re.escape(ref["prefix"])))
            names = [n for n in list_dir(url_dir) if pat.fullmatch(n)]
            if not names:
                sys.exit(f"{url_dir} に {pat.pattern} が見つかりません。config.yaml の prefix を確認してください。")
            name = sorted(names)[-1]
            fetch(url_dir + name, path(refs, key, name))

    hmm = path(refs, "pfam", "PF01373.hmm")
    if not hmm.exists():
        gz = path(refs, "pfam", "PF01373.hmm.gz")
        fetch(cfg["pfam_bam"], gz)
        raw = gz.read_bytes()
        hmm.write_bytes(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)
    log("完了")


if __name__ == "__main__":
    main()
