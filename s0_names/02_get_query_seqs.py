"""解析1-2：比べる配列を集める。

集めるもの
  1. シロイヌナズナの BAM1〜9（名前の基準）
  2. 各論文が使ったIDの配列（config/paper_gene_ids.tsv）
     - red5        : Red5 のタンパク質（同じ遺伝子の転写産物が複数あれば一番長いもの）
     - hongyang_v1 : Hongyang v1 のタンパク質（refs/hongyang_v1/ に置いた場合のみ）
     - その他       : config.yaml の references に <id_type>_pep を書けば、そのタンパク質FASTAから取る
                     （例：hongyang_v3_pep。P12 は Actinidia00000 形式の Hongyang v3 の番号を使う）
     - genbank_*   : NCBI から取得（ネット接続が必要）。CDS の注釈が無い EST などは6つの読み枠で翻訳する
出力
  work/s0_names/queries.faa        … 集めた配列（名前は 論文|論文中の名前|ID）
  work/s0_names/queries_status.tsv … 取れた／取れなかったの一覧
  work/s0_names/red5_longest.faa   … Red5 の全遺伝子（1遺伝子1配列）
  work/s0_names/tair_bam.faa       … シロイヌナズナ BAM1〜9
"""
from __future__ import annotations

import csv
import glob
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import (ensembl_gene_of, load_config, log, path, read_fasta,  # noqa: E402
                         read_fasta_headers, strip_version, write_fasta)

TAIR_BAM = {
    "AT3G23920": "AtBAM1", "AT4G00490": "AtBAM2", "AT4G17090": "AtBAM3",
    "AT5G55700": "AtBAM4", "AT4G15210": "AtBAM5", "AT2G32290": "AtBAM6",
    "AT2G45880": "AtBAM7", "AT5G45300": "AtBAM8", "AT5G18670": "AtBAM9",
}


def longest_per_gene(fa: str) -> dict[str, str]:
    seqs = read_fasta(fa)
    heads = read_fasta_headers(fa)
    best: dict[str, str] = {}
    for tid, s in seqs.items():
        g = ensembl_gene_of(heads[tid]) or strip_version(tid)
        s = s.rstrip("*")
        if g not in best or len(s) > len(best[g]):
            best[g] = s
    return best


CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def longest_orf_6frames(nt: str, min_aa: int = 50) -> str | None:
    """塩基配列を6つの読み枠で翻訳し、終止コドンを含まない一番長い区間を返す（EST など CDS の注釈が無い登録用）。"""
    nt = "".join(nt.split()).upper().replace("U", "T")
    rc = nt.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    best = ""
    for s in (nt, rc):
        for f in range(3):
            prot = "".join(CODON.get(s[i:i + 3], "X") for i in range(f, len(s) - 2, 3))
            for piece in prot.split("*"):
                if len(piece) > len(best):
                    best = piece
    return best if len(best) >= min_aa else None


def _efetch(q: dict) -> str | None:
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
    try:
        with urllib.request.urlopen(base + urllib.parse.urlencode(q), timeout=60) as r:
            txt = r.read().decode()
    except Exception as e:  # ネットにつながらない等
        log(f"NCBI 取得失敗 {q.get('id')}: {e}")
        return None
    time.sleep(0.4)
    return txt


def ncbi_protein(acc: str, kind: str, email: str) -> tuple[str | None, str]:
    """GenBank 番号からタンパク質配列を取る。戻り値は（配列, 取り方）。
    塩基配列の番号なら CDS の翻訳を取り、CDS の注釈が無い登録（EST など）は6つの読み枠で翻訳する。"""
    if kind == "genbank_protein":
        txt = _efetch({"db": "protein", "id": acc, "rettype": "fasta", "retmode": "text", "email": email})
    else:
        txt = _efetch({"db": "nuccore", "id": acc, "rettype": "fasta_cds_aa", "retmode": "text", "email": email})
    recs = [b for b in (txt or "").split(">") if b.strip()]
    if recs:
        # CDS が複数あるときは一番長いもの
        return max(("".join(b.splitlines()[1:]) for b in recs), key=len), "NCBI"
    if kind == "genbank_protein" or txt is None:
        return None, "NCBI 取得失敗"
    nt = _efetch({"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text", "email": email})
    recs = [b for b in (nt or "").split(">") if b.strip()]
    if not recs:
        return None, "NCBI 取得失敗"
    seq = longest_orf_6frames("".join(recs[0].splitlines()[1:]))
    if seq is None:
        return None, "NCBI：CDS の注釈が無く、6枠翻訳でも 50 アミノ酸以上の読み枠が無い"
    return seq, "NCBI（CDS の注釈が無いので6枠翻訳。EST なら部分配列）"


def main() -> None:
    cfg = load_config()
    refs = Path(path(cfg["paths"]["refs"], "x")).parent
    out = path(cfg["paths"]["work"], "s0_names", "x").parent

    red5_pep = glob.glob(str(refs / "red5" / "*.pep.all.fa.gz"))
    tair_pep = glob.glob(str(refs / "tair" / "*.pep.all.fa.gz"))
    if not red5_pep or not tair_pep:
        sys.exit("先に 01_download_refs.py を実行してください。")
    red5 = longest_per_gene(red5_pep[0])
    write_fasta(red5, out / "red5_longest.faa")
    log(f"Red5: {len(red5)} 遺伝子")

    tair = longest_per_gene(tair_pep[0])
    tb = {TAIR_BAM[g]: s for g, s in tair.items() if g in TAIR_BAM}
    missing = set(TAIR_BAM.values()) - set(tb)
    if missing:
        log(f"注意：シロイヌナズナで見つからないもの {sorted(missing)}")
    write_fasta(tb, out / "tair_bam.faa")

    hy_path = Path(cfg["references"]["hongyang_v1_pep"])
    if not hy_path.is_absolute():
        hy_path = refs.parent / hy_path
    hongyang = {}
    if hy_path.exists():
        hongyang = {strip_version(k): v.rstrip("*") for k, v in read_fasta(hy_path).items()}
        write_fasta(hongyang, out / "hongyang_v1.faa")
        log(f"Hongyang v1: {len(hongyang)} 配列")
    else:
        log("Hongyang v1 のタンパク質FASTAが無いので、Achn番号は飛ばします（README参照）")

    # 追加のゲノム（references の <id_type>_pep）。必要になったときに読む
    extra: dict[str, dict[str, str]] = {}

    def extra_pep(kind: str) -> dict[str, str] | None:
        if kind in extra:
            return extra[kind]
        key = f"{kind}_pep"
        if key not in cfg["references"]:
            return None
        pth = Path(cfg["references"][key])
        if not pth.is_absolute():
            pth = refs.parent / pth
        extra[kind] = {strip_version(k): v.rstrip("*") for k, v in read_fasta(pth).items()} if pth.exists() else {}
        log(f"{kind}: {len(extra[kind])} 配列" if extra[kind] else f"{kind}: {pth} が無いので飛ばします")
        return extra[kind]

    queries, status = {}, []
    with open(path("config", "paper_gene_ids.tsv"), encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pid, name, gid, kind = row["paper"], row["name_in_paper"], (row["id"] or "").strip(), row["id_type"]
            key = f"{pid}|{name}|{gid or 'noID'}"
            seq, how = None, ""
            if kind == "red5" and gid:
                seq = red5.get(strip_version(gid))
                how = "Red5" if seq else "Red5にIDが無い"
            elif kind == "hongyang_v1" and gid:
                seq = hongyang.get(gid)
                how = "Hongyang v1" if seq else ("Hongyang v1 未入手" if not hongyang else "Hongyang v1 にIDが無い")
            elif gid and extra_pep(kind) is not None:
                seq = extra[kind].get(strip_version(gid))
                how = kind if seq else (f"{kind} 未入手" if not extra[kind] else f"{kind} にIDが無い")
            elif kind.startswith("genbank") and gid:
                seq, how = ncbi_protein(gid, kind, cfg.get("ncbi_email", ""))
            else:
                how = "IDなし（論文の補足資料から記入すると比較できる）"
            if seq:
                queries[key] = seq
            status.append({"key": key, "paper": pid, "name": name, "id": gid, "id_type": kind,
                           "got": "yes" if seq else "no", "how": how, "length": len(seq) if seq else 0})

    if not status:
        sys.exit("config/paper_gene_ids.tsv に行がありません")
    write_fasta(queries, out / "queries.faa")
    with open(out / "queries_status.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(status[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(status)
    log(f"配列が取れた論文中の名前: {len(queries)}/{len(status)} → {out/'queries_status.tsv'}")


if __name__ == "__main__":
    main()
