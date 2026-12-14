"""解析1-1b：Red5 の参照（cDNA・タンパク質・gff3）を、Acc 番号の名前に書き直した版を作る。

なぜ要るか
  Red5 は GenBank に登録されたゲノムなので、Ensembl Plants と NCBI のどちらから取っても、
  遺伝子は「CEY00_Acc21658」（GenBank の locus_tag）、転写産物とタンパク質は「PSR95635」（GenBank の番号）
  という名前になっている。配列は Pilkington et al. (2018) の Acc 番号の遺伝子と同じだが、名札が違う。
  論文・補足の表・このプロジェクトの設定は Acc 番号なので、参照の名札を Acc にそろえておく。

すること
  1. cDNA の見出しから「転写産物 → 遺伝子（Acc 番号）」を読み、転写産物に Acc21658.1, Acc21658.2 … の名前を付ける
     （見出しにすでに Acc21658.1 の形があればそれを使う。番号は cDNA に出てきた順）。
  2. cDNA・タンパク質・gff3 の名前を書き直して refs/red5_acc/ に書く。もとの名前は見出しの orig: に残す。
  3. 新旧の名前の対応表（tx_map.tsv）と、転写産物 → 遺伝子の表（tx2gene.tsv）を書く。
  配列そのものは1文字も変えない（書いたあとで配列の数と長さの合計を照合する）。

使い方
  python s0_names/01b_acc_reference.py                 # refs/red5/ の Ensembl のファイルから作る
  python s0_names/01b_acc_reference.py --cdna X.fa.gz [--pep Y.fa.gz] [--gff3 Z.gff3.gz]
      # 以前の解析で使った参照（NCBI の cds_from_genomic や rna.fna など）から作るとき
  python s0_names/01b_acc_reference.py --force         # 作り直す

出力（refs/red5_acc/）
  Red5_acc.cdna.all.fa.gz   >Acc21658.1 gene:Acc21658 orig:PSR95635 …（もとの見出しの残り）
  Red5_acc.pep.all.fa.gz    >Acc21658.1 gene:Acc21658 transcript:Acc21658.1 orig:PSR95635 …
  Red5_acc.gff3.gz          ID=gene:Acc21658、ID=transcript:Acc21658.1、Parent=… を書き直したもの
  tx_map.tsv                old_id, new_id, gene, aliases（もとの名前の別の書き方。版番号なし・protein_id など）
  tx2gene.tsv               new_id, gene（salmon の結果を遺伝子にまとめるとき）
  summary.txt               数の照合の結果

前の定量（PSR の名前の quant.sf）は、s0_rnaseq/link_old_quant.py がこの tx_map.tsv で Acc の名前に直して取り込む。
"""
from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import log, path  # noqa: E402

OUT_PREFIX = "Red5_acc"
# 見出しのどこかにある遺伝子の番号（gene:CEY00_Acc21658、[locus_tag=CEY00_Acc21658]、Acc21658.1 など）
RE_GENE_FIELD = re.compile(r"(?:^|\s)gene[:=](\S+)")
RE_ACC = re.compile(r"(?<![A-Za-z0-9])(?:CEY00_)?(Acc\d{5})(?:\.(\d+))?(?![0-9])")
RE_TX_FIELD = re.compile(r"(?:^|\s)transcript:(\S+)")
RE_PROTEIN_ID = re.compile(r"\[protein_id=([^\]\s]+)\]")
# 名札になりうる番号（PSR95635、PSR95635.1、XM_… など）。gff3 の中の名前を探すのに使う
RE_TOKEN = re.compile(r"[A-Za-z]{1,3}_?\d{5,}(?:\.\d+)?")


def opener(p: Path):
    return gzip.open(p, "rt") if p.suffix == ".gz" else open(p, encoding="utf-8")


def read_fasta_headers_and_seqs(p: Path):
    """(見出し, 配列) を順に返す。"""
    head, seq = None, []
    with opener(p) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if head is not None:
                    yield head, "".join(seq)
                head, seq = line[1:], []
            elif line:
                seq.append(line.strip())
    if head is not None:
        yield head, "".join(seq)


def gene_of(header: str) -> tuple[str | None, str | None]:
    """見出しから (Acc 番号, Acc 番号の後ろの版) を読む。gene: の欄を優先し、無ければ見出し全体から探す。"""
    m = RE_GENE_FIELD.search(header)
    if m:
        a = RE_ACC.search(m.group(1))
        if a:
            return a.group(1), None
    first = header.split()[0]
    a = RE_ACC.search(first)                      # 見出しの最初の語が Acc21658.1 の形
    if a:
        return a.group(1), a.group(2)
    a = RE_ACC.search(header)                     # [locus_tag=CEY00_Acc21658] など
    if a:
        return a.group(1), None
    return None, None


def aliases_of(old: str, header: str) -> list[str]:
    """もとの名前の別の書き方（版番号なし、lcl|…_cds_PSR95635.1_1 の中の番号、protein_id）。"""
    out = []
    def add(x):
        if x and x != old and x not in out:
            out.append(x)
    add(old.split(".")[0] if re.fullmatch(r"[A-Za-z_]+\d+\.\d+", old) else None)
    m = re.search(r"_(?:cds|rna)_([A-Za-z_]+\d+(?:\.\d+)?)_\d+$", old)
    if m:
        add(m.group(1))
        add(m.group(1).split(".")[0])
    p = RE_PROTEIN_ID.search(header)
    if p:
        add(p.group(1))
        add(p.group(1).split(".")[0])
    t = RE_TX_FIELD.search(header)
    if t:
        add(t.group(1))
    return out


def build_map(cdna: Path) -> tuple[OrderedDict, dict[str, str], list[str]]:
    """cDNA から、もとの名前 → (新しい名前, 遺伝子) を作る。"""
    by_gene: dict[str, list[tuple[str, str | None, str]]] = defaultdict(list)
    order: list[str] = []
    no_gene: list[str] = []
    for head, _ in read_fasta_headers_and_seqs(cdna):
        old = head.split()[0]
        g, ver = gene_of(head)
        if g is None:
            no_gene.append(old)
            continue
        if g not in by_gene:
            order.append(g)
        by_gene[g].append((old, ver, head))
    txmap: OrderedDict[str, dict] = OrderedDict()
    alias: dict[str, str] = {}
    for g in order:
        used = {v for _, v, _ in by_gene[g] if v}
        nxt = 1
        for old, ver, head in by_gene[g]:
            if ver and f"{g}.{ver}" not in {r["new"] for r in txmap.values()}:
                new = f"{g}.{ver}"
            else:
                while str(nxt) in used:
                    nxt += 1
                new = f"{g}.{nxt}"
                used.add(str(nxt))
            if old in txmap:
                sys.exit(f"cDNA に同じ名前が2回出てきます: {old}")
            al = aliases_of(old, head)
            txmap[old] = {"new": new, "gene": g, "aliases": al}
            for a in al:
                alias.setdefault(a, old)
    return txmap, alias, no_gene


def lookup(name: str, txmap: dict, alias: dict) -> str | None:
    """もとの名前（どの書き方でも）→ もとの名前。見つからなければ None。"""
    if name in txmap:
        return name
    if name in alias:
        return alias[name]
    base = name.split(".")[0]
    if base in txmap:
        return base
    if base in alias:
        return alias[base]
    return None


def rest_of(header: str) -> str:
    parts = header.split(maxsplit=1)
    rest = parts[1] if len(parts) > 1 else ""
    rest = re.sub(r"(?:^|\s)gene:\S+", "", rest)
    rest = re.sub(r"(?:^|\s)transcript:\S+", "", rest)
    return rest.strip()


def write_fasta(out: Path, records) -> tuple[int, int]:
    n = total = 0
    tmp = out.with_name(out.name + ".part")
    with gzip.open(tmp, "wt") as f:
        for head, seq in records:
            f.write(f">{head}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")
            n += 1
            total += len(seq)
    tmp.rename(out)
    return n, total


def convert_cdna(cdna: Path, out: Path, txmap: dict) -> tuple[int, int, int, int]:
    n_in = len_in = 0
    def gen():
        nonlocal n_in, len_in
        for head, seq in read_fasta_headers_and_seqs(cdna):
            n_in += 1
            len_in += len(seq)
            old = head.split()[0]
            r = txmap.get(old)
            if r is None:                      # 遺伝子の分からない転写産物は、名前を変えずに残す
                yield head, seq
                continue
            yield f"{r['new']} gene:{r['gene']} orig:{old} {rest_of(head)}".rstrip(), seq
    n_out, len_out = write_fasta(out, gen())
    return n_in, len_in, n_out, len_out


def convert_pep(pep: Path, out: Path, txmap: dict, alias: dict) -> tuple[int, int, int, int, list[str]]:
    n_in = len_in = 0
    miss: list[str] = []
    def gen():
        nonlocal n_in, len_in
        for head, seq in read_fasta_headers_and_seqs(pep):
            n_in += 1
            len_in += len(seq)
            old = head.split()[0]
            key = None
            t = RE_TX_FIELD.search(head)
            for cand in ([t.group(1)] if t else []) + [old] + aliases_of(old, head):
                key = lookup(cand, txmap, alias)
                if key:
                    break
            if key is None:
                g, _ = gene_of(head)
                miss.append(old)
                yield (f"{old} gene:{g} orig:{old} {rest_of(head)}".rstrip() if g else head), seq
                continue
            r = txmap[key]
            yield f"{r['new']} gene:{r['gene']} transcript:{r['new']} orig:{old} {rest_of(head)}".rstrip(), seq
    n_out, len_out = write_fasta(out, gen())
    return n_in, len_in, n_out, len_out, miss


def convert_gff3(gff: Path, out: Path, txmap: dict, alias: dict) -> tuple[int, int]:
    """9列目（属性）の中の名前を書き直す。CEY00_Acc → Acc、もとの転写産物・タンパク質の番号 → Acc….N。"""
    n_lines = n_changed = 0
    cache: dict[str, str] = {}

    def swap_token(m: re.Match) -> str:
        tok = m.group(0)
        if tok not in cache:
            key = lookup(tok, txmap, alias)
            cache[tok] = txmap[key]["new"] if key else tok
        return cache[tok]

    tmp = out.with_name(out.name + ".part")
    with opener(gff) as fi, gzip.open(tmp, "wt") as fo:
        for line in fi:
            n_lines += 1
            if line.startswith("#") or line.count("\t") < 8:
                fo.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            attr = cols[8]
            new = re.sub(r"CEY00_(Acc\d{5})", r"\1", attr)
            new = RE_TOKEN.sub(swap_token, new)
            if new != attr:
                n_changed += 1
                cols[8] = new
            fo.write("\t".join(cols) + "\n")
    tmp.rename(out)
    return n_lines, n_changed


def find_one(folder: Path, pattern: str) -> Path | None:
    hits = sorted(folder.glob(pattern))
    return hits[0] if hits else None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cdna")
    ap.add_argument("--pep")
    ap.add_argument("--gff3")
    ap.add_argument("--out", default=str(path("refs", "red5_acc")))
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    red5 = Path(path("refs", "red5"))
    cdna = Path(a.cdna) if a.cdna else find_one(red5, "*.cdna.all.fa.gz")
    pep = Path(a.pep) if a.pep else (None if a.cdna else find_one(red5, "*.pep.all.fa.gz"))
    gff = Path(a.gff3) if a.gff3 else (None if a.cdna else find_one(red5, "*.gff3.gz"))
    if cdna is None or not cdna.exists():
        sys.exit("Red5 の cDNA が見つかりません。先に python s0_names/01_download_refs.py を実行するか、--cdna で指定してください。")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    o_cdna, o_pep, o_gff = (out / f"{OUT_PREFIX}.cdna.all.fa.gz", out / f"{OUT_PREFIX}.pep.all.fa.gz",
                            out / f"{OUT_PREFIX}.gff3.gz")
    if o_cdna.exists() and (out / "tx_map.tsv").exists() and not a.force:
        log(f"あり: {out}（作り直すときは --force）")
        return

    log(f"cDNA を読んでいます: {cdna}")
    txmap, alias, no_gene = build_map(cdna)
    genes = {r["gene"] for r in txmap.values()}
    per_gene = Counter(r["gene"] for r in txmap.values())
    multi = sum(1 for c in per_gene.values() if c > 1)
    if not txmap:
        sys.exit("cDNA の見出しから Acc 番号（gene:CEY00_Acc… や [locus_tag=CEY00_Acc…]）が1つも読めませんでした。"
                 "見出しの例: " + next(iter(read_fasta_headers_and_seqs(cdna)))[0][:200])
    lines = []
    n_in, len_in, n_out, len_out = convert_cdna(cdna, o_cdna, txmap)
    lines.append(f"cDNA      : {n_in} 本 → {n_out} 本、塩基の合計 {len_in} → {len_out}"
                 f"（Acc 番号が付いたもの {len(txmap)} 本・{len(genes)} 遺伝子、付かなかったもの {len(no_gene)} 本）")
    if (n_in, len_in) != (n_out, len_out):
        sys.exit("cDNA の本数か長さが変わりました。止めます。")
    if pep and pep.exists():
        n_in, len_in, n_out, len_out, miss = convert_pep(pep, o_pep, txmap, alias)
        lines.append(f"タンパク質: {n_in} 本 → {n_out} 本、アミノ酸の合計 {len_in} → {len_out}"
                     f"（cDNA の転写産物に結べなかったもの {len(miss)} 本{'、例 ' + ', '.join(miss[:3]) if miss else ''}）")
        if (n_in, len_in) != (n_out, len_out):
            sys.exit("タンパク質の本数か長さが変わりました。止めます。")
    else:
        lines.append("タンパク質: 指定なし（作らない）")
    if gff and gff.exists():
        n_lines, n_changed = convert_gff3(gff, o_gff, txmap, alias)
        lines.append(f"gff3      : {n_lines} 行のうち {n_changed} 行の名前を書き直した")
    else:
        lines.append("gff3      : 指定なし（作らない）")

    with open(out / "tx_map.tsv", "w", encoding="utf-8") as f:
        f.write("old_id\tnew_id\tgene\taliases\n")
        for old, r in txmap.items():
            f.write(f"{old}\t{r['new']}\t{r['gene']}\t{';'.join(r['aliases'])}\n")
    with open(out / "tx2gene.tsv", "w", encoding="utf-8") as f:
        for r in txmap.values():
            f.write(f"{r['new']}\t{r['gene']}\n")
    ex = next(iter(txmap.items()))
    lines.append(f"例        : {ex[0]} → {ex[1]['new']}（遺伝子 {ex[1]['gene']}）")
    lines.append(f"複数の転写産物を持つ遺伝子: {multi}")
    (out / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    for s in lines:
        log(s)
    log(f"完了 → {out}")


if __name__ == "__main__":
    main()
