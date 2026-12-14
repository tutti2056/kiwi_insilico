"""解析1-4：BAM の名前対応表と、矛盾の一覧を作る。

入力（03 までの出力）
  work/s0_names/red5_bam.faa, red5bam_vs_tair.tsv, queries_vs_red5.tsv, queries_status.tsv
  work/s0_names/red5_vs_hongyang.tsv, hongyang_vs_red5.tsv（あれば）
  refs/red5/*.gff3.gz（染色体上の位置。名前を付ける順番に使う）
  config/synonym_claims.tsv（「この2つは同じ遺伝子」という論文の主張）
出力（results/s0_names/）
  bam_name_table.tsv     … Red5 の BAM 遺伝子1つにつき1行。統一名の案、近いシロイヌナズナBAM、各論文での呼び名
  paper_name_mapping.tsv … 論文中の名前1つにつき1行。どの Red5 遺伝子か、配列一致率、確からしさ
  conflicts.md           … 名前の矛盾と、論文の主張が配列で支持されるか
"""
from __future__ import annotations

import csv
import glob
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import load_config, log, open_text, path, read_fasta, strip_version  # noqa: E402

COLS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]


def read_hits(p: Path) -> list[dict]:
    if not p.exists():
        return []
    out = []
    for line in open(p, encoding="utf-8"):
        c = line.rstrip("\n").split("\t")
        if len(c) < 8:
            continue
        d = dict(zip(COLS, c))
        for k in ("pident", "evalue", "bitscore"):
            d[k] = float(d[k])
        for k in ("length", "qlen", "slen"):
            d[k] = int(d[k])
        d["qcov"] = d["length"] / d["qlen"]
        out.append(d)
    return out


def best_by_query(hits: list[dict]) -> dict[str, dict]:
    best: dict[str, dict] = {}
    for h in hits:
        q = h["qseqid"]
        if q not in best or h["bitscore"] > best[q]["bitscore"]:
            best[q] = h
    return best


def gene_positions(gff: str | None) -> dict[str, tuple[str, int]]:
    pos: dict[str, tuple[str, int]] = {}
    if not gff:
        return pos
    with open_text(gff) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            attrs = dict(a.split("=", 1) for a in c[8].strip().split(";") if "=" in a)
            gid = strip_version(attrs.get("ID", ""))   # gene:CEY00_Acc00001 → Acc00001
            if gid:
                pos[strip_version(gid)] = (c[0], int(c[3]))
    return pos


def confidence(h: dict | None, id_given: bool) -> str:
    if h is None:
        return "対応なし"
    if id_given and h["pident"] >= 99.5:
        return "IDで一致"
    if h["pident"] >= 98 and h["qcov"] >= 0.9:
        return "配列がほぼ同一（同じ遺伝子）"
    if h["pident"] >= 90 and h["qcov"] >= 0.8:
        return "よく似る（品種差か近い重複遺伝子。系統樹で確認）"
    return "似ていない（別の遺伝子の可能性が高い）"


def main() -> None:
    cfg = load_config()
    W = path(cfg["paths"]["work"], "s0_names", "x").parent
    R = path(cfg["paths"]["results"], "s0_names", "x").parent
    refs = path(cfg["paths"]["refs"], "x").parent

    bam = read_fasta(W / "red5_bam.faa")
    if not bam:
        sys.exit("work/s0_names/red5_bam.faa がありません。03 を先に実行してください。")
    gffs = glob.glob(str(refs / "red5" / "*.gff3.gz"))
    pos = gene_positions(gffs[0] if gffs else None)

    # 近いシロイヌナズナBAM
    at_best = best_by_query(read_hits(W / "red5bam_vs_tair.tsv"))

    # 統一名の案：近い AtBAM ごとに、染色体上の順で a, b, c ... を付ける
    # （論文で既に使われている .1 .2 ... と混ざらないよう、あえて英小文字にする）
    groups: dict[str, list[str]] = defaultdict(list)
    for g in bam:
        at = at_best.get(g, {}).get("sseqid", "AtBAM?")
        groups[at].append(g)
    proposed = {}
    for at, gs in groups.items():
        gs.sort(key=lambda g: pos.get(strip_version(g), ("~", 0)))
        base = at.replace("At", "Ac")
        for i, g in enumerate(gs, 1):  # noqa: B007
            proposed[g] = base if len(gs) == 1 else f"{base}{'abcdefghijklmnopqrstuvwxyz'[i - 1] if i <= 26 else '_' + str(i)}"

    # Hongyang との相互ベストヒット
    r2h = best_by_query(read_hits(W / "red5_vs_hongyang.tsv"))
    h2r = best_by_query(read_hits(W / "hongyang_vs_red5.tsv"))
    rbh = {r: h["sseqid"] for r, h in r2h.items() if h2r.get(h["sseqid"], {}).get("sseqid") == r}

    # 論文の名前 → Red5
    status = {}
    stp = W / "queries_status.tsv"
    if stp.exists():
        status = {r["key"]: r for r in csv.DictReader(open(stp, encoding="utf-8"), delimiter="\t")}
    q_best = best_by_query(read_hits(W / "queries_vs_red5.tsv"))
    mapping = []
    for key, st in status.items():
        h = q_best.get(key)
        red5 = strip_version(h["sseqid"]) if h else ""
        # Achn 番号は、Red5 への最良ヒットに加えて相互ベストヒットでも確認
        rbh_ok = ""
        if st["id_type"] == "hongyang_v1" and red5:
            rbh_ok = "相互ベストヒット" if rbh.get(red5) == st["id"] else "相互ではない"
        conf = confidence(h, st["id_type"] == "red5") if st["got"] == "yes" else "配列なし（" + st["how"] + "）"
        mapping.append({
            "paper": st["paper"], "name_in_paper": st["name"], "id_in_paper": st["id"],
            "red5_gene": red5, "is_BAM_family": "yes" if red5 and any(strip_version(b) == red5 for b in bam) else ("" if not red5 else "no"),
            "proposed_name": next((proposed[b] for b in bam if strip_version(b) == red5), ""),
            "pident": f"{h['pident']:.1f}" if h else "", "qcov": f"{h['qcov']:.2f}" if h else "",
            "confidence": conf, "hongyang_check": rbh_ok,
        })
    with open(R / "paper_name_mapping.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(mapping[0].keys()) if mapping else ["paper"], delimiter="\t")
        w.writeheader()
        w.writerows(mapping)

    # 遺伝子ごとの表
    names_by_gene: dict[str, list[str]] = defaultdict(list)
    for m in mapping:
        if m["red5_gene"] and m["confidence"].startswith(("IDで", "配列がほぼ")):
            names_by_gene[m["red5_gene"]].append(f"{m['paper']}:{m['name_in_paper']}")
    rows = []
    for g in sorted(bam, key=lambda g: (proposed[g], g)):
        gg = strip_version(g)
        a = at_best.get(g)
        chrom, start = pos.get(gg, ("", ""))
        rows.append({
            "red5_gene": gg, "chrom": chrom, "start": start, "length_aa": len(bam[g]),
            "closest_At": a["sseqid"] if a else "", "pident_At": f"{a['pident']:.1f}" if a else "",
            "proposed_name": proposed[g], "hongyang_v1_RBH": rbh.get(gg, rbh.get(g, "")),
            "names_in_papers": "; ".join(names_by_gene.get(gg, [])),
            "n_names": len(set(n.split(":", 1)[1] for n in names_by_gene.get(gg, []))),
        })
    with open(R / "bam_name_table.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # 矛盾の一覧
    lines = ["# BAM の名前の矛盾\n"]
    lines.append("## 1. 同じ遺伝子が論文ごとに別の名前で呼ばれているもの\n")
    for r in rows:
        if r["n_names"] >= 2:
            lines.append(f"- **{r['red5_gene']}**（統一名の案: {r['proposed_name']}、近いシロイヌナズナ: {r['closest_At']}）: {r['names_in_papers']}")
    lines.append("\n## 2. 同じ名前が論文ごとに別の遺伝子を指しているもの\n")
    by_name: dict[str, set] = defaultdict(set)
    for m in mapping:
        # 1節・3節と同じく、IDで一致か配列がほぼ同一のものだけを数える（似ていないヒットで偽の矛盾を出さない）
        if m["red5_gene"] and m["confidence"].startswith(("IDで", "配列がほぼ")):
            nm = m["name_in_paper"].replace("Ad", "").replace("Ac", "").replace("Aa", "")
            by_name[nm].add((m["red5_gene"], m["paper"]))
    for nm, s in sorted(by_name.items()):
        genes = {g for g, _ in s}
        if len(genes) >= 2:
            lines.append(f"- **{nm}**: " + "、".join(f"{p}→{g}" for g, p in sorted(s)))
    lines.append("\n## 3. 論文の「同じ遺伝子」という主張は配列で支持されるか\n")
    # 名前は「論文:名前」（例 P6:BAM3.3）で区別する。同じ名前でも論文が違えば別の遺伝子を指しうるため
    gene_of_name: dict[str, set] = defaultdict(set)
    papers_of_name: dict[str, set] = defaultdict(set)
    for m in mapping:
        if m["red5_gene"] and m["confidence"].startswith(("IDで", "配列がほぼ")):
            gene_of_name[f"{m['paper']}:{m['name_in_paper']}"].add(m["red5_gene"])
        papers_of_name[m["name_in_paper"]].add(m["paper"])

    def lookup(nm: str) -> tuple[set, str]:
        if ":" in nm:
            return gene_of_name.get(nm, set()), ""
        ps = papers_of_name.get(nm, set())
        if len(ps) > 1:
            return set(), f"（{nm} は {'・'.join(sorted(ps))} で使われているので「論文:名前」で書いてください）"
        return (gene_of_name.get(f"{next(iter(ps))}:{nm}", set()) if ps else set()), ""

    with open(path("config", "synonym_claims.tsv"), encoding="utf-8") as f:
        for c in csv.DictReader(f, delimiter="\t"):
            (a, na), (b, nb) = lookup(c["name_a"]), lookup(c["name_b"])
            if na or nb:
                lines.append(f"- {c['source']} の主張「{c['name_a']} = {c['name_b']}」: 判定できない{na}{nb}")
                continue
            if not a or not b:
                verdict = "判定できない（どちらかの配列・IDが無い）"
            elif a & b:
                verdict = f"支持される（{', '.join(sorted(a & b))}）"
            else:
                verdict = f"支持されない（{c['name_a']}={','.join(sorted(a))}、{c['name_b']}={','.join(sorted(b))}）"
            lines.append(f"- {c['source']} の主張「{c['name_a']} = {c['name_b']}」: {verdict}")
    lines.append("\n## 4. 配列が無くて対応が決まらない名前（論文の補足資料からIDを探して config/paper_gene_ids.tsv に記入）\n")
    for m in mapping:
        if m["confidence"].startswith("配列なし"):
            lines.append(f"- {m['paper']} {m['name_in_paper']}")
    (R / "conflicts.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"完了: {R}/bam_name_table.tsv, paper_name_mapping.tsv, conflicts.md")


if __name__ == "__main__":
    main()
