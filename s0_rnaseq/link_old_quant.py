"""前の解析の salmon の結果（試料ごとのフォルダ）を、このプロジェクトの置き場所に取り込む。

使い方: python s0_rnaseq/link_old_quant.py <データ名> <前の結果のフォルダ> [--copy] [--allow-partial]
  例  : python s0_rnaseq/link_old_quant.py P21 ~/old_project/quant/asiche2018
前提  : 01（ラン情報）と 02（試料の条件表）を先に実行しておく。

すること
  1. 前の結果のフォルダ名（SRR/DRR・SRX/DRX・SAMN のどれでもよい）を、ラン番号に対応づける。
  2. 次を確かめ、問題があれば取り込まない。
     - 実験番号（DRX など）で落とした試料で、その実験に複数のランがある
       → 前のコードは最初のファイルしか定量していないので、試料の一部しか入っていない
     - 転写産物の名前が、このプロジェクトの Red5（refs/red5_acc の cDNA）と合わない。
       PSR 番号など GenBank の名前で定量してあれば、refs/red5_acc/tx_map.tsv で Acc の名前に直して取り込む
       （転写産物の数が参照と同じとき。もとの quant.sf は quant.orig.sf に残す）
     - 条件表の試料の一部しか見つからない（同じデータの中で前の結果と新しい定量を混ぜないため。
       --allow-partial で取り込むが、勧めない）
     - 対の読み（PAIRED）の試料が、片側の読みだけで定量されている（またはその逆）。salmon が残した
       cmd_info.json（どのファイルをどう読ませたか）と lib_format_counts.json で確かめる。
       以前の 04_trim_quant.sh には、条件表の空欄で列がずれ、対の読みをリード2だけで定量するバグがあった
     - 試料によって salmon の索引（参照）が違う
     確かめた内容は metadata/<データ名>_old_quant_check.tsv に書く。
  3. work/quant/<データ名>/<ラン番号>/ にリンク（--copy または名前を書き直すときはコピー）する。
     quant.sf と aux_info/ が必要（aux_info はマッピング率の確認に使う）。
"""
from __future__ import annotations

import csv
import gzip
import json
import shutil
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import log, path  # noqa: E402


def red5_transcripts() -> set[str] | None:
    """このプロジェクトの参照（Acc 番号に書き直した Red5）の転写産物の名前。"""
    cdna = sorted(Path(path("refs", "red5_acc")).glob("*.cdna.all.fa.gz"))
    if not cdna:
        return None
    ids = set()
    with gzip.open(cdna[0], "rt") as f:
        for line in f:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def load_tx_map() -> tuple[dict, dict] | None:
    """refs/red5_acc/tx_map.tsv（もとの名前 → Acc の名前）。01b が作る。"""
    p = Path(path("refs", "red5_acc", "tx_map.tsv"))
    if not p.exists():
        return None
    txmap, alias = {}, {}
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        txmap[r["old_id"]] = r["new_id"]
        for a in filter(None, (r.get("aliases") or "").split(";")):
            alias.setdefault(a, r["old_id"])
    return txmap, alias


def to_acc(name: str, txmap: dict, alias: dict) -> str | None:
    """前の結果の転写産物の名前（PSR95635、PSR95635.1、lcl|…_cds_PSR95635.1_1 など）→ Acc の名前。"""
    for k in (name, name.split(".")[0]):
        if k in txmap:
            return txmap[k]
        if k in alias:
            return txmap[alias[k]]
    return None


def copy_renamed(src: Path, dest: Path, txmap: dict, alias: dict) -> tuple[int, int]:
    """結果のフォルダをコピーし、quant.sf の Name 列を Acc の名前に書き直す。もとの quant.sf は quant.orig.sf に残す。"""
    shutil.copytree(src, dest, symlinks=False)
    q = dest / "quant.sf"
    lines = q.read_text().splitlines()
    out, n_miss, seen = [lines[0]], 0, set()
    for line in lines[1:]:
        cols = line.split("\t")
        new = to_acc(cols[0], txmap, alias)
        if new is None:
            n_miss += 1
            new = cols[0]
        if new in seen:
            sys.exit(f"{src}: 書き直すと同じ名前が2つになります（{new}）。参照の版が違う可能性があるので止めます。")
        seen.add(new)
        out.append("\t".join([new] + cols[1:]))
    (dest / "quant.orig.sf").write_text("\n".join(lines) + "\n")
    q.write_text("\n".join(out) + "\n")
    return len(lines) - 1, n_miss


def salmon_record(d: Path) -> dict:
    """salmon の結果のフォルダから、定量のしかたの記録を読む。"""
    def load(p: Path) -> dict:
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {}
    cmd, meta, lib = load(d / "cmd_info.json"), load(d / "aux_info" / "meta_info.json"), load(d / "lib_format_counts.json")
    as_list = lambda v: [] if v in (None, "") else (v if isinstance(v, list) else [v])  # noqa: E731
    m1, m2, un = as_list(cmd.get("mates1")), as_list(cmd.get("mates2")), as_list(cmd.get("unmatedReads"))
    fmt = lib.get("expected_format") or ",".join(meta.get("library_types") or [])
    if cmd:
        how = "PAIRED" if (m1 and m2) else ("SINGLE" if un else "")
    else:
        how = ""
    if not how and fmt:                     # cmd_info.json が無いときは、ライブラリの型（I… = 対）で判断する
        how = "PAIRED" if fmt.startswith("I") else "SINGLE"
    return {"has_cmd_info": bool(cmd), "quantified_as": how, "files": ";".join(Path(x).name for x in (m1 + m2 + un)),
            "lib_format": fmt, "salmon_version": cmd.get("salmon_version") or meta.get("salmon_version", ""),
            "index": cmd.get("index", ""), "percent_mapped": meta.get("percent_mapped", ""),
            "num_processed": meta.get("num_processed", "")}


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    name, old = args[0], Path(args[1]).expanduser()
    copy, partial = "--copy" in sys.argv, "--allow-partial" in sys.argv
    skip_layout = "--skip-layout-check" in sys.argv
    runs = list(csv.DictReader(open(path("metadata", f"{name}_runs.tsv"), encoding="utf-8"), delimiter="\t"))
    ss = list(csv.DictReader(open(path("metadata", f"{name}_samplesheet.tsv"), encoding="utf-8"), delimiter="\t"))
    want = [r["sample"] for r in ss if r["group"] != "要確認"]
    layout_of = {r["sample"]: r.get("layout", "") for r in ss}
    n_runs_per_exp = Counter(r["experiment_accession"] for r in runs)
    alias: dict[str, tuple[str, str]] = {}       # 番号 → (ラン番号, どの番号で当たったか)
    for r in runs:
        for k in ("run_accession", "experiment_accession", "sample_accession", "secondary_sample_accession"):
            if r.get(k):
                alias.setdefault(r[k], (r["run_accession"], k))

    found: dict[str, Path] = {}
    problems = []
    for d in sorted(p for p in old.iterdir() if (p / "quant.sf").is_file()):
        if d.name not in alias:
            problems.append(f"{d.name}: このデータのラン情報に無い番号（飛ばします）")
            continue
        run, kind = alias[d.name]
        if kind != "run_accession":
            exp = next(r["experiment_accession"] for r in runs if r["run_accession"] == run)
            if n_runs_per_exp[exp] > 1:
                problems.append(f"{d.name}: 実験 {exp} にランが {n_runs_per_exp[exp]} 本ある。前のコードは最初の1本しか定量していない（飛ばします）")
                continue
        if not (d / "aux_info" / "meta_info.json").is_file():
            problems.append(f"{d.name}: aux_info/meta_info.json が無い（マッピング率が確認できないが、取り込みます）")
        found[run] = d

    if not found:
        sys.exit("取り込める結果がありませんでした。\n" + "\n".join(problems))

    # 転写産物の名前の確認（最初の1試料の先頭 2000 行）
    ref = red5_transcripts()
    sample_q = next(iter(found.values())) / "quant.sf"
    with open(sample_q) as f:
        next(f)
        names = [line.split("\t")[0] for _, line in zip(range(2000), f)]
    rename = None                                  # PSR などの名前を Acc に直して取り込むとき (txmap, alias)
    if ref is None:
        sys.exit("refs/red5_acc/ がありません。先に python s0_names/01_download_refs.py と "
                 "python s0_names/01b_acc_reference.py を実行してください（名前の確認に使います）。")
    hit = sum(n in ref for n in names) / len(names)
    log(f"転写産物の名前の一致（Acc の名前）：{hit:.0%}")
    if hit < 0.95:
        tm = load_tx_map()
        hit_old = sum(to_acc(n, *tm) is not None for n in names) / len(names) if tm else 0.0
        log(f"  もとの名前（PSR 番号など）として読むと：{hit_old:.0%}")
        if hit_old >= 0.95:
            rename = tm
            n_ref = len(ref)
            with open(sample_q) as f:
                n_old = sum(1 for _ in f) - 1
            log(f"  → Acc の名前に書き直して取り込みます（コピーします）。転写産物の数：前の結果 {n_old}、参照 {n_ref}")
            if n_old != n_ref:
                sys.exit("前の結果と参照で転写産物の数が違います。Red5 の別の注釈の版で定量した可能性があるので、"
                         "取り込まずに定量し直すか、前に使った参照の cDNA から\n"
                         "  python s0_names/01b_acc_reference.py --cdna <前の cDNA> --force\n"
                         "で refs/red5_acc/ を作り直してください（その場合は全データをその参照で定量し直します）。")
        else:
            sys.exit("前の結果の転写産物の名前が、このプロジェクトの Red5 と合いません。"
                     "別の版の Red5 で定量した可能性があるので、取り込まずに定量し直してください。\n"
                     f"  前の結果の例: {names[:3]}\n  このプロジェクトの例: {sorted(ref)[:3]}")

    missing = [s for s in want if s not in found]
    if missing and not partial:
        sys.exit(f"条件表の {len(want)} 試料のうち {len(missing)} 試料が前の結果に無い（例 {missing[:5]}）。\n"
                 "同じデータの中で前の結果と新しい定量を混ぜないよう、取り込みを止めました。"
                 "全部を新しく定量するか、承知の上なら --allow-partial を付けてください。")

    # 定量のしかたの確認（対の読みを片側だけで数えていないか、参照がそろっているか）
    rows, bad, unknown = [], [], []
    for run, src in found.items():
        if run not in want:
            continue
        rec = salmon_record(src)
        exp = layout_of.get(run, "")
        ok = (rec["quantified_as"] == exp) if rec["quantified_as"] and exp else None
        note = ""
        if ok is False:
            only2 = exp == "PAIRED" and rec["files"] and all(f.split(".")[0].endswith("_2") for f in rec["files"].split(";"))
            note = "リード2だけで定量されている" if only2 else f"条件表は {exp} だが {rec['quantified_as']} として定量されている"
            bad.append(f"{run}: {note}（{rec['files'] or rec['lib_format']}）")
        elif ok is None:
            note = "定量のしかたの記録が無く、確かめられない"
            unknown.append(run)
        try:
            if rec["percent_mapped"] != "" and float(rec["percent_mapped"]) < 30:
                note = (note + "。" if note else "") + "マッピング率が 30% 未満"
        except ValueError:
            pass
        rows.append({"run": run, "layout_in_samplesheet": exp, **rec, "ok": {True: "yes", False: "no", None: "?"}[ok], "note": note})
    chk = Path(path("metadata", f"{name}_old_quant_check.tsv"))
    if rows:
        with open(chk, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        log(f"定量のしかたの確認 → {chk}")
        vers = sorted({r["salmon_version"] for r in rows if r["salmon_version"]})
        log(f"  salmon の版: {', '.join(vers) or '不明'}、マッピング率: "
            + ", ".join(f"{r['run']} {float(r['percent_mapped']):.0f}%" for r in rows if r["percent_mapped"] != "")[:400])
    if bad:
        sys.exit("前の結果に、条件表と違う読み方で定量された試料があります。取り込まずに、このデータは定量し直してください。\n  "
                 + "\n  ".join(bad[:20]))
    if unknown and not skip_layout:
        sys.exit(f"{len(unknown)} 試料で、対の読みか片側かの記録（cmd_info.json・lib_format_counts.json）が見つかりません"
                 f"（例 {unknown[:5]}）。確かめられないので取り込みを止めました。"
                 "別の方法で確かめた上なら --skip-layout-check を付けてください。")
    idx = {r["index"] for r in rows if r["index"]}
    if len(idx) > 1:
        sys.exit("試料によって salmon の索引（参照）が違います。同じデータの中で参照が混ざるので、取り込みを止めました。\n  "
                 + "\n  ".join(sorted(idx)[:5]))

    dest_root = Path(path("work", "quant", name))
    dest_root.mkdir(parents=True, exist_ok=True)
    n = 0
    for run, src in found.items():
        if run not in want:
            continue
        dest = dest_root / run
        if dest.exists() or dest.is_symlink():
            log(f"  あり: {dest}（そのまま）")
            continue
        if rename:
            n_tx, n_miss = copy_renamed(src, dest, *rename)
            if n_miss:
                log(f"  {run}: {n_tx} 本のうち {n_miss} 本は Acc の名前に直せず、もとの名前のまま")
        elif copy:
            shutil.copytree(src, dest)
        else:
            dest.symlink_to(src.resolve(), target_is_directory=True)
        n += 1
    for p in problems:
        log("  ※ " + p)
    how = "Acc の名前に書き直してコピー" if rename else ("コピー" if copy else "リンク")
    log(f"{name}: {n} 試料を取り込みました → {dest_root}（{how}）")
    log("次は bash s0_rnaseq/run.sh <スレッド数> " + name + "（定量済みの試料はダウンロードも定量も飛ばします）")


if __name__ == "__main__":
    main()
