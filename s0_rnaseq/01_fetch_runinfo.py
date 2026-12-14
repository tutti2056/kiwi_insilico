"""解析2・3-1：各データのラン（シーケンスファイル）情報を ENA から取る。

使い方: python s0_rnaseq/01_fetch_runinfo.py [データ名 ...]   （省略すると全部）
出力  : metadata/<データ名>_runs.tsv

ENA の Portal API（filereport）を使います。DDBJ（DRX）・NCBI（SRR, PRJNA）の
データも ENA から取れます。NGDC（PRJCA…）は取れないので手順を表示します。
"""
from __future__ import annotations

import csv
import io
import sys
import urllib.parse
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import load_config, log, path  # noqa: E402

FIELDS = ["run_accession", "experiment_accession", "sample_accession", "secondary_sample_accession",
          "study_accession", "sample_title", "experiment_title", "library_layout", "library_name",
          "instrument_model", "read_count", "fastq_ftp", "fastq_md5", "fastq_bytes"]
# 試料の条件が sample_title ではなく BioSample の属性（isolate など）にしか書かれていない研究がある（P9 など）。
# 取れれば取り、API が受け付けなければ上の基本の列だけで取り直す。
EXTRA = ["sample_alias", "sample_description", "isolate", "cultivar"]
API = "https://www.ebi.ac.uk/ena/portal/api/filereport?"


def filereport(acc: str) -> list[dict]:
    for fields in (FIELDS + EXTRA, FIELDS):
        q = {"accession": acc, "result": "read_run", "fields": ",".join(fields), "format": "tsv", "download": "false"}
        try:
            with urllib.request.urlopen(API + urllib.parse.urlencode(q), timeout=120) as r:
                txt = r.read().decode()
            return list(csv.DictReader(io.StringIO(txt), delimiter="\t"))
        except urllib.error.HTTPError as e:
            if fields is FIELDS:
                raise
            log(f"{acc}: 追加の列（{','.join(EXTRA)}）が受け付けられないので、基本の列だけで取り直します（{e.code}）")
    return []


def main() -> None:
    ds = load_config("datasets.yaml")["datasets"]
    names = sys.argv[1:] or list(ds)
    for name in names:
        d = ds[name]
        if d["source"] == "tables":
            log(f"{name}: 生データの無い研究です。補足表を s0_rnaseq/06_import_tables.py で取り込みます。")
            continue
        if d["source"] != "ENA":
            log(f"{name}: {d['source']} のデータです。README「NGDCからの取得」の手順で FASTQ を "
                f"data_raw/{name}/ に置き、metadata/{name}_runs.tsv を手で作ってください（列: run_accession, sample_title, fastq_1, fastq_2）。")
            continue
        rows, seen = [], set()
        for acc in d["accessions"]:
            for r in filereport(acc):
                if r["run_accession"] not in seen:
                    seen.add(r["run_accession"])
                    rows.append(r)
        keep = set(d.get("keep_samples") or [])
        if keep:
            rows = [r for r in rows if r["secondary_sample_accession"] in keep or r["sample_accession"] in keep]
        if not rows:
            log(f"{name}: ランが見つかりません（番号を確認）")
            continue
        out = path("metadata", f"{name}_runs.tsv")
        with open(out, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS + [k for k in EXTRA if k in rows[0]], delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        layouts = sorted({r["library_layout"] for r in rows})
        log(f"{name}: {len(rows)} ラン（{'/'.join(layouts)}）→ {out}")


if __name__ == "__main__":
    main()
