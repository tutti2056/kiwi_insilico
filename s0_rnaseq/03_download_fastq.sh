#!/usr/bin/env bash
# 解析2・3-3：samplesheet の試料の FASTQ を取る。取り方は2つ。
#
#   prefetch（既定）: NCBI SRA から prefetch で .sra を落とし、vdb-validate で壊れていないか確かめ、
#                     fasterq-dump で FASTQ に直して pigz で圧縮する。DRR（DDBJ）・SRR（NCBI）のどちらも取れる。
#   ena             : ENA の FTP から wget で FASTQ（.fastq.gz）を直接落とし、md5 で確かめる（以前の方法）。
#
# 使い方: bash s0_rnaseq/03_download_fastq.sh <データ名> [同時に処理する試料の数=2] [prefetch|ena]
#   取り方を省くと config/config.yaml の download_method（無ければ prefetch）を使う。
#   fasterq-dump と pigz が使うスレッド数は環境変数 FQ_THREADS（既定 4）。run.sh はスレッド数から自動で決める。
# 例    : bash s0_rnaseq/03_download_fastq.sh P21
#         FQ_THREADS=8 bash s0_rnaseq/03_download_fastq.sh P9 2 prefetch
# 置き場: data_raw/<データ名>/（<ラン>_1.fastq.gz・<ラン>_2.fastq.gz、片側だけの読みは <ラン>.fastq.gz）
#
# 途中で止まっても、もう一度実行すれば、できあがった FASTQ は飛ばして続きから取る。
# 定量済み（work/quant/<データ名>/<試料>/quant.sf がある）の試料は取らない。
#
# ディスクの目安（prefetch）：1試料の作業中は .sra ＋ 圧縮前の FASTQ（.sra の3〜4倍）が要る。
# 圧縮が終わると .sra は消す（config.yaml の keep_sra: true なら残す）。
set -euo pipefail
cd "$(dirname "$0")/.."
NAME=$1
J=${2:-2}
METHOD=${3:-$(python -c "import yaml; print((yaml.safe_load(open('config/config.yaml', encoding='utf-8')) or {}).get('download_method', 'prefetch'))" 2>/dev/null || echo prefetch)}
KEEP_SRA=$(python -c "import yaml; print(str((yaml.safe_load(open('config/config.yaml', encoding='utf-8')) or {}).get('keep_sra', False)).lower())" 2>/dev/null || echo false)
export FQ_THREADS=${FQ_THREADS:-4} KEEP_SRA
SS=metadata/${NAME}_samplesheet.tsv
[[ -s $SS ]] || { echo "$SS がありません（01・02 を先に）"; exit 1; }
OUT=data_raw/$NAME
mkdir -p "$OUT"

case "$METHOD" in
# ------------------------------------------------------------------ prefetch
prefetch)
  for tool in prefetch vdb-validate fasterq-dump pigz; do
    command -v "$tool" >/dev/null || { echo "$tool が見つかりません（mamba env update -f environment.yml）"; exit 1; }
  done
  # 取る試料：ラン番号、条件表の layout と FASTQ の置き場
  python - "$SS" "$NAME" > "$OUT/download_list.tsv" <<'PY'
import csv, os, sys
for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"):
    q = f"work/quant/{sys.argv[2]}/{r['sample']}/quant.sf"
    if os.path.exists(q) and os.path.getsize(q) > 0:
        continue
    print("\t".join([r["sample"], r.get("layout", ""), r.get("fastq_1", ""), r.get("fastq_2", "") or "-"]))
PY
  pf() {
    run=$1; layout=$2; dest1=$3; dest2=$4
    [[ $dest2 == "-" ]] && dest2=""
    out=$(dirname "$dest1")
    if [[ -s $dest1 && ( -z $dest2 || -s $dest2 ) ]]; then echo "あり: $run"; return 0; fi
    # 1) .sra を落とす（--max-size u：既定の 20GB の上限を外す。途中まで落ちていれば続きから）
    prefetch --max-size u --output-directory "$out/sra" "$run" > "$out/sra_${run}.log" 2>&1 \
      || { echo "prefetch に失敗: $run（$out/sra_${run}.log）"; return 1; }
    sra=$(ls "$out/sra/$run/$run.sra" "$out/sra/$run/$run.sralite" 2>/dev/null | head -1 || true)
    [[ -n $sra ]] || { echo ".sra が見つかりません: $run（$out/sra_${run}.log）"; return 1; }
    [[ $sra == *.sralite ]] && echo "注意: $run は SRA Lite（読みの質の値が一定）。salmon の定量には影響しないが、fastp の質による削りは効かない"
    # 2) 壊れていないか確かめる（ENA の md5 の代わり）
    vdb-validate "$sra" >> "$out/sra_${run}.log" 2>&1 \
      || { echo "vdb-validate で壊れていると出ました: $run（消しました。もう一度実行してください）"; rm -rf "$out/sra/$run"; return 1; }
    # 3) FASTQ に直す（--split-3：対の読みは _1・_2 に、相手のいない読みは <ラン>.fastq に分ける）
    tmp="$out/tmp_$run"; mkdir -p "$tmp"
    fasterq-dump --split-3 --threads "$FQ_THREADS" --temp "$tmp" --outdir "$tmp" "$sra" >> "$out/sra_${run}.log" 2>&1 \
      || { echo "fasterq-dump に失敗: $run（$out/sra_${run}.log）"; rm -rf "$tmp"; return 1; }
    if [[ -s $tmp/${run}_1.fastq ]]; then
      got=PAIRED; src1=$tmp/${run}_1.fastq; src2=$tmp/${run}_2.fastq
      rm -f "$tmp/$run.fastq"                       # 相手のいない読みは使わない
    else
      got=SINGLE; src1=$tmp/$run.fastq; src2=""
    fi
    if [[ $got != "$layout" ]]; then
      echo "条件表の layout（$layout）と実際（$got）が違います: $run。条件表を確かめてください"; rm -rf "$tmp"; return 1
    fi
    # 4) 圧縮して置き場に移す（途中で止まっても壊れたファイルが残らないよう、.part に書いてから名前を変える）
    for pair in "$src1:$dest1" "$src2:$dest2"; do
      s=${pair%%:*}; d=${pair#*:}
      [[ -n $s ]] || continue
      pigz -p "$FQ_THREADS" -c "$s" > "$d.part" && mv "$d.part" "$d"
    done
    rm -rf "$tmp"
    [[ $KEEP_SRA == true ]] || rm -rf "$out/sra/$run"
    echo "取得: $run（$got）"
  }
  export -f pf
  xargs -P "$J" -L 1 bash -c 'pf "$0" "$1" "$2" "$3"' < "$OUT/download_list.tsv"
  ;;
# ------------------------------------------------------------------ ena
ena)
  python - "$SS" "$NAME" > "$OUT/download_list.tsv" <<'PY'
import csv, os, sys
for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"), delimiter="\t"):
    # 定量済み（work/quant/<データ名>/<試料>/quant.sf がある）の試料は落とさない
    q = f"work/quant/{sys.argv[2]}/{r['sample']}/quant.sf"
    if os.path.exists(q) and os.path.getsize(q) > 0:
        continue
    for i in ("1", "2"):
        url, dest, md5 = r.get("url_" + i, ""), r.get("fastq_" + i, ""), r.get("md5_" + i, "")
        if url and dest:
            if not url.startswith(("http", "ftp")):
                url = "https://" + url
            print(f"{url}\t{dest}\t{md5}")
PY
  dl() {
    url=$1; dest=$2; md5=$3
    if [[ -s $dest && -n $md5 ]] && echo "$md5  $dest" | md5sum -c --status; then
      echo "あり: $dest"; return 0
    fi
    wget -q -c -O "$dest" "$url"
    if [[ -n $md5 ]]; then
      # 壊れたファイルを残すと、次の wget -c がその続きに足すだけで直らないので消す
      echo "$md5  $dest" | md5sum -c --status || { rm -f "$dest"; echo "md5 不一致: $dest（消しました。もう一度実行してください）"; return 1; }
    fi
    echo "取得: $dest"
  }
  export -f dl
  # URL・保存先・md5 には空白が入らないので、xargs で3つの引数として渡す
  xargs -P "$J" -L 1 bash -c 'dl "$0" "$1" "${2:-}"' < "$OUT/download_list.tsv"
  ;;
*)
  echo "取り方は prefetch か ena です（指定: $METHOD）"; exit 1 ;;
esac
echo "完了: $OUT/"
