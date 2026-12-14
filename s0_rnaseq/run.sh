#!/usr/bin/env bash
# s0（RNA-seq）：取得 → 条件表 → ダウンロード → 定量 → 研究内の比較。
#   bash s0_rnaseq/run.sh [スレッド数=8] [データ名 ...]
# 例: bash s0_rnaseq/run.sh 16 P21 P6temp P6mat P4 P9
#
# 人の確認が要る所
#   02 のあと : metadata/<データ名>_samplesheet.tsv を必ず開いて、group が正しいか確認する。
#              「要確認」の試料は定量から外れる。直したら、もう一度このスクリプトを実行する。
#   P12       : NGDC のデータ。FASTQ を data_raw/P12/ に置き、metadata/P12_runs.tsv を作ってから実行する。
#   P20       : 補足資料の mmc3.xlsx（金棠）と mmc4.xlsx（紅陽）を data_raw/P20/ に置く（07 が取り込む）。
set -euo pipefail
cd "$(dirname "$0")/.."
T=${1:-8}; shift || true
SETS=("$@"); [[ ${#SETS[@]} -eq 0 ]] && SETS=(P21 P6temp P6mat P4 P9 P16 P12)

python s0_rnaseq/01_fetch_runinfo.py "${SETS[@]}"
python s0_rnaseq/02_make_samplesheet.py "${SETS[@]}"
for s in "${SETS[@]}"; do
  if [[ ! -s "metadata/${s}_samplesheet.tsv" ]]; then
    echo "※ ${s}: 条件表がありません（P12 なら NGDC の手順のあと）。飛ばして進みます。"; continue
  fi
  if grep -q "要確認" "metadata/${s}_samplesheet.tsv"; then
    echo "※ ${s}: 要確認の試料があります（metadata/${s}_samplesheet.tsv）。その試料は飛ばして進みます。"
  fi
  # 取り方は config.yaml の download_method（既定 prefetch）。2試料ずつ並べ、1試料あたりスレッド数の半分を使う
  if [[ "$s" != P12 ]]; then FQ_THREADS=$(( T / 2 > 0 ? T / 2 : 1 )) bash s0_rnaseq/03_download_fastq.sh "$s" 2; fi
  bash s0_rnaseq/04_trim_quant.sh "$s" "$T"
  Rscript s0_rnaseq/05_deseq2.R "$s"
done
python s0_rnaseq/06_import_tables.py        # 差の検定の表しか無い研究（今は無し）
python s0_rnaseq/07_import_expression.py    # 全遺伝子の発現量の表がある研究（P20_JT・P20_HY）
echo "結果: results/rnaseq/（品質は work/multiqc/<データ名>/multiqc_report.html を確認）"
