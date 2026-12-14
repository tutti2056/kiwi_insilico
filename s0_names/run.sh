#!/usr/bin/env bash
# s0（名前の統一と遺伝子ファミリー）
#   bash s0_names/run.sh [スレッド数=8]
set -euo pipefail
cd "$(dirname "$0")/.."
T=${1:-8}
python s0_names/01_download_refs.py
python s0_names/01b_acc_reference.py      # Red5 の名前を Acc 番号にそろえた参照（refs/red5_acc/）
python s0_names/02_get_query_seqs.py
bash   s0_names/03_search_and_tree.sh "$T"
python s0_names/04_name_table.py
python s0_names/06_gene_families.py "$T"
if [[ -s work/s0_names/red5_vs_hongyang.tsv ]]; then
  python s0_names/05_crossmap_all.py
fi
echo "結果: results/s0_names/（bam_name_table.tsv, paper_name_mapping.tsv, conflicts.md, gene_families.tsv）"
