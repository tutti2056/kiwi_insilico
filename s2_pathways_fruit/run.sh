#!/usr/bin/env bash
# s2（解析2：経路と果実の変化、糖化と軟化の切り離し）
set -euo pipefail
cd "$(dirname "$0")/.."
python s2_pathways_fruit/21_fruit_progress.py
python s2_pathways_fruit/22_family_response.py
python s2_pathways_fruit/23_score_vs_fruit.py || echo "※ 23 は config/sample_fruit_map.tsv が必要です"
python s2_pathways_fruit/24_onset_time.py || true
python s2_pathways_fruit/25_early_ethylene_order.py || true
echo "結果: results/s2/"
