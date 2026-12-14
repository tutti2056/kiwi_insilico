#!/usr/bin/env bash
# s3（解析3：低温経路の調節因子の候補）
#   bash s3_regulators/run.sh [スレッド数=8] [転写因子の一覧.tsv（任意）]
set -euo pipefail
cd "$(dirname "$0")/.."
T=${1:-8}
if [[ -n "${2:-}" ]]; then python s3_regulators/31_tf_annotation.py --list "$2"; else python s3_regulators/31_tf_annotation.py "$T"; fi
python s3_regulators/32_consensus_coexpr.py
python s3_regulators/33_promoter_motifs.py
python s3_regulators/34_rank_candidates.py
echo "結果: results/s3/"
