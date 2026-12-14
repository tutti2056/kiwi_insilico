#!/usr/bin/env bash
# 全体を順に実行する（s0 は時間がかかり、途中で人の確認が要るので、ふつうは段階ごとに実行する）。
#   bash run_all.sh [スレッド数=8]
set -euo pipefail
cd "$(dirname "$0")"
T=${1:-8}
bash s0_names/run.sh "$T"
bash s0_rnaseq/run.sh "$T"
bash s1_signatures/run.sh
bash s2_pathways_fruit/run.sh
bash s3_regulators/run.sh "$T"
# s2/24 は s3/31 の転写因子の一覧を使うので、s3 のあとにもう一度実行する
python s2_pathways_fruit/24_onset_time.py || true
bash s4_maturity/run.sh
bash s5_integrate/run.sh
