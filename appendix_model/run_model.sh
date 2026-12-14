#!/usr/bin/env bash
# 付録：P29 を拡張した数理モデル（本論の解析には必須ではない）。
#   bash appendix_model/run_model.sh [初期値の数=4]
# 入力は data/fig_values.csv（論文の図からの読み取り値。旧計画の形式）。
set -euo pipefail
cd "$(dirname "$0")/.."
N=${1:-4}
for cv in "Rainbow Red" "Sanuki Gold" "Hayward"; do
  python appendix_model/fit.py --paper P25 --cultivar "$cv" --starts "$N"
  python appendix_model/fit.py --paper P25 --cultivar "$cv" --starts "$N" --base
done
python appendix_model/compare_fits.py
for c in RainbowRed SanukiGold Hayward; do
  python appendix_model/bootstrap.py --fit "results/model/fit_P25_${c}_ext.json" --n 50
done
for pair in "RainbowRed 8" "SanukiGold 8" "Hayward 10"; do
  set -- $pair
  python appendix_model/scenarios.py --fit "results/model/fit_P25_$1_ext.json" --f-eat "$2"
done
echo "結果: results/model/"
