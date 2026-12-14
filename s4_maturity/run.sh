#!/usr/bin/env bash
# s4（解析4：熟度と品種差）
set -euo pipefail
cd "$(dirname "$0")/.."
python s4_maturity/41_maturity_vs_cultivar.py
echo "結果: results/s4/"
