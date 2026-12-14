#!/usr/bin/env bash
# s1（解析1：シグネチャーの定義・検証・スコア）
set -euo pipefail
cd "$(dirname "$0")/.."
python s1_signatures/11_define_signatures.py
python s1_signatures/14_maturity_signature.py || echo "※ 熟度シグネチャーは作れませんでした（P6mat を確認）"
python s1_signatures/13_validate_ranked.py
if command -v Rscript >/dev/null; then Rscript s1_signatures/12_camera.R || true; fi
python s1_signatures/15_scores.py
python s1_signatures/16_published_overlap.py || true
echo "結果: results/s1/"
