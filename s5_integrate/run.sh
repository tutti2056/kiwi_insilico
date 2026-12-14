#!/usr/bin/env bash
# s5（解析5：判定とまとめ）
set -euo pipefail
cd "$(dirname "$0")/.."
python s5_integrate/51_judgments.py
python s5_integrate/52_focus_profiles.py || true
echo "結果: results/s5/judgments.md"
