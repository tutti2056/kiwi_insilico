#!/usr/bin/env bash
# 偽データで Python の部分（s0 の一部〜s5、付録のモデル）が最後まで動くかを確かめる。
# R・外部ツール（salmon, hmmsearch など）の部分は対象外。
# 偽データは refs/ results/ data/ data_raw/（P4・P10・P17・P20）config/sample_fruit_map.tsv に書かれ、本物を上書きしてしまう。
# そのため、このスクリプトはプロジェクトを一時フォルダにコピーし、その中で実行する（本物には触らない）。
# 結果を見たいときは表示される一時フォルダを開く。
set -euo pipefail
SRC="$(cd "$(dirname "$0")/.." && pwd)"
if [[ "${KIWI_SYNTH_IN_COPY:-0}" != 1 ]]; then
  TMP="$(mktemp -d /tmp/kiwi_synth_XXXX)"
  # rsync が無い環境もあるので tar で必要なものだけ写す（results・work・refs・FASTQ は写さない）
  (cd "$SRC" && tar cf - --exclude=./results --exclude=./work --exclude=./refs --exclude='*/fastq' .) | (cd "$TMP" && tar xf -)
  echo "偽データの確認をコピーの中で実行します: $TMP"
  KIWI_SYNTH_IN_COPY=1 exec bash "$TMP/tests/run_synthetic.sh"
fi
cd "$SRC"
python tests/make_synthetic.py
python s0_names/01b_acc_reference.py
python s0_names/04_name_table.py
python s0_rnaseq/06_import_tables.py
python s0_rnaseq/07_import_expression.py
python s1_signatures/11_define_signatures.py
python s1_signatures/14_maturity_signature.py
python s1_signatures/13_validate_ranked.py
python s1_signatures/15_scores.py
python s1_signatures/16_published_overlap.py
python s2_pathways_fruit/21_fruit_progress.py --boot 50
python s2_pathways_fruit/22_family_response.py --boot 500
python s2_pathways_fruit/23_score_vs_fruit.py
python s3_regulators/31_tf_annotation.py --list work/tf_list_synthetic.tsv
python s2_pathways_fruit/24_onset_time.py
python s2_pathways_fruit/25_early_ethylene_order.py
python s3_regulators/32_consensus_coexpr.py
python s3_regulators/33_promoter_motifs.py
python s3_regulators/34_rank_candidates.py
python s4_maturity/41_maturity_vs_cultivar.py
python s5_integrate/51_judgments.py
python s5_integrate/52_focus_profiles.py Acc28966 Acc12510
python tests/check_synthetic.py
if [[ "${WITH_MODEL:-0}" == 1 ]]; then
  python appendix_model/fit.py --paper P25 --cultivar "Sanuki Gold" --starts 1
  python appendix_model/fit.py --paper P25 --cultivar "Sanuki Gold" --starts 1 --base
  python appendix_model/compare_fits.py
  python appendix_model/bootstrap.py --fit results/model/fit_P25_SanukiGold_ext.json --n 2 --starts 1
fi
echo "偽データでの確認：すべて完了"
