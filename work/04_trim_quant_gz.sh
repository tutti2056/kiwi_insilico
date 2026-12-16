#!/usr/bin/env bash
# 解析2・3-4：トリミング（fastp）と定量（salmon）。
#
# 使い方: bash s0_rnaseq/04_trim_quant.sh <データ名> [スレッド数=8] [--decoy]
#   --decoy : ゲノム全体を「おとり」配列として索引に入れる（精度が上がるがメモリを多く使う。約16GB以上推奨）
# 参照    : Acc 番号に書き直した Red5 の cDNA（refs/red5_acc/。s0_names/01・01b が作る）
# 出力    : work/quant/<データ名>/<サンプル>/quant.sf, work/fastp/<データ名>/*.html
#           work/salmon_index_acc/（最初の1回だけ作る）, work/tx2gene.tsv
set -euo pipefail
cd "$(dirname "$0")/.."
NAME=$1
T=${2:-8}
DECOY=0; [[ "${3:-}" == "--decoy" ]] && DECOY=1
SS=metadata/${NAME}_samplesheet.tsv
[[ -s $SS ]] || { echo "$SS がありません（${NAME} は飛ばします）"; exit 0; }
# 参照：Acc 番号の名前に書き直した Red5（s0_names/01b_acc_reference.py が作る）を使う。
# Ensembl・NCBI の Red5 は、転写産物が GenBank の番号（PSR95635 など）、遺伝子が CEY00_Acc21658 の形。
# 01b がそれを Acc21658.1（転写産物）・Acc21658（遺伝子）に書き直してある。配列は同じ。
CDNA=$(ls refs/red5_acc/*.cdna.all.fa.gz 2>/dev/null | head -1 || true)
if [[ -z $CDNA ]]; then
  echo "refs/red5_acc/ がありません。先に python s0_names/01b_acc_reference.py を実行してください"; exit 1
fi
DNA=$(ls refs/red5/*.dna.toplevel.fa.gz 2>/dev/null | head -1 || true)
IDX=work/salmon_index_acc
mkdir -p work/fastp/$NAME work/quant/$NAME

# 転写産物 → 遺伝子 の対応表（見出しの gene: から作る。数秒なので毎回作り直す）
# 念のため、頭の「CEY00_」と版番号が残っていても外して Acc21658 の形にそろえる
zcat "$CDNA" | awk '/^>/{t=substr($1,2); g=""; for(i=2;i<=NF;i++) if($i ~ /^gene:/){g=substr($i,6)}; if(g=="") g=t;
  sub(/^CEY00_/, "", g); if(g ~ /^Acc[0-9]+\./) sub(/\.[^.]*$/, "", g); print t"\t"g}' > work/tx2gene.tsv
echo "tx2gene: $(wc -l < work/tx2gene.tsv) 転写産物 → $(cut -f2 work/tx2gene.tsv | sort -u | wc -l) 遺伝子（例: $(head -1 work/tx2gene.tsv | tr '\t' ' ')）"

# まだ定量していない試料があるか（全部済みなら索引は作らない）
todo=$(tail -n +2 "$SS" | cut -f1,2 | while IFS=$'\t' read -r sample group; do
  [[ "$group" == "要確認" || -s work/quant/$NAME/$sample/quant.sf ]] || echo "$sample"; done | wc -l)
if [[ $todo -eq 0 ]]; then
  echo "$NAME: すべての試料が定量済み（work/quant/$NAME/）"
  exit 0
fi

# salmon の索引
if [[ ! -s $IDX/info.json ]]; then
  if [[ $DECOY -eq 1 && -n $DNA ]]; then
    zcat "$DNA" | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > work/decoys.txt
    cat "$CDNA" "$DNA" > work/gentrome.fa.gz
    salmon index -t work/gentrome.fa.gz -d work/decoys.txt -i "$IDX" -k 31 -p "$T"
  else
    salmon index -t "$CDNA" -i "$IDX" -k 31 -p "$T"
  fi
fi

# サンプルごとに fastp → salmon
# タブは IFS の「空白」扱いで、続くと空欄が詰められて列がずれる（treat などの空欄で layout・fastq の列がずれ、
# 対の読みがリード2だけの single-end として黙って定量される）。空白でない区切り（\037）に置き換えて読む。
tail -n +2 "$SS" | tr '\t' '\037' | while IFS=$'\037' read -r sample group treat temp day eth mcp rep layout fq1 fq2 rest; do
  [[ "$group" == "要確認" ]] && { echo "スキップ（要確認のまま）: $sample"; continue; }
  out=work/quant/$NAME/$sample
  [[ -s $out/quant.sf ]] && { echo "済: $sample"; continue; }
  [[ $layout == PAIRED || $layout == SINGLE ]] || { echo "layout 列が読めません（$sample: '$layout'）。samplesheet を確認"; exit 1; }
  if [[ $layout == PAIRED ]]; then
    fastp -i "$fq1" -I "$fq2" -o work/fastp/$NAME/${sample}_1.fq.gz -O work/fastp/$NAME/${sample}_2.fq.gz \
      -w "$T" -h work/fastp/$NAME/$sample.html -j work/fastp/$NAME/$sample.json --detect_adapter_for_pe 2> /dev/null
    salmon quant -i "$IDX" -l A -1 work/fastp/$NAME/${sample}_1.fq.gz -2 work/fastp/$NAME/${sample}_2.fq.gz \
      -p "$T" --validateMappings --gcBias --seqBias -o "$out" --quiet
    rm -f work/fastp/$NAME/${sample}_[12].fq.gz
  else
    fastp -i "$fq1" -o work/fastp/$NAME/${sample}.fq.gz -w "$T" \
      -h work/fastp/$NAME/$sample.html -j work/fastp/$NAME/$sample.json 2> /dev/null
    salmon quant -i "$IDX" -l A -r work/fastp/$NAME/${sample}.fq.gz \
      -p "$T" --validateMappings --seqBias -o "$out" --quiet
    rm -f work/fastp/$NAME/${sample}.fq.gz
  fi
  rate=$(grep -o '"percent_mapped": [0-9.]*' "$out/aux_info/meta_info.json" | awk '{print $2}')
  echo "$sample: マッピング率 ${rate}%"
done
multiqc -q -f -o work/multiqc/$NAME work/fastp/$NAME work/quant/$NAME || true
echo "完了: work/quant/$NAME/（品質の要約は work/multiqc/$NAME/multiqc_report.html）"
