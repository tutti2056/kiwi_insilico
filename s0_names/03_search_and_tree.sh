#!/usr/bin/env bash
# 解析1-3：BAMファミリーを全部拾い、系統樹と相同性検索をする。
#
# 使い方: bash s0_names/03_search_and_tree.sh [スレッド数=8]
# 必要  : hmmer, diamond, mafft, trimal, iqtree（2 でも 3 でもよい。environment.yml に入っています）
# 出力  : work/s0_names/
#   red5_bam.faa, hongyang_bam.faa      … BAMドメインを持つ遺伝子
#   tree_input.faa                      … 系統樹に入れた配列（シロイヌナズナ BAM1〜9・論文の配列を含む）
#   bam.trim.aln, bam.treefile          … 整列と系統樹（FigTree や iTOL で開ける）
#   queries_vs_red5.tsv                 … 論文の配列 → Red5 のどの遺伝子か
#   red5_vs_hongyang.tsv, hongyang_vs_red5.tsv … Red5 と Hongyang の対応（相互ベストヒット用）
#   red5bam_vs_tair.tsv                 … Red5 の各BAMに一番近いシロイヌナズナBAM
set -euo pipefail
cd "$(dirname "$0")/.."
T=${1:-8}
W=work/s0_names
HMM=refs/pfam/PF01373.hmm
mkdir -p "$W"

for f in "$W/red5_longest.faa" "$W/tair_bam.faa" "$HMM"; do
  [[ -s "$f" ]] || { echo "見つかりません: $f（01・02を先に実行）"; exit 1; }
done

# 1) BAMドメイン（Pfam PF01373, Glyco_hydro_14）を持つタンパク質を探す
hmmsearch --cpu "$T" --domtblout "$W/red5.domtbl" -E 1e-5 "$HMM" "$W/red5_longest.faa" > /dev/null
python s0_names/03_pick_members.py "$W/red5.domtbl" "$W/red5_longest.faa" "$W/red5_bam.faa"

HAVE_HY=0
if [[ -s "$W/hongyang_v1.faa" ]]; then
  HAVE_HY=1
  hmmsearch --cpu "$T" --domtblout "$W/hongyang.domtbl" -E 1e-5 "$HMM" "$W/hongyang_v1.faa" > /dev/null
  python s0_names/03_pick_members.py "$W/hongyang.domtbl" "$W/hongyang_v1.faa" "$W/hongyang_bam.faa"
fi

# 2) 論文の配列が Red5 のどの遺伝子か（全遺伝子に対して検索し、上位5件）
diamond makedb --in "$W/red5_longest.faa" -d "$W/red5_all" --quiet
if [[ -s "$W/queries.faa" ]]; then
  diamond blastp -q "$W/queries.faa" -d "$W/red5_all" -o "$W/queries_vs_red5.tsv" \
    --very-sensitive -k 5 -e 1e-10 -p "$T" --quiet \
    -f 6 qseqid sseqid pident length qlen slen evalue bitscore
fi

# 3) Red5 の各BAMに一番近いシロイヌナズナBAM
diamond makedb --in "$W/tair_bam.faa" -d "$W/tair_bam" --quiet
diamond blastp -q "$W/red5_bam.faa" -d "$W/tair_bam" -o "$W/red5bam_vs_tair.tsv" \
  --very-sensitive -k 3 -e 1e-10 -p "$T" --quiet \
  -f 6 qseqid sseqid pident length qlen slen evalue bitscore

# 4) Red5 と Hongyang の対応（全遺伝子で双方向に検索 → 06 で相互ベストヒットを取る）
if [[ $HAVE_HY -eq 1 ]]; then
  diamond makedb --in "$W/hongyang_v1.faa" -d "$W/hongyang_all" --quiet
  diamond blastp -q "$W/red5_longest.faa" -d "$W/hongyang_all" -o "$W/red5_vs_hongyang.tsv" \
    --sensitive -k 1 -e 1e-10 -p "$T" --quiet -f 6 qseqid sseqid pident length qlen slen evalue bitscore
  diamond blastp -q "$W/hongyang_v1.faa" -d "$W/red5_all" -o "$W/hongyang_vs_red5.tsv" \
    --sensitive -k 1 -e 1e-10 -p "$T" --quiet -f 6 qseqid sseqid pident length qlen slen evalue bitscore
fi

# 5) 系統樹：Red5 BAM ＋ シロイヌナズナ BAM ＋（あれば）Hongyang BAM ＋ 論文の配列
cat "$W/red5_bam.faa" "$W/tair_bam.faa" > "$W/tree_input.faa"
if [[ $HAVE_HY -eq 1 ]]; then cat "$W/hongyang_bam.faa" >> "$W/tree_input.faa"; fi
# 論文の配列は Red5 と同一のものが多いので、IDの無い（GenBank等から取った）ものだけ加える
if [[ -s "$W/queries.faa" ]]; then
  python - "$W/queries.faa" "$W/queries_status.tsv" >> "$W/tree_input.faa" <<'PY'
import sys, csv
seqs = {}; cur = None
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith(">"): cur = l[1:]; seqs[cur] = []
    elif cur: seqs[cur].append(l)
st = {r["key"]: r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
for k, v in seqs.items():
    if st.get(k, {}).get("id_type", "").startswith("genbank"):
        print(">" + k.replace("|", "__")); print("".join(v))
PY
fi

mafft --auto --thread "$T" --quiet "$W/tree_input.faa" > "$W/bam.aln"
trimal -in "$W/bam.aln" -out "$W/bam.trim.aln" -automated1
# IQ-TREE 3 は iqtree3、2 は iqtree2 というコマンド名（どちらも同じオプションで動く）
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || true)
[[ -n "$IQ" ]] || { echo "iqtree が見つかりません（mamba install -c bioconda iqtree）"; exit 1; }
echo "系統樹: $("$IQ" --version 2>/dev/null | head -1)"
"$IQ" -s "$W/bam.trim.aln" -m MFP -B 1000 -T AUTO --threads-max "$T" --prefix "$W/bam" -redo --quiet
echo "完了: $W/bam.treefile（系統樹）"
