# キウイフルーツ追熟の経路の分離と品種間比較：解析コード

研究計画書「公開トランスクリプトームの統合によるキウイフルーツ追熟の経路の分離と品種間比較」の解析0〜5に対応するコード一式。

| 段階 | 計画書 | フォルダ | 主な出力 | 必要な計算機 |
|---|---|---|---|---|
| s0 | 解析0：データの準備 | `s0_names/`, `s0_rnaseq/` | `results/s0_names/`, `results/rnaseq/` | Linux サーバー（メモリ16GB以上、ディスク200GB程度） |
| s1 | 解析1：シグネチャー（RQ1・H1） | `s1_signatures/` | `results/s1/` | ノートPCで可 |
| s2 | 解析2：経路と果実の変化（RQ2・H2） | `s2_pathways_fruit/` | `results/s2/` | ノートPCで可 |
| s3 | 解析3：調節因子の候補（RQ3・H3） | `s3_regulators/` | `results/s3/` | ノートPCで可（ゲノムの読み込みにメモリ4GB程度） |
| s4 | 解析4：熟度と品種差（RQ4・H4） | `s4_maturity/` | `results/s4/` | ノートPCで可 |
| s5 | 解析5：判定とまとめ | `s5_integrate/` | `results/s5/judgments.md` | ノートPCで可 |
| 付録 | 旧計画の数理モデル（任意） | `appendix_model/` | `results/model/` | ノートPCで可 |

設定は `config/` にまとまっている。閾値や判定基準は `config/analysis.yaml` にあり、計画書の「用語の定義」「判定基準」と対応する。

---

## 0. 準備

```bash
mamba env create -f environment.yml
conda activate kiwi
```

- `config/config.yaml` の `ncbi_email` に自分のメールアドレスを書く。
- s1〜s5 と付録は Python（numpy, scipy, pandas, matplotlib, pyyaml）だけで動く。R は s0 の DESeq2 と s1 の CAMERA で使う。

### 動作確認（本物のデータを落とす前に）

```bash
bash tests/run_synthetic.sh                 # 自動で一時フォルダにコピーして実行する（本物のデータは上書きしない）
# 付録のモデルも試すなら WITH_MODEL=1 bash tests/run_synthetic.sh
```

偽データには答えの分かっている信号を仕込んである（`tests/make_synthetic.py` の冒頭に一覧）。最後の `tests/check_synthetic.py` が、それを取り出せたかを23項目で確かめる。スクリプトが自分で一時フォルダにコピーして動くので、本物のデータは上書きされない。

---

## 1. 手で用意するもの

このフォルダはコードと設定だけで、データは入っていない。以前のフォルダから使っていたなら、次をこのフォルダに写す。

- `data/`（果実の値、`data/extracted/P21_additional_file1.csv`、テンプレート）
- `data_raw/`（論文の補足資料、FASTQ）
- `config/samples/`（P16 の試料表など）、`config/sample_fruit_map.tsv`
- `metadata/`（特に手で直した `<データ名>_samplesheet.tsv`）
- `refs/hongyang_v2/`・`refs/hongyang_v3/`（手で置いた紅陽のタンパク質）


| もの | 置き場 | 使う段階 | 書き方 |
|---|---|---|---|
| 果実の測定値（論文の図表からの読み取り） | `data/fruit_values.csv` | s2・s4 | `data/fruit_values_template.csv` の列。旧計画の値に、P20 の値（下記）、`data/extracted/P21_additional_file1.csv`、TA・デンプン・収穫日を足す。列名が違えば `config/fruit_columns.yaml` を直す |
| RNA-seq の群と果実の値の対応 | `config/sample_fruit_map.tsv` | s2/23 | `config/sample_fruit_map_template.tsv` を参考に、RNA-seq の群ごとに、同じ論文の果実の表の「処理名・日数」を1行で書く（P20 の8行は見本に入れてある） |
| 2013年の紅陽ゲノムのタンパク質 FASTA（推奨） | `refs/hongyang_v2/Hongyang_v2.pep.fa` | s0_names・s1/16 | KGD の「Hongyang v2」（Huang et al. 2013 の配列、KIR の注釈）。Achn 番号（P21・P9・P5）を Red5 に直すのに使う。無いと P21 のリストとの突き合わせが飛ぶ |
| KGD の Hongyang v3 のタンパク質 FASTA（任意、Wu et al. 2019） | `refs/hongyang_v3/Hongyang_v3.pep.fa` | s0_names | P12 の番号（Actinidia00000）を Red5 に結ぶとき |
| P12 の FASTQ（NGDC、未公開） | `data_raw/P12/` | s0 | 公開されたら下の「NGDC からの取得」。無くても解析は動く |
| P11 の補足表（任意） | `config/paper_gene_ids.tsv` | s0_names | 遺伝子番号の表が見つかれば記入 |

論文の補足資料は `data_raw/<論文>/` に置く。

| 論文 | ファイル | 使う段階 |
|---|---|---|
| P20 | `data_raw/P20/mmc3.xlsx`（金棠3号）、`mmc4.xlsx`（紅陽） | s0_rnaseq/07 |
| P10 | `data_raw/P10/mmc2.xlsx`（Table S1） | s2/25 |
| P17 | `data_raw/P17/mmc2.xlsx`（Dataset S1） | s2/25 |
| P21・P4 | 差次的発現遺伝子のリスト（`config/published_lists.yaml` に置き場所） | s1/16 |

### P20 の果実の測定値（mmc1_1.pdf から読み取る）

| ページ | 図 | 品種 | 中身 |
|---|---|---|---|
| 4 | 補足図3 | 紅陽 | 1・5・10・15・20°C（1-MCP）× 0・2・8・15・22・30日、硬度・デンプン・SSC |
| 5 | 補足図4 | 翠香 | 同上。**図の説明と実際の並びが違う**（縦軸のラベルに従う：A 硬度、B デンプン、C SSC） |
| 6 | 補足図5 | 金棠3号 | 同上 |
| 3・8 | 補足図2・7 | 金棠3号・紅陽 | エチレン処理後 0〜11日の硬度・SSC（RNA-seq の ETH 群＝2日目の対応に使う） |

`エチレン` は温度の系列が `なし`、エチレンの系列が `エチレン`。`1-MCP` は温度の系列が `あり`。`処理名` は `1C`・`5C`…・`ETH`。`収穫日` は `150 DAF`（方法の章）。TA は測られていないので空欄。

---

## 2. 実行の順番

```bash
bash s0_names/run.sh 8          # 名前の統一と遺伝子ファミリー
bash s0_rnaseq/run.sh 16        # 取得・定量・研究内の比較（途中で条件表の確認が要る）
bash s1_signatures/run.sh
bash s2_pathways_fruit/run.sh
bash s3_regulators/run.sh 8
bash s4_maturity/run.sh
bash s5_integrate/run.sh        # → results/s5/judgments.md
```

`run_all.sh` は全部を順に実行するが、s0 は人の確認が要るので、ふつうは段階ごとに実行する。

### s0：データの準備（解析0）

- `s0_names/`：Red5 の参照を取り（01）、名前を Acc 番号にそろえた版を `refs/red5_acc/` に作る（01b。下の「遺伝子の番号」）。Red5 から BAM ドメインを持つ遺伝子を拾い、論文の名前を配列で Red5 の ID に対応させる（`bam_name_table.tsv`, `paper_name_mapping.tsv`, `conflicts.md`）。糖化・細胞壁の遺伝子ファミリーを Pfam で全ゲノムから拾う（`gene_families.tsv`）。
  - `config/synonym_claims.tsv` の名前は「論文:名前」（例 `P6:BAM3.3`）で書く。同じ名前でも論文が違えば別の遺伝子を指しうるため。
- `s0_rnaseq/`：ENA からラン情報 → 条件表 → FASTQ → fastp・salmon → DESeq2。
  - **FASTQ の取り方**は `config/config.yaml` の `download_method` で選ぶ。既定の `prefetch` は NCBI SRA から
    `prefetch` → `vdb-validate`（壊れていないかの確認）→ `fasterq-dump --split-3` → `pigz` で `data_raw/<データ名>/` に置く。
    `ena` にすると、ENA の FTP から `.fastq.gz` を直接落として md5 で確かめる。作業中は1試料につき .sra とその3〜4倍の
    圧縮前の FASTQ の空きが要る（.sra は圧縮のあと消す。残すなら `keep_sra: true`）。
  - **`02` のあと、`metadata/<データ名>_samplesheet.tsv` を必ず開いて確認する。** 割り当てられなかった試料は「要確認」になり、定量から外れる。
  - **P6mat：** 8ライブラリ（熟度 147・168・175・224 日、エチレン系列 0・1・2・4 日）、反復なし。ルールは BioSample の試料名で確認済み。熟度シグネチャーには熟度の4点だけを使う。
  - **P6temp：** RNA-seq は各温度で **2日目** の試料（BioSample の記載で確認）。果実の値（P6 Fig 2）は8日目なので、時点がずれることに注意。
  - **P9：** 対照・エチレン・1-MCP × 1日・4日。条件は BioSample の `isolate`（例 "4d 1-MCP treatment repeat2"）にだけ書かれているので、01 はこの列も取る。登録は 12 試料で、図の 18 試料より少ない。`metadata/P9_runs.tsv` の isolate 列でどの群がそろっているかを確かめる（そろわない比較は 05 が飛ばす）。
  - **P16：** Yang 2025、ヘイワード 20°C、処理前と 対照・エチレン・1-MCP・EBR の時系列（78 試料）。試料の割り当ては `config/samples/P16.tsv`（試料名から作成済み）で行う。エチレン区は 10 日、対照区は 18 日までなので、それより後の比較は 05 が飛ばす。
  - **P14：** P9 と同じ RNA-seq（SRR6885590〜601）を使った共発現解析。別の研究としては数えない。
  - **P10・P17：** 生データは非公開。補足の発現表（差次的発現遺伝子だけ）は同じ実験の試料で、`s2/25` で時系列にまとめて使う。
  - **P12：** 生データ（PRJCA028378）は未公開。補足 Table S6・S7 は Hongyang v3（Actinidia00000 形式）の番号なので、Red5 と結ぶには `config.yaml` の `hongyang_v3_pep` に Hongyang v3 のタンパク質FASTAを置く。
  - **P21 の追加の果実データ：** Additional file 1（pptx）の埋め込みグラフから、Rainbow Red とヘイワードの 5°C・20°C（1-MCP あり・なし）、0〜8 週の硬さ・SSC・TA を数値で取り出した → `data/extracted/P21_additional_file1.csv`（`data/fruit_values.csv` に追記して使う）。
  - **定量の参照**は `refs/red5_acc/` の cDNA（転写産物 `Acc21658.1`、遺伝子 `Acc21658`）。索引は `work/salmon_index_acc/`。
  - **以前の salmon の結果を使う**：`python s0_rnaseq/link_old_quant.py <データ名> <前の結果のフォルダ>`（s0_names/01・01b と s0_rnaseq/01・02 のあと）。
    条件表の全試料がそろうか、対の読みを片側だけで数えていないか、参照（索引）がそろっているかを確かめる。
    転写産物の名前が PSR 番号（GenBank の名前）なら、`refs/red5_acc/tx_map.tsv` で Acc の名前に書き直してコピーする
    （転写産物の数が参照と同じときだけ。もとの quant.sf は `quant.orig.sf` に残る）。Acc の名前ならそのままリンクする。
    確かめた内容は `metadata/<データ名>_old_quant_check.tsv`。
  - `05_deseq2.R` は、通常の倍率に加えて apeglm で縮小した倍率（`lfc_shrunk`）を出す。順位づけには縮小した倍率を使う。`--edger` を付けると edgeR でも比較する（主な結論の確認用）。
  - `07_import_expression.py` は、生データは無いが「全遺伝子 × 全試料」の発現量の表が補足資料にある研究（P20 の金棠3号・紅陽、データ名 `P20_JT`・`P20_HY`）を、生データのある研究と同じ形に直す。数え上げ（counts）が無いので DESeq2 は使えず、log2(値+1) を limma の eBayes と同じ考え方の t 検定（分散を遺伝子どうしで分け合う）で比べる。比べるのは 涼温 対 室温（lowtemp）、涼温 対 収穫時、室温 対 収穫時、エチレン 対 収穫時。収穫時の試料があるので、熟度スコアも計算でき、H4 の品種比較に入る。
  - `06_import_tables.py` は、差の検定の表（倍率と補正p値）しか無い研究を取り込むためのもの。今は使っていない（`config/import_tables.yaml` に書き方の例）。

### s1：シグネチャー（解析1、H1）

| スクリプト | 内容 | 出力 |
|---|---|---|
| `11_define_signatures.py` | P21 でエチレン（ETH）・低温（LT）シグネチャーを作る。補助として P6 で LT_P6 も作る。閾値を変えた版も作る | `signatures.tsv`, `gene_classes.tsv`, `signature_sensitivity.tsv` |
| `14_maturity_signature.py` | P6mat で熟度シグネチャーを作る（ETH・LT と重なる遺伝子は除く） | `maturity_signature.tsv`, `maturity_calibration.tsv` |
| `13_validate_ranked.py` | 検証の比較で、シグネチャーが順位の上側に偏るか（AUC と順位の検定）。H1 の判定 | `validation_ranked.tsv`, `h1_summary.tsv` |
| `12_camera.R` | 反復のある研究で CAMERA（遺伝子間の相関を考える検定） | `camera.tsv` |
| `15_scores.py` | 全試料の経路スコア（研究内で標準化した発現の平均・中央値、singscore） | `scores_long.tsv` |
| `16_published_overlap.py`（品質確認） | 論文の補足の差次的発現遺伝子リスト（P21 Additional file 2〜5、P4 Table S3）と再解析の一致（再現率・オッズ比） | `published_overlap.md` |

### s2：経路と果実の変化（解析2、H2）

| スクリプト | 内容 | 出力 |
|---|---|---|
| `21_fruit_progress.py` | 果実の軟化・酸の減少・SSC・デンプン分解の進み具合にワイブル型の曲線を当てはめ、t10・t50 とブートストラップの区間を出す。項目ごとに速さが最大の温度を比べる | `fruit_series.tsv`, `fruit_lead.tsv`, `fruit_temperature.tsv` |
| `22_family_response.py` | 糖化と細胞壁の遺伝子群で、最大応答の温度（P6）と、室温・エチレンなしで上がる割合（P21・P4・P20）を比べる | `family_peak_summary.tsv`, `family_fraction_up.tsv` |
| `23_score_vs_fruit.py` | 経路スコアと果実の進み具合の相関を研究ごとに計算し、ランダム効果のメタ解析でまとめる | `score_fruit_meta.tsv` |
| `24_onset_time.py`（補助） | エチレン・自然追熟の時系列で、層（転写因子・糖化・細胞壁）ごとの動き始める時期 | `onset_order_summary.tsv` |
| `25_early_ethylene_order.py`（補助） | P10・P17 の補足の発現表（ヘイワード、エチレン 0〜24 時間、同じ実験）で、遺伝子ごとの立ち上がりの時刻 | `early_ethylene.md` |

### s3：調節因子の候補（解析3、H3）

| スクリプト | 内容 | 出力 |
|---|---|---|
| `31_tf_annotation.py` | 転写因子を DNA 結合ドメイン（`config/tf_families.tsv`）で拾う。PlantTFDB などの一覧があれば `--list` で渡す | `tf_list.tsv` |
| `32_consensus_coexpr.py` | 転写因子 × 糖化・細胞壁の遺伝子の相関を研究ごとに計算し、2研究以上で一貫する組を残す。並べ替えで偽発見の目安も出す | `coexpr_pairs.tsv`, `coexpr_null.tsv` |
| `33_promoter_motifs.py` | 上流 1.5 kb の結合配列を、GC 含量をそろえた背景と比べる（既知の配列と JASPAR の PWM、p ≤ 1e-4）。低温の細胞壁 対 糖化 も比べる | `motif_enrichment.tsv`, `motif_set_vs_set.tsv` |
| `34_rank_candidates.py` | 候補の順位づけと H3 の材料。**陽性対照（CTS1–BAM3.3/3.5）を回収できなければ、H3 は保留** | `candidates.tsv`, `h3_evidence.tsv`, `program_correlation.tsv` |

共発現の「一貫」は論文単位で数える（P20 の金棠と紅陽は同じ研究室・同じ設計なので1つ）。また H3 の判定（転写因子が細胞壁と糖化のどちらと共発現するか）には、**2つの遺伝子群の動きを区別できる研究だけ**を使う。具体的には、低温だけで上がる糖化の遺伝子と細胞壁の遺伝子の平均の動きの相関が、共発現の閾値（0.7）未満の研究。どれも右肩上がりの時系列（P12 など）では2つの群が一緒に動くため、どちらと共発現するかを区別できない。どの研究が使われたかは `program_correlation.tsv` に出る。

JASPAR の PWM は初回に `config/analysis.yaml` の `pwm_url` から取得を試みる。取れなければ `refs/jaspar/` に手で置く（MEME 形式）。

### s4：熟度と品種差（解析4、H4）

`41_maturity_vs_cultivar.py`：各研究の収穫時の熟度スコア、品種ごとの低温応答の大きさ（作った研究とは別の研究のシグネチャーで測る）、熟度で補正したときのばらつきの変化。熟度と低温応答の両方が分かる品種は、讃岐ゴールド（P21）・Hort16A（P6）・金棠3号と紅陽（P20）の4品種。3品種未満なら「判定できない」になる。

### s5：判定とまとめ（解析5）

`51_judgments.py` が s1〜s4 の結果を計画書の判定基準で H1〜H4 に当てはめ、根拠の数値と一緒に `results/s5/judgments.md` に書く。`52_focus_profiles.py` は注目遺伝子（`config/focus_genes.tsv` と BAM）の発現を全研究で並べる。

### 遺伝子の番号

Red5 の遺伝子はすべて `Acc12345` の形（版の番号なし）で扱う。Ensembl・NCBI の Red5 は、遺伝子が `CEY00_Acc12345`（GenBank の locus_tag）、
転写産物とタンパク質が `PSR12345` の GenBank の番号になっている。配列は同じで名札だけが違うので、

- `s0_names/01b_acc_reference.py` が cDNA・タンパク質・gff3 の名前を Acc に書き直した参照を `refs/red5_acc/` に作る（配列の数と長さの合計を照合する）。
- `common/util.py` の `strip_version` が、表の中の `gene:`・`CEY00_`・版番号を外して `Acc12345` にそろえる。
- 紅陽の番号（Achn・Actinidia）は別のゲノムなので、`s0_names` で配列の似かたから Red5 に結ぶ。

以前の解析で別の参照（NCBI の cds_from_genomic など）を使ったときは、
`python s0_names/01b_acc_reference.py --cdna <その cDNA> --force` で、その参照から Acc の名前の版を作れる（全データをその参照で定量する）。

---

## 3. NGDC（P12）からの取得

1. https://ngdc.cncb.ac.cn/ で `PRJCA028378` を検索し、対応する CRA 番号を確認する。
2. GSA のページの FTP リンクから FASTQ を落とし、`data_raw/P12/` に置く。
3. `metadata/P12_runs.tsv` を作る（列: `run_accession, sample_title, fastq_1, fastq_2`）。
4. `python s0_rnaseq/02_make_samplesheet.py P12` から続ける。

---

## 4. 注意

- **研究をまたいで発現量を混ぜない。** 研究ごとに品種と条件が重なっているため、比較は研究内の倍率か、研究内で標準化したスコアで行う。熟度だけは研究をまたいで比べる必要があるので、1試料の中の順位だけで決まる singscore を使う。
- **ゲノムの違い：** 讃岐ゴールドは4倍体、ヘイワードは6倍体、金艶は種間雑種。どれも Red5 に当てるので、マッピング率を multiqc で確認し、発現の低い遺伝子は判定から外す。
- **P6 は反復が無い。** 順位だけを使い、傾向として扱う。
- **閾値の感度：** `config/analysis.yaml` の `sensitivity` の組み合わせで、H1 の判定が変わらないかを `h1_summary.tsv` で確かめる。
- **付録のモデル：** 旧計画の数理モデル。モデルの比較は AICc（データ数が少ないときの補正つき）で、欠けた観測値はデータ数に数えない。ブートストラップは元の推定値を初期値に含める。予測は既定で8週以内に限る。
