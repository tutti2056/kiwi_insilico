# BAM の名前の矛盾

## 1. 同じ遺伝子が論文ごとに別の名前で呼ばれているもの

- **Acc15874**（統一名の案: AcBAM3a、近いシロイヌナズナ: AtBAM3）: P6:BAM3.1; P8:AdBAM3.1; P10:AdBAM3.1; P20:AcBAM3.1
- **Acc16695**（統一名の案: AcBAM3b、近いシロイヌナズナ: AtBAM3）: P6:BAM3.4; P10:AdBAM3; P17:AdBAM3
- **Acc28117**（統一名の案: AcBAM3c、近いシロイヌナズナ: AtBAM3）: P6:BAM3.3; P20:AcBAM3.3
- **Acc28118**（統一名の案: AcBAM3d、近いシロイヌナズナ: AtBAM3）: P6:BAM3.2; P20:AcBAM3.2
- **Acc28966**（統一名の案: AcBAM3f、近いシロイヌナズナ: AtBAM3）: P6:BAM3.5; P8:AdBAM3L; P9:AdBAM3L; P10:AdBAM3L; P17:AdBAM3L; P20:AcBAM3.5; P5:Acβ-AMY1; P9:AdBAM3L; P21:Acβ-AMY1

## 2. 同じ名前が論文ごとに別の遺伝子を指しているもの


## 3. 論文の「同じ遺伝子」という主張は配列で支持されるか

- P6 の主張「P6:BAM3.5 = P21:Acβ-AMY1」: 支持される（Acc28966）
- P6 の主張「P6:BAM3.3 = P21:Acβ-AMY2」: 判定できない（どちらかの配列・IDが無い）
- P6 の主張「P6:BAM3.3 = P10:AdBAM3L」: 支持されない（P6:BAM3.3=Acc28117、P10:AdBAM3L=Acc28966）
- P6 の主張「P6:BAM3.4 = P10:AdBAM3」: 支持される（Acc16695）
- P20 の主張「P20:AcBAM3.5 = P10:AdBAM3L」: 支持される（Acc28966）
- P9 の主張「P9:AdBAM3L = P21:Acβ-AMY1」: 支持される（Acc28966）
- P10 の主張「P9:AdDOF3 = P10:AdDof3」: 判定できない（どちらかの配列・IDが無い）
- P9 の主張「P9:AdBAM3L = P10:AdBAM3L」: 支持される（Acc28966）
- P21 の主張「P5:AcNAC3 = P21:AcNAC6」: 判定できない（どちらかの配列・IDが無い）
- P21 の主張「P5:AcNAC4 = P21:AcNAC5」: 判定できない（どちらかの配列・IDが無い）
- P21 の主張「P3:AcNAC5 = P21:AcNAC5」: 判定できない（どちらかの配列・IDが無い）
- P9 の主張「P9:AdNAC5 = P21:AcNAC5」: 判定できない（どちらかの配列・IDが無い）
- P3 の主張「P3:AcNAC5 = P17:AdNAC25」: 支持される（Acc17357）
- P21 の主張「P5:AcPL2 = P21:AcPL2」: 判定できない（どちらかの配列・IDが無い）
- P14 の主張「P14:AdPL1 = P21:AcPL2」: 判定できない（どちらかの配列・IDが無い）
- P21 の主張「P5:Acβ-AMY1 = P21:Acβ-AMY1」: 支持される（Acc28966）
- P20 の主張「P20:AcBAM3.3 = P6:BAM3.3」: 支持される（Acc28117）
- P20 の主張「P20:AcBAM3.2 = P6:BAM3.2」: 支持される（Acc28118）

## 4. 配列が無くて対応が決まらない名前（論文の補足資料からIDを探して config/paper_gene_ids.tsv に記入）

- P8 AdBAM9
- P11 AcBAM3.1
- P11 AcBAM3.3
- P11 AcBAM3.5
- P19 AcBAM1
- P19 AcBAM3
- P21 Acβ-AMY1
- P21 Acβ-AMY2
- P5 Acβ-AMY2
- P9 AdBAM3L
- P9 AdDOF3
- P9 AdERF10
- P9 AdERF64
- P9 AdNAC5
- P9 AdNAC6
- P9 AdHB1
- P9 AdWRKY1
- P9 AdbHLH1
- P9 AdDOF4
- P9 AdPL1
- P9 AdPL2
- P9 AdPME1
- P9 AdMAN1
- P9 AdXTH5
- P9 AdXTH6
- P9 AdACO1
- P9 AdACO5
- P9 AdACS1
- P12 AcBAM1
- P12 AcBAM3.1
- P12 AcBAM3.2
- P12 AcBAM3.3
- P12 AcBAM3.4
- P12 AcBAM9
- P14 AdZAT5
- P14 AdNAC083
- P14 AdMYBR4
- P14 AdPL5
- P14 Adb-Gal5
- P14 AdPME1
- P14 AdGAL1
- P14 AdDOF3
- P14 AdMAN1
- P14 AdPL1
- P21 AcPG
- P21 AcEXP1
- P21 AcXET2
- P21 AcGA2ox1
- P21 AcNAC6
- P21 AcMADS1
- P21 AcbZIP1
- P21 AcACS1
- P21 AcACO2
- P21 AcPL1
- P21 AcXET1
- P21 Acβ-GAL
- P21 AcNAC7
- P21 AcACO3
- P21 AcPL2
- P21 AcPMEi
- P21 AcADH
- P21 AcGA2ox2
- P21 AcNAC5
- P21 AcbZIP2
- P5 AcACO2
- P5 AcACO3
- P5 AcACS1
- P5 AcXET1
- P5 AcXET2
- P5 AcGA2ox2
- P5 AcMADS2
- P5 AcNAC3
- P5 AcNAC4
