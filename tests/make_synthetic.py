"""動作確認用の偽データを作る（本物のデータを落とす前に、Python の部分が最後まで動き、
仕込んだ信号を取り出せるかを試すため）。

仕込んである信号（解析が正しければ、こう出るはず）
  - エチレンだけ：遺伝子 0〜59、両方：60〜79、低温だけ：100〜179、時間の経過だけ（ETH から除かれるべき）：180〜199
  - 低温だけの 糖化（100〜119）は 12°C 付近、細胞壁（120〜159）は 5°C 付近で最大に応答し、糖化は室温でも上がる（H2）
  - CTS1（Acc12510）は低温の糖化の遺伝子と、TF 501（NAC）は低温の細胞壁の遺伝子と共発現する（H3）
  - 糖化の遺伝子の上流に DRE、細胞壁の遺伝子の上流に NAC 結合配列がある
  - 熟度の遺伝子 400〜469、研究ごとに収穫時の熟度が違う
  - 果実：軟化は 8°C 付近で最も速く、SSC は 20°C でも進む
  - P10・P17：エチレン処理で遺伝子 0〜29 は 2〜4 時間、30〜59 は 14 時間以降に上がる（同じ実験の2つの表）

使い方（プロジェクトのコピーの中で実行すること。本物の結果を上書きしないため）:
  cp -r kiwi_insilico /tmp/kiwi_test && cd /tmp/kiwi_test && bash tests/run_synthetic.sh
"""
from __future__ import annotations

import gzip
import random
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(0)
random.seed(0)
N = 800
GENES = [f"Acc{i + 1:05d}" for i in range(N)]
GENES[100], GENES[500] = "Acc28966", "Acc12510"     # BAM3.5、CTS1
E = list(range(0, 60)); B = list(range(60, 80)); RT = list(range(180, 200))
SUG = list(range(100, 120)); CW = list(range(120, 160)); LTO = list(range(160, 180)); L = SUG + CW + LTO
MUP, MDN = list(range(400, 450)), list(range(450, 470))
TF = list(range(500, 540))
BASE = rng.uniform(5, 10, N)
R = ROOT / "results" / "rnaseq"


def w(p: Path, text: str) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def de(name: str, contrast: str, eff: dict, noise: float = 0.3, padj: bool = True) -> None:
    lfc = rng.normal(0, noise, N)
    for idx, v in eff.items():
        lfc[list(idx)] += v
    p = np.where(np.abs(lfc) >= 1, 1e-4, 0.5) if padj else np.full(N, np.nan)
    d = pd.DataFrame({"gene": GENES, "baseMean": 100.0, "log2FoldChange": lfc, "lfcSE": 0.3, "stat": lfc / 0.3,
                      "pvalue": p, "padj": p, "lfc_shrunk": lfc * 0.9})
    (R / name).mkdir(parents=True, exist_ok=True)
    d.to_csv(R / name / f"de_{contrast}.tsv", sep="\t", index=False)


def write_expr(name: str, meta: list[dict], programs: dict, maturity: float, kind: str = "vst") -> None:
    """programs: {遺伝子の番号のリスト（tuple）: 試料ごとの値を返す関数}。同じプログラムの遺伝子は試料ごとの揺らぎを共有する。"""
    X = np.tile(BASE[:, None], (1, len(meta))) + rng.normal(0, 0.15, (N, len(meta)))
    X[MUP] += 2 * maturity
    X[MDN] -= 2 * maturity
    for idx, f in programs.items():
        shared = rng.normal(0, 0.25, len(meta))
        X[list(idx)] += np.array([f(m) for m in meta]) + shared
    cols = [m["sample"] for m in meta]
    (R / name).mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(X if kind == "vst" else np.maximum(2 ** X - 1, 0), index=GENES, columns=cols)
    df.rename_axis("gene").to_csv(R / name / f"gene_{kind}.tsv", sep="\t")
    pd.DataFrame(meta).to_csv(R / name / "samples_used.tsv", sep="\t", index=False)


def main() -> None:
    # ---------- s0_names（名前の統一の確認用）と遺伝子ファミリー ----------
    A1 = ROOT / "work/s0_names"
    seqs = {g: "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(500)) for g in ["Acc28966", "Acc16695", "Acc15874"]}
    w(A1 / "red5_bam.faa", "".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    w(A1 / "red5bam_vs_tair.tsv", "Acc28966\tAtBAM3\t70\t480\t500\t540\t1e-100\t700\nAcc16695\tAtBAM3\t68\t480\t500\t540\t1e-100\t690\n"
      "Acc15874\tAtBAM3\t66\t480\t500\t540\t1e-100\t680\n")
    w(A1 / "queries_status.tsv", "key\tpaper\tname\tid\tid_type\tgot\thow\tlength\n"
      "P10|AdBAM3L|Acc28966\tP10\tAdBAM3L\tAcc28966\tred5\tyes\tRed5\t500\n"
      "P20|AcBAM3.5|Acc28966\tP20\tAcBAM3.5\tAcc28966\tred5\tyes\tRed5\t500\n"
      "P20|AcBAM3.3|PQ932602\tP20\tAcBAM3.3\tPQ932602\tgenbank_nucleotide\tyes\tNCBI\t498\n"
      "P10|AdBAM3|Acc16695\tP10\tAdBAM3\tAcc16695\tred5\tyes\tRed5\t500\n"
      "P6|BAM3.3|noID\tP6\tBAM3.3\t\tnone\tno\tIDなし\t0\n")
    w(A1 / "queries_vs_red5.tsv", "P10|AdBAM3L|Acc28966\tAcc28966\t100\t500\t500\t500\t0\t1000\n"
      "P20|AcBAM3.5|Acc28966\tAcc28966\t100\t500\t500\t500\t0\t1000\n"
      "P20|AcBAM3.3|PQ932602\tAcc15874\t99.2\t495\t498\t500\t0\t980\n"
      "P10|AdBAM3|Acc16695\tAcc16695\t100\t500\t500\t500\t0\t1000\n")
    fam = ["gene\tfamily\tcategory\ti_evalue"]
    fam += [f"{GENES[i]}\t{'AMY' if 110 <= i < 120 else 'BAM'}\t糖化\t1e-50" for i in list(range(0, 10)) + SUG]
    fam += [f"{GENES[i]}\t{['PG', 'EXP', 'XTH', 'PL'][i % 4]}\t細胞壁\t1e-50" for i in list(range(10, 40)) + CW + list(range(300, 340))]
    w(ROOT / "results/s0_names/gene_families.tsv", "\n".join(fam) + "\n")
    w(ROOT / "results/s0_names/paper_name_mapping.tsv",
      f"paper\tname_in_paper\tid_in_paper\tred5_gene\nP20\tAcBAM3.3\tPQ932602\t{GENES[101]}\n")

    # ---------- P21（讃岐ゴールド）----------
    de("P21", "ethylene", {tuple(E + B + RT): 3})
    de("P21", "lowtemp", {tuple(L + B): 3})
    de("P21", "lowtemp_vs_D0", {tuple(L + B): 3})
    de("P21", "roomtemp_vs_D0", {tuple(RT): 3, tuple(SUG): 2})
    meta = [{"sample": f"P21_{g}_{r}", "group": g, "treat": "", "day": d, "temp": t}
            for g, d, t in (("D0", 0, 20), ("Prop5d", 5, 20), ("LT5C_4w", 28, 5), ("RT20C_4w", 28, 20)) for r in (1, 2, 3)]
    write_expr("P21", meta, {
        tuple(E + [502]): lambda m: 2.5 * (m["group"] == "Prop5d"),
        tuple(B): lambda m: 2.5 * (m["group"] in ("Prop5d", "LT5C_4w")),
        tuple(RT): lambda m: 2.0 * (m["group"] in ("Prop5d", "RT20C_4w")),
        tuple(SUG + [500]): lambda m: {"LT5C_4w": 2.5, "RT20C_4w": 1.8}.get(m["group"], 0),
        tuple(CW + LTO + [501]): lambda m: 2.5 * (m["group"] == "LT5C_4w"),
    }, maturity=0.8)

    # ---------- P6temp（Hort16A、反復なし、TPM）----------
    temps = {"H": None, "T0": 0, "T3": 3, "T8": 8, "T10": 10, "T12": 12, "T14": 14, "T16": 16}
    meta = [{"sample": f"S_{g}", "group": g, "day": 0 if g == "H" else 2, "temp": t} for g, t in temps.items()]
    g12 = lambda m: 0 if m["temp"] is None else 3 * np.exp(-((m["temp"] - 12) / 3) ** 2)  # noqa: E731
    g5 = lambda m: 0 if m["temp"] is None else 3 * np.exp(-((m["temp"] - 5) / 3) ** 2)  # noqa: E731
    write_expr("P6temp", meta, {tuple(SUG + [500]): g12, tuple(CW + LTO + B + [501]): g5}, maturity=0.3, kind="tpm")

    # ---------- P6mat（熟度系列）----------
    meta = [{"sample": f"M{d}_{r}", "group": f"M{d}", "treat": "none", "day": d} for d in (147, 168, 175, 224) for r in (1, 2, 3)]
    meta += [{"sample": f"ETH_{r}", "group": "ETH", "treat": "ethylene", "day": ""} for r in (1, 2, 3)]
    mat = lambda m: 0 if m["day"] == "" else 2 * (m["day"] - 147) / 77  # noqa: E731
    write_expr("P6mat", meta, {tuple(MUP): mat, tuple(MDN): lambda m: -mat(m), tuple(E): lambda m: 2.5 * (m["treat"] == "ethylene")},
               maturity=0.0)

    # ---------- P4・P9（ヘイワード、エチレン）----------
    for d_ in (0, 3, 5, 7):
        de("P4", f"ethylene_d{d_}", {tuple(E + B): 1.5 + d_ / 3})
        de("P4", f"mcp_d{d_}", {tuple(E): -1})
    for d_ in (3, 5, 7):
        de("P4", f"mcp_time_d{d_}", {tuple(SUG): 0.6 + d_ / 7})
    meta = [{"sample": f"P4_{t}_{d}_{r}", "group": f"{t}_{d}", "treat": t, "day": d} for t in "CEM" for d in (0, 3, 5, 7) for r in (1, 2, 3)]
    write_expr("P4", meta, {tuple(E + B + [502]): lambda m: (m["treat"] == "E") * (1 + m["day"] / 3),
                            tuple(SUG + [500]): lambda m: m["day"] / 4}, maturity=0.6)
    de("P9", "ethylene_1d", {tuple(E + B): 2})
    de("P9", "ethylene_4d", {tuple(E + B): 3})
    meta = [{"sample": f"P9_{g}_{r}", "group": g, "treat": g[:-2], "day": g[-2]} for g in ("CK1d", "ETH1d", "CK4d", "ETH4d") for r in (1, 2, 3)]
    write_expr("P9", meta, {tuple(E + B): lambda m: 2.5 * (m["treat"] == "ETH")}, maturity=0.5)

    # ---------- P12（金艶、自然追熟）----------
    sig = lambda d, c: 2.5 / (1 + np.exp(-(d - c) * 1.2))  # noqa: E731
    meta = [{"sample": f"P12_D{d}_{r}", "group": f"D{d}", "treat": "", "day": d} for d in (1, 3, 5, 7, 9, 11, 13) for r in (1, 2, 3)]
    write_expr("P12", meta, {tuple(SUG + [500]): lambda m: sig(m["day"], 4), tuple(CW + LTO + [501]): lambda m: sig(m["day"], 9),
                             tuple(E + B + [502]): lambda m: sig(m["day"], 7)}, maturity=0.9)
    for d_ in (3, 5, 7, 9, 11, 13):
        de("P12", f"d{d_}", {tuple(SUG): sig(d_, 4) - sig(1, 4), tuple(CW): sig(d_, 9) - sig(1, 9), tuple(E): sig(d_, 7) - sig(1, 7)})

    # ---------- P4 Table S3 の形の「論文のリスト」（s1/16 の確認用）----------
    # 論文は E の遺伝子のうち 3/4 を報告し、関係ない遺伝子も 10 個混ぜた、という設定
    (ROOT / "data_raw/P4").mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(ROOT / "data_raw/P4/TableS3_timecourse_DEGs_ET_MCP.xlsx") as xw:
        for d_ in (0, 3, 5, 7):
            up = [GENES[i] for i in E[:45]] + [GENES[i] for i in range(N - 30, N - 20)]
            pd.DataFrame([[f"{len(up)} genes (synthetic)", None]] + [[g, "x"] for g in up]).to_excel(
                xw, sheet_name=f"{d_}D upET & downMCP", index=False, header=False)
            pd.DataFrame([["0 genes (synthetic)", None], [GENES[N - 5], "x"]]).to_excel(
                xw, sheet_name=f"{d_}D downET & upMCP", index=False, header=False)

    # ---------- P20（補足資料の発現量の表。金棠・紅陽）----------
    (ROOT / "data_raw/P20").mkdir(parents=True, exist_ok=True)
    for f, amp, mat_lv in (("mmc3.xlsx", 2.5, 0.7), ("mmc4.xlsx", 1.5, 0.4)):
        cols, X = [], []
        for g in ("Harvest", "ETH", "CT", "RT"):
            for r in (1, 2, 3):
                v = BASE + rng.normal(0, 0.15, N)
                v[MUP] += 2 * mat_lv
                v[MDN] -= 2 * mat_lv
                if g == "ETH":
                    v[E + B] += 2.5
                if g == "CT":
                    v[L + B + [500, 501]] += amp
                if g == "RT":
                    v[SUG + [500]] += 1.2           # 糖化と CTS1 は室温でも少し上がる（細胞壁は上がらない）
                cols.append(f"{g}-{r}")
                X.append(np.maximum(2 ** v - 1, 0))
        df = pd.DataFrame(np.array(X).T.round(3), columns=cols)
        df.insert(0, "Gene description", "synthetic")
        df.insert(0, "Gene_ID", GENES)
        with pd.ExcelWriter(ROOT / f"data_raw/P20/{f}") as xw:
            pd.DataFrame({"note": ["synthetic"]}).to_excel(xw, sheet_name="Header", index=False)
            df.to_excel(xw, sheet_name="Data", index=False)

    # ---------- P10・P17（エチレン処理直後の時系列。同じ実験の試料を2本の論文が別の時刻で報告）----------
    # 遺伝子 0〜29 はエチレンで早く（2〜4 時間）、30〜59 は遅く（14 時間以降）上がる。両方の表に 0〜19 と 30〜39 を載せる
    early, late = E[:30], E[30:60]
    def ee_value(i, t):
        if t == "CK24":
            return BASE[i]
        h = int(t[1:]) if t.startswith("E") else 0
        on = 2 if i in early else 14
        return BASE[i] + (2.5 if h >= on else 0.0)
    shared = early[:20] + late[:10]
    for name, t0, times, genes in (("P10", "CS0", (2, 6, 10, 14, 18, 22, 24), early + late[:10]),
                                   ("P17", "CK0", (4, 8, 16, 24), shared + late[10:30])):
        groups = [t0] + [f"E{h}" for h in times] + ["CK24"]
        rows = []
        for i in genes:
            row = {"gene_id": GENES[i]}
            for g in groups:
                for r in "ABC":
                    # 同じ実験なので、両方の表にある時刻（処理前・E24・CK24）は同じ値にする
                    jitter = np.random.default_rng(i * 100 + ord(r) + (0 if g in (t0, "E24", "CK24") else sum(map(ord, g)) % 97)).normal(0, 0.1)
                    v = ee_value(i, "E0" if g == t0 else g) + jitter
                    row[f"FPKM.{g}_{r}"] = round(float(2 ** v), 3)
            rows.append(row)
        (ROOT / f"data_raw/{name}").mkdir(parents=True, exist_ok=True)
        with pd.ExcelWriter(ROOT / f"data_raw/{name}/mmc2.xlsx") as xw:
            sheet = "Table S1" if name == "P10" else "Sheet1"
            pd.DataFrame([["synthetic"]]).to_excel(xw, sheet_name=sheet, index=False, header=False)
            pd.DataFrame(rows).to_excel(xw, sheet_name=sheet, index=False, startrow=1)

    # ---------- 転写因子の一覧と JASPAR（偽）----------
    fams = ["AP2/ERF", "NAC", "EIN3", "MYB", "bHLH", "WRKY", "bZIP", "Dof"]
    w(ROOT / "work/tf_list_synthetic.tsv", "".join(f"{GENES[i]}\t{fams[(i - 500) % len(fams)]}\n" for i in TF))

    def meme(name, cons):
        rows = []
        for c in cons:
            p = [0.04] * 4
            p["ACGT".index(c)] = 0.88
            rows.append(" ".join(f"{x:.3f}" for x in p))
        return f"MOTIF {name}\nletter-probability matrix: alength= 4 w= {len(cons)}\n" + "\n".join(rows) + "\n\n"
    w(ROOT / "refs/jaspar/JASPAR_CORE_plants_nonredundant_meme.txt",
      "MEME version 4\n\nALPHABET= ACGT\n\n" + meme("MA0001.1 DREB2A", "ACCGAC") + meme("MA0002.1 ANAC019", "CATGTG")
      + meme("MA0003.1 WRKY40", "TTGACC"))

    # ---------- ゲノムと GFF ----------
    gc = rng.uniform(0.3, 0.5, N)
    chrom, gff, pos = [], ["##gff-version 3"], 0
    for i, g in enumerate(GENES):
        L_ = 2400
        p = [(1 - gc[i]) / 2, gc[i] / 2, gc[i] / 2, (1 - gc[i]) / 2]
        seq = list("".join(rng.choice(list("ACGT"), L_, p=p)))
        site = {**{k: "ACCGAC" for k in SUG}, **{k: "CATGTG" for k in CW}}.get(i)
        if site:
            for k in range(3):
                q = 900 + k * 300
                seq[q:q + 6] = list(site)
        chrom.append("".join(seq))
        st = pos + 2000
        gff.append(f"chr1\tsyn\tgene\t{st + 1}\t{st + 400}\t.\t+\t.\tID=gene:{g}")
        pos += L_
    (ROOT / "refs/red5").mkdir(parents=True, exist_ok=True)
    # Ensembl の Red5 と同じ形の見出し（転写産物 = PSR 番号、遺伝子 = CEY00_Acc）。s0_names/01b の確認用。
    # 最後の遺伝子だけ転写産物を2本にする
    with gzip.open(ROOT / "refs/red5/Syn.cdna.all.fa.gz", "wt") as f:
        for k, g in enumerate(GENES[:50] + [GENES[49]]):
            f.write(f">PSR{80000 + k} cdna primary_assembly:Syn:LG1:1:300:1 gene:CEY00_{g} gene_biotype:protein_coding\n"
                    + "".join(random.choice("ACGT") for _ in range(300)) + "\n")
    with gzip.open(ROOT / "refs/red5/Syn.dna.toplevel.fa.gz", "wt") as f:
        f.write(">chr1\n" + "".join(chrom) + "\n")
    with gzip.open(ROOT / "refs/red5/Syn.1.gff3.gz", "wt") as f:
        f.write("\n".join(gff) + "\n")

    # ---------- 果実の測定値 ----------
    def progress(k, t):
        return 1 - np.exp(-(k * t) ** 2)

    def ks(T, f):  # 軟化と酸：8°C 付近で最大
        return f * (0.002 + 0.05 * np.exp(-((T - 8) / 5) ** 2))

    def kg(T, f):  # SSC・デンプン：涼温でも速いが、20°C でも進む
        return f * (0.012 + 0.0015 * T + 0.03 * np.exp(-((T - 8) / 5) ** 2))

    rows = []

    def add(study, fig, cv, trt, T, eth, mcp, days, f=1.0, F0=60, S0=7, ext_k=None):
        for d in days:
            a = progress(ext_k[0] if ext_k else ks(T, f), d)
            b = progress(ext_k[1] if ext_k else kg(T, f), d)
            rows.append({"論文ID": study, "図表": fig, "品種": cv, "処理名": trt, "温度(°C)": T, "エチレン": eth, "1-MCP": mcp,
                         "日数": d, "硬度(N)": round(F0 - (F0 - 5) * a + rng.normal(0, 1), 1),
                         "SSC(%)": round(S0 + 9 * b + rng.normal(0, 0.2), 2), "TA(%)": round(1.6 - 1.1 * a + rng.normal(0, 0.03), 2),
                         "デンプン(mg/g)": round(60 - 55 * b + rng.normal(0, 1), 1), "収穫日": ""})
    for cv, f in (("Rainbow Red", 1.3), ("Sanuki Gold", 1.0), ("Hayward", 0.5)):
        for T in (0, 5, 10, 15, 20):
            for mcp in ("なし", "あり"):
                add("P25", "Fig1", cv, f"{T}C_{mcp}", T, "なし", mcp, (0, 14, 28, 42, 56), f)
    for cv, f in (("Jintang3", 1.2), ("Hongyang", 1.0), ("Cuixiang", 0.7)):
        for T in (1, 5, 10, 15, 20):
            add("P20", "SFig3-5", cv, f"{T}C", T, "なし", "あり", (0, 2, 8, 15, 22, 30), f * 1.8)
    for cv in ("Jintang3", "Hongyang"):
        add("P20", "SFig2,7", cv, "ETH", 20, "エチレン", "なし", (0, 1, 2, 3, 5, 7), ext_k=(0.35, 0.3))
    add("P21", "Fig1", "Sanuki Gold", "LT5C_4w", 5, "なし", "あり", (0, 7, 14, 21, 28))
    add("P21", "Fig1", "Sanuki Gold", "RT20C_4w", 20, "なし", "あり", (0, 7, 14, 21, 28))
    add("P21", "Fig1", "Sanuki Gold", "Prop5d", 20, "プロピレン", "なし", (0, 1, 3, 5), ext_k=(0.3, 0.3))
    add("P12", "Fig1", "Jinyan", "自然追熟", 20, "なし", "なし", (1, 3, 5, 7, 9, 11, 13), ext_k=(0.12, 0.2))
    for trt, k in (("C", (0.05, 0.08)), ("E", (0.25, 0.25)), ("M", (0.02, 0.05))):
        add("P4", "Fig1", "Hayward", trt, 20, "エチレン" if trt == "E" else "なし", "あり" if trt == "M" else "なし", (0, 3, 5, 7), ext_k=k)
    fv = pd.DataFrame(rows)
    (ROOT / "data").mkdir(exist_ok=True)
    fv.to_csv(ROOT / "data/fruit_values.csv", index=False)
    fv.to_csv(ROOT / "data/fig_values.csv", index=False)     # 付録のモデル用（同じ列名）
    mp = ["dataset\tgroup\tfruit_study\tfruit_cultivar\tfruit_treatment\tfruit_day"]
    mp += ["P21\tD0\tP21\tSanuki Gold\tLT5C_4w\t0", "P21\tProp5d\tP21\tSanuki Gold\tProp5d\t5",
           "P21\tLT5C_4w\tP21\tSanuki Gold\tLT5C_4w\t28", "P21\tRT20C_4w\tP21\tSanuki Gold\tRT20C_4w\t28"]
    mp += [f"P12\tD{d}\tP12\tJinyan\t自然追熟\t{d}" for d in (1, 3, 5, 7, 9, 11, 13)]
    mp += [f"P4\t{t}_{d}\tP4\tHayward\t{t}\t{d}" for t in "CEM" for d in (0, 3, 5, 7)]
    mp += ["P20_JT\tHarvest\tP20\tJintang3\t5C\t0", "P20_JT\tCT\tP20\tJintang3\t5C\t8", "P20_JT\tRT\tP20\tJintang3\t20C\t8",
           "P20_JT\tETH\tP20\tJintang3\tETH\t2", "P20_HY\tHarvest\tP20\tHongyang\t10C\t0", "P20_HY\tCT\tP20\tHongyang\t10C\t15",
           "P20_HY\tRT\tP20\tHongyang\t20C\t15", "P20_HY\tETH\tP20\tHongyang\tETH\t2"]
    w(ROOT / "config/sample_fruit_map.tsv", "\n".join(mp) + "\n")
    print("偽データを作りました")


if __name__ == "__main__":
    main()
