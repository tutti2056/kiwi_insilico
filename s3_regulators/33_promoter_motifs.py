"""s3-33：上流配列の結合配列（モチーフ）を、遺伝子の集合ごとに比べる（解析3、RQ3・H3）。

集合（s1 の分類 × s0 の遺伝子ファミリー）
  LT_cellwall / LT_sugar   : 低温だけで上がる 細胞壁 / 糖化 の遺伝子
  ETH_cellwall / ETH_sugar : エチレンだけで上がる 細胞壁 / 糖化 の遺伝子
  LT_all / ETH_all         : 低温だけ / エチレンだけ の全遺伝子
比べ方
  (1) 集合 対 GC 含量をそろえた背景：上流の GC 含量の階級が同じ遺伝子から、1遺伝子あたり background_per_gene 個を選ぶ。
      短い配列は GC の多い領域で偶然に増えるため、背景の GC をそろえる。モチーフを持つ遺伝子の割合を Fisher 検定（片側）で比べる。
  (2) 集合 対 集合：LT_cellwall と LT_sugar で、モチーフを持つ割合が違うか（Fisher 検定、両側）。H3 の判定に使う。
  数え方は2つ：config/motifs.tsv の既知の配列（正規表現）と、JASPAR の植物の結合配列（PWM）。
  PWM の一致は、背景の塩基組成のもとで1位置あたり p ≤ pwm_pvalue（既定 1e-4、FIMO と同じ）になるスコアとする。
  陽性対照：BAM3.3・BAM3.5 の上流に DRE があるか（P20 で CTS1 が結合すると示された）。

使い方: python s3_regulators/33_promoter_motifs.py
入力  : refs/red5/*.dna.toplevel.fa.gz、*.gff3.gz、results/s1/gene_classes.tsv、results/s0_names/gene_families.tsv
        PWM は refs/jaspar/ のファイル（無ければ analysis.yaml の pwm_url から取得を試みる。取れなければ PWM は飛ばす）
出力  : results/s3/
  upstream.fa                 … 上流配列
  motif_counts.tsv            … 遺伝子 × 既知配列 の個数（両鎖）と GC 含量
  motif_enrichment.tsv        … (1) の結果（method = regex / pwm）
  motif_set_vs_set.tsv        … (2) の結果
  positive_control_motif.tsv  … 陽性対照の DRE
"""
from __future__ import annotations

import csv
import glob
import re
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, bh, gene_families, load_config, log, out_dir, positive_control_targets, strip_ver  # noqa: E402
from common.util import open_text  # noqa: E402

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_genome(p: str) -> dict[str, str]:
    seqs, cur, buf = {}, None, []
    with open_text(p) as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf).upper()
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if cur:
        seqs[cur] = "".join(buf).upper()
    return seqs


def genes_from_gff(p: str):
    with open_text(p) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "gene":
                continue
            attrs = dict(a.split("=", 1) for a in c[8].split(";") if "=" in a)
            yield strip_ver([attrs.get("ID", "")])[0], c[0], int(c[3]), int(c[4]), c[6]   # CEY00_Acc… → Acc…


def upstream(genome, chrom, start, end, strand, n) -> str:
    s = genome.get(chrom)
    if s is None:
        return ""
    return s[max(0, start - 1 - n): start - 1] if strand == "+" else revcomp(s[end: end + n])


def rc_regex(rx: str) -> str:
    toks = re.findall(r"\[[^\]]+\]|.", rx)
    return "".join("[" + "".join(sorted(revcomp(t[1:-1]))) + "]" if t.startswith("[") else revcomp(t)
                   for t in reversed(toks))


def count(seq: str, pat, rc_pat) -> int:
    return len(pat.findall(seq)) + (len(rc_pat.findall(seq)) if rc_pat.pattern != pat.pattern else 0)


# ---------- PWM ----------
def read_meme(p: Path) -> dict[str, np.ndarray]:
    mats, name, rows, inmat = {}, None, [], False
    for line in open(p, encoding="utf-8", errors="ignore"):
        if line.startswith("MOTIF"):
            if name and rows:
                mats[name] = np.array(rows, float)
            parts = line.split()
            name = " ".join(parts[1:3]) if len(parts) > 2 else parts[1]
            rows, inmat = [], False
        elif line.startswith("letter-probability"):
            inmat = True
        elif inmat:
            v = line.split()
            if len(v) == 4:
                try:
                    rows.append([float(x) for x in v])
                except ValueError:
                    inmat = False
            elif rows:
                inmat = False
    if name and rows:
        mats[name] = np.array(rows, float)
    return mats


def encode(s: str) -> np.ndarray:
    lut = np.full(256, 0, dtype=np.int8)
    for i, c in enumerate("ACGT"):
        lut[ord(c)] = i
    return lut[np.frombuffer(s.encode(), dtype=np.uint8)]


def pwm_hit(seq_i: np.ndarray, W: np.ndarray, thr: float) -> bool:
    w = len(W)
    if len(seq_i) < w:
        return False
    idx = seq_i[np.arange(len(seq_i) - w + 1)[:, None] + np.arange(w)]
    return bool((W[np.arange(w), idx].sum(axis=1) >= thr).any())


def pvalue_threshold(W: np.ndarray, bg: np.ndarray, pval: float, scale: int = 100) -> float:
    """背景の塩基組成のもとで P(スコア ≥ 閾値) ≤ pval になる最小の閾値を、スコアの分布を厳密に計算して求める
    （FIMO と同じ考え方）。完全一致でも pval を超える短いモチーフは、完全一致のスコアを閾値にする。"""
    Wi = np.round(W * scale).astype(int)
    lo = Wi.min(axis=1)
    dist = np.array([1.0])
    for j in range(len(Wi)):
        width = Wi[j].max() - lo[j] + 1
        step = np.zeros(width)
        for b in range(4):
            step[Wi[j, b] - lo[j]] += bg[b]
        dist = np.convolve(dist, step)
    tail = np.cumsum(dist[::-1])[::-1]          # tail[k] = P(スコア ≥ 最小 + k)
    ok = np.where(tail <= pval)[0]
    k = ok[0] if len(ok) else len(dist) - 1
    return (k + lo.sum() - 0.5) / scale


def load_pwms(cfg: dict) -> dict[str, np.ndarray]:
    mc = cfg["motifs"]
    f = ROOT / mc["pwm_file"]
    if not f.exists():
        try:
            f.parent.mkdir(parents=True, exist_ok=True)
            log(f"JASPAR を取得中: {mc['pwm_url']}")
            with urllib.request.urlopen(mc["pwm_url"], timeout=120) as r:
                f.write_bytes(r.read())
        except Exception as e:
            log(f"JASPAR を取得できませんでした（{e}）。PWM の解析は飛ばします。{f} に手で置けば使います。")
            return {}
    mats = read_meme(f)
    pats = [p.lower() for p in mc["pwm_name_patterns"]]
    sel = {k: v for k, v in mats.items() if any(p in k.lower() for p in pats)}
    log(f"PWM: {len(mats)} 個のうち {len(sel)} 個を使います")
    return sel


# ---------- 集合と背景 ----------
def build_sets(fam: pd.DataFrame, cls: pd.Series) -> dict[str, set]:
    cat = fam["category"].reindex(cls.index)
    sets = {"LT_all": set(cls.index[cls == "低温だけ"]), "ETH_all": set(cls.index[cls == "エチレンだけ"])}
    for c, tag in (("細胞壁", "cellwall"), ("糖化", "sugar")):
        sets[f"LT_{tag}"] = set(cls.index[(cls == "低温だけ") & (cat == c)])
        sets[f"ETH_{tag}"] = set(cls.index[(cls == "エチレンだけ") & (cat == c)])
    return {k: v for k, v in sets.items() if len(v) >= 3}


def matched_background(genes: set, gc: pd.Series, bins: int, k: int, rng) -> list[str]:
    q = pd.qcut(gc.rank(method="first"), bins, labels=False)
    pool = {b: [g for g in q.index[q == b] if g not in genes] for b in range(bins)}
    bg = []
    for g in genes:
        if g not in q.index:
            continue
        p = pool[q[g]]
        if p:
            bg += list(rng.choice(p, min(k, len(p)), replace=False))
    return bg


def enrich(has: pd.Series, a: set, b: list) -> tuple:
    a = [g for g in a if g in has.index]
    x1, n1 = int(has.reindex(a).sum()), len(a)
    x2, n2 = int(has.reindex(b).sum()), len(b)
    if n1 == 0 or n2 == 0:
        return np.nan, np.nan, np.nan, np.nan
    odds, p = fisher_exact([[x1, n1 - x1], [x2, n2 - x2]], alternative="greater")
    return x1 / n1, x2 / n2, odds, p


def main() -> None:
    cfg = load_config("analysis.yaml")
    mc = cfg["motifs"]
    n = mc["upstream_bp"]
    out = out_dir("s3")
    dna = glob.glob(str(ROOT / "refs/red5/*.dna.toplevel.fa.gz"))
    gff = glob.glob(str(ROOT / "refs/red5/*.gff3.gz"))
    if not dna or not gff:
        sys.exit("Red5 のゲノムと GFF がありません（s0_names/01 を先に）")
    log("ゲノムを読み込み中（数分かかります）")
    genome = read_genome(dna[0])
    ups = {}
    for gid, chrom, st, en, strand in genes_from_gff(gff[0]):
        s = upstream(genome, chrom, st, en, strand, n)
        if len(s) >= n * 0.5:
            ups[strip_ver([gid])[0]] = s
    del genome
    with open(out / "upstream.fa", "w") as f:
        for g, s in ups.items():
            f.write(f">{g}\n{s}\n")
    gc = pd.Series({g: (s.count("G") + s.count("C")) / max(1, len(s) - s.count("N")) for g, s in ups.items()})
    motifs = list(csv.DictReader(open(ROOT / "config/motifs.tsv", encoding="utf-8"), delimiter="\t"))
    pats = {m["name"]: (re.compile(f"(?=({m['regex']}))"), re.compile(f"(?=({rc_regex(m['regex'])}))")) for m in motifs}
    cnt = pd.DataFrame({k: {g: count(s, p, r) for g, s in ups.items()} for k, (p, r) in pats.items()})
    cnt["GC"] = gc.round(3)
    cnt.index.name = "gene"
    cnt.to_csv(out / "motif_counts.tsv", sep="\t")
    log(f"{len(cnt)} 遺伝子の上流 {n} bp を調べました")

    cls_p = ROOT / "results/s1/gene_classes.tsv"
    fam = gene_families()
    if not cls_p.exists() or fam is None:
        log("gene_classes.tsv か gene_families.tsv が無いので、比較は飛ばします")
        return
    cls = pd.read_csv(cls_p, sep="\t", index_col=0)["class"]
    cls.index = strip_ver(cls.index)
    cls = cls[cls.index.isin(cnt.index)]
    sets = build_sets(fam, cls)
    log("集合: " + ", ".join(f"{k}={len(v)}" for k, v in sets.items()))
    rng = np.random.default_rng(1)
    bgs = {k: matched_background(v, gc, mc["gc_bins"], mc["background_per_gene"], rng) for k, v in sets.items()}

    has = {f"regex:{k}": cnt[k] > 0 for k in pats}
    pwms = load_pwms(cfg)
    if pwms:
        genes = set().union(*sets.values(), *[set(b) for b in bgs.values()])
        enc = {g: (encode(ups[g]), encode(revcomp(ups[g]))) for g in genes if g in ups}
        bgf = np.array([(1 - gc.mean()) / 2, gc.mean() / 2, gc.mean() / 2, (1 - gc.mean()) / 2])
        for name, P in pwms.items():
            W = np.log2((P + 0.01) / (1.04 * bgf))
            thr = pvalue_threshold(W, bgf, mc["pwm_pvalue"])
            has[f"pwm:{name}"] = pd.Series({g: pwm_hit(f, W, thr) or pwm_hit(r, W, thr) for g, (f, r) in enc.items()})
    rows = []
    for setname, genes in sets.items():
        for mname, h in has.items():
            fs, fb, odds, p = enrich(h.astype(bool), genes, bgs[setname])
            rows.append({"set": setname, "n_genes": len(genes), "method": mname.split(":")[0],
                         "motif": mname.split(":", 1)[1], "frac_set": fs, "frac_background": fb,
                         "odds_ratio": odds, "p_greater": p})
    er = pd.DataFrame(rows)
    for m in er["method"].unique():
        k = er["method"] == m
        er.loc[k, "padj_BH"] = bh(er.loc[k, "p_greater"])
    er.sort_values("p_greater").round(4).to_csv(out / "motif_enrichment.tsv", sep="\t", index=False)

    vs = []
    for a, b in (("LT_cellwall", "LT_sugar"), ("ETH_cellwall", "ETH_sugar"), ("LT_all", "ETH_all")):
        if a not in sets or b not in sets:
            continue
        for mname, h in has.items():
            h = h.astype(bool)
            ga, gb = [g for g in sets[a] if g in h.index], [g for g in sets[b] if g in h.index]
            if not ga or not gb:
                continue
            xa, xb = int(h.reindex(ga).sum()), int(h.reindex(gb).sum())
            odds, p = fisher_exact([[xa, len(ga) - xa], [xb, len(gb) - xb]])
            vs.append({"set_a": a, "set_b": b, "method": mname.split(":")[0], "motif": mname.split(":", 1)[1],
                       "frac_a": xa / len(ga), "frac_b": xb / len(gb), "odds_ratio": odds, "p_two_sided": p})
    vs = pd.DataFrame(vs)
    if len(vs):
        vs["padj_BH"] = bh(vs["p_two_sided"])
    vs.round(4).to_csv(out / "motif_set_vs_set.tsv", sep="\t", index=False)

    pc = cfg["positive_control"]
    tg = list(pc["targets"]) + sorted(positive_control_targets(cfg) - set(pc["targets"]))
    pcm = pc["motif"]
    pd.DataFrame([{"gene": g, f"{pcm}_count": int(cnt[pcm].get(g, 0)) if g in cnt.index else np.nan,
                   "percentile_among_all_genes": round(float((cnt[pcm] < cnt[pcm].get(g, 0)).mean() * 100), 1)
                   if g in cnt.index else np.nan} for g in dict.fromkeys(tg)]).to_csv(
        out / "positive_control_motif.tsv", sep="\t", index=False)
    log(f"完了: {out}/motif_enrichment.tsv, motif_set_vs_set.tsv, positive_control_motif.tsv")


if __name__ == "__main__":
    main()
