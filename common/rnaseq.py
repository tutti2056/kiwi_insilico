"""RNA-seq の結果を読むための共通の関数（s1〜s5 のスクリプトで使う）。

決まりごと
  - 研究（データ名）ごとの結果は results/rnaseq/<データ名>/ にある（s0_rnaseq/05_deseq2.R の出力）。
      de_<比較名>.tsv  : gene, log2FoldChange, lfc_shrunk（apeglm で縮小した倍率）, padj ...
      gene_vst.tsv     : 遺伝子 × 試料（VST）
      gene_tpm.tsv     : 遺伝子 × 試料（TPM）
      samples_used.tsv : 試料と条件
  - P20 のように生データが無く全遺伝子の発現量の表がある研究は、s0_rnaseq/07_import_expression.py で同じ形にする
    （差の検定の表しか無い研究は 06_import_tables.py）。
  - 研究をまたいで発現量をそのまま混ぜない。研究内の倍率か、研究内で標準化した値だけを使う。
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.util import ROOT, load_config, log  # noqa: E402,F401

RES = ROOT / "results" / "rnaseq"
SIG_PADJ = 0.05
SIG_LFC = 1.0


def dataset_info() -> dict[str, dict]:
    """全データの一覧（datasets.yaml の研究 ＋ import_expression.yaml で補足表から取り込む研究）。"""
    info = {k: v for k, v in load_config("datasets.yaml")["datasets"].items() if v.get("source") != "tables"}
    p = ROOT / "config" / "import_expression.yaml"
    if p.exists():
        for k, v in (load_config("import_expression.yaml").get("datasets") or {}).items():
            info[k] = {**v, "source": "expression_table"}
    return info


def out_dir(step: str) -> Path:
    """results/<step>/ を作って返す（例: out_dir("s1")）。"""
    p = ROOT / "results" / step
    p.mkdir(parents=True, exist_ok=True)
    return p


def strip_ver(idx) -> pd.Index:
    """遺伝子IDを Acc00001 の形にそろえる（CEY00_Acc00001.1 なども。common.util.strip_version と同じ規則）。"""
    from common.util import strip_version
    return pd.Index([strip_version(str(i)) for i in idx])


def _dedup(d: pd.DataFrame) -> pd.DataFrame:
    d.index = strip_ver(d.index)
    return d[~d.index.duplicated()]


def load_de(name: str, contrast: str) -> pd.DataFrame | None:
    p = RES / name / f"de_{contrast}.tsv"
    if not p.exists():
        return None
    d = pd.read_csv(p, sep="\t").set_index("gene")
    if "lfc_shrunk" not in d.columns:
        d["lfc_shrunk"] = np.nan
    return _dedup(d)


def rank_stat(de: pd.DataFrame) -> pd.Series:
    """順位づけに使う倍率。縮小した倍率があればそれ、無ければ通常の倍率。"""
    s = de["lfc_shrunk"]
    return s.where(s.notna(), de["log2FoldChange"]).astype(float)


def load_matrix(name: str, kind: str = "vst") -> pd.DataFrame | None:
    p = RES / name / f"gene_{kind}.tsv"
    if not p.exists():
        return None
    return _dedup(pd.read_csv(p, sep="\t").set_index("gene"))


def load_samples(name: str) -> pd.DataFrame | None:
    p = RES / name / "samples_used.tsv"
    if p.exists():
        return pd.read_csv(p, sep="\t", dtype=str).set_index("sample")
    p = ROOT / "metadata" / f"{name}_samplesheet.tsv"
    if p.exists():
        d = pd.read_csv(p, sep="\t", dtype=str)
        return d[d["group"] != "要確認"].set_index("sample")
    return None


def expression(name: str) -> tuple[pd.DataFrame | None, pd.DataFrame | None]:
    """研究内の解析に使う発現量（VST、無ければ log2(TPM+1)）と試料表。"""
    smp = load_samples(name)
    m = load_matrix(name, "vst")
    if m is None:
        t = load_matrix(name, "tpm")
        m = None if t is None else np.log2(t + 1)
    if m is None or smp is None:
        return None, None
    cols = [c for c in m.columns if c in smp.index]
    return m[cols], smp.loc[cols]


_SINGSCORE_INPUTS: dict[str, pd.DataFrame] | None = None


def singscore_inputs() -> dict[str, pd.DataFrame]:
    """singscore（研究をまたいで比べるスコア）用の発現量：全研究に共通する遺伝子だけの log2(TPM+1)。
    singscore は1試料の中の順位で決まるが、順位を付ける遺伝子の集まりが研究ごとに違うと（DESeq2 の数え上げの絞り込み、
    P20 の TPM ≥ 1 の絞り込みなど）スコアの水準がずれる。そこで絞り込む前の TPM を使い、全研究に共通する遺伝子にそろえる。
    TPM の表が無い研究だけ expression() の値を使う。"""
    global _SINGSCORE_INPUTS
    if _SINGSCORE_INPUTS is not None:
        return _SINGSCORE_INPUTS
    mats = {}
    for name in dataset_info():
        smp = load_samples(name)
        t = load_matrix(name, "tpm")
        if t is not None and smp is not None:
            m = np.log2(t[[c for c in t.columns if c in smp.index]] + 1)
        else:
            m = expression(name)[0]
        if m is not None and m.shape[1]:
            mats[name] = m
    if not mats:
        _SINGSCORE_INPUTS = {}
        return _SINGSCORE_INPUTS
    common = sorted(set.intersection(*[set(m.index) for m in mats.values()]))
    big = max(len(m) for m in mats.values())
    log(f"singscore：全 {len(mats)} 研究に共通する {len(common)} 遺伝子で順位を付けます（一番多い研究は {big}）")
    if len(common) < 0.5 * big:
        small = min(mats, key=lambda k: len(mats[k]))
        log(f"  ※ 共通の遺伝子が少なめです。遺伝子の少ない研究（{small}: {len(mats[small])}）の表を確認してください")
    _SINGSCORE_INPUTS = {k: v.loc[common] for k, v in mats.items()}
    return _SINGSCORE_INPUTS


def within_z(m: pd.DataFrame) -> pd.DataFrame:
    """遺伝子ごとに、その研究の試料の中で平均0・標準偏差1にそろえる。"""
    sd = m.std(axis=1, ddof=1).replace(0, np.nan)
    return m.sub(m.mean(axis=1), axis=0).div(sd, axis=0)


def direction(de: pd.DataFrame | None, padj: float = SIG_PADJ, lfc: float = SIG_LFC) -> pd.Series:
    """+1（上がる）/ -1（下がる）/ 0。padj の無い表（反復なし）は倍率だけで判定する。"""
    if de is None:
        return pd.Series(dtype=int)
    s = pd.Series(0, index=de.index)
    ok = de["padj"].fillna(1) < padj if de["padj"].notna().any() else pd.Series(True, index=de.index)
    s[ok & (de["log2FoldChange"] >= lfc)] = 1
    s[ok & (de["log2FoldChange"] <= -lfc)] = -1
    return s


def group_means(mat: pd.DataFrame, samples: pd.DataFrame, by: str = "group") -> pd.DataFrame:
    common = [s for s in mat.columns if s in samples.index]
    g = samples.loc[common, by]
    return mat[common].T.groupby(g.values).mean().T


def p6_lfc(name: str = "P6temp", min_tpm: float = 1.0) -> pd.DataFrame | None:
    """反復の無い P6 の温度データ：各温度の log2(TPM+1) − 収穫時（H）。列は温度（°C）。"""
    tpm, smp = load_matrix(name, "tpm"), load_samples(name)
    if tpm is None or smp is None:
        return None
    gm = group_means(tpm, smp)
    if "H" not in gm.columns:
        return None
    temps = {c: float(c[1:]) for c in gm.columns if c.startswith("T") and c[1:].replace(".", "").isdigit()}
    if not temps:
        return None
    gm = gm[gm.max(axis=1) >= min_tpm]
    lg = np.log2(gm + 1)
    out = lg[list(temps)].sub(lg["H"], axis=0)
    out.columns = [temps[c] for c in out.columns]
    return out[sorted(out.columns)]


def read_gene_sets(path: Path) -> dict[str, set[str]]:
    """gene, set の2列の表から {集合名: 遺伝子の集合}。"""
    d = pd.read_csv(path, sep="\t")
    return {k: set(strip_ver(v["gene"])) for k, v in d.groupby(d.columns[1])}


def gene_families() -> pd.DataFrame | None:
    p = ROOT / "results" / "s0_names" / "gene_families.tsv"
    if not p.exists():
        return None
    f = pd.read_csv(p, sep="\t").drop_duplicates("gene")
    f["gene"] = strip_ver(f["gene"])
    return f.set_index("gene")


def positive_control_targets(cfg: dict) -> set[str]:
    """陽性対照（CTS1 → BAM3.3・BAM3.5、P20）の標的の Red5 遺伝子。
    標的は analysis.yaml の targets（BAM3.5 = Acc28966、BAM3.3 = Acc28117。P6 Fig 3 の番号）。
    P20 は BAM3.3 を GenBank（PQ932602）でしか報告しておらず、BAM3.1（Acc15874）とアミノ酸で 92% 以上一致するので、
    配列で Red5 に当てた結果は「ほぼ同一」のときだけ足す（近い別の遺伝子を BAM3.3 として扱わないため）。"""
    targets = set(cfg["positive_control"]["targets"])
    pm = ROOT / "results/s0_names/paper_name_mapping.tsv"
    if pm.exists():
        m = pd.read_csv(pm, sep="\t", dtype=str)
        m = m[(m["paper"] == "P20") & (m["name_in_paper"] == "AcBAM3.3")]
        if "confidence" in m.columns:
            bad = m[~m["confidence"].fillna("").str.startswith(("IDで", "配列がほぼ"))]
            for _, r in bad.iterrows():
                log(f"陽性対照：P20 の AcBAM3.3 は Red5 の {r['red5_gene'] or '（なし）'} に「{r['confidence']}」なので標的に入れません"
                    "（BAM3.1 などの近い遺伝子を BAM3.3 とみなさないため）")
            m = m.drop(bad.index)
        targets |= set(m["red5_gene"].dropna())
    return targets


def gene_labels() -> pd.Series:
    """遺伝子ID → 表示名（注目遺伝子リストと BAM の統一名から）。"""
    lab: dict[str, str] = {}
    fg = ROOT / "config" / "focus_genes.tsv"
    if fg.exists():
        for r in csv.DictReader(open(fg, encoding="utf-8"), delimiter="\t"):
            lab[r["gene_id"]] = r["label"]
    bt = ROOT / "results" / "s0_names" / "bam_name_table.tsv"
    if bt.exists():
        for r in csv.DictReader(open(bt, encoding="utf-8"), delimiter="\t"):
            nm = r["proposed_name"]
            if r.get("names_in_papers"):
                nm += f" [{r['names_in_papers']}]"
            lab[r["red5_gene"]] = nm
    return pd.Series(lab, dtype=str)


def bh(p) -> np.ndarray:
    """Benjamini–Hochberg の補正p値（NaN はそのまま）。"""
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    q = p[ok]
    o = np.argsort(q)
    r = q[o] * len(q) / np.arange(1, len(q) + 1)
    r = np.minimum(1, np.minimum.accumulate(r[::-1])[::-1])
    tmp = np.empty_like(r)
    tmp[o] = r
    out[ok] = tmp
    return out


def auc_and_p(stat: pd.Series, in_set: pd.Series) -> tuple[float, float, int]:
    """集合の遺伝子が順位の上側に偏るか。AUC（0.5 で偏りなし）と Mann–Whitney の片側 p 値。"""
    from scipy.stats import mannwhitneyu
    s = stat.dropna()
    m = in_set.reindex(s.index).fillna(False).astype(bool)
    a, b = s[m], s[~m]
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan, int(len(a))
    u, p = mannwhitneyu(a, b, alternative="greater")
    return float(u / (len(a) * len(b))), float(p), int(len(a))


def _trigamma_inverse(x: float) -> float:
    """trigamma の逆関数（limma の trigammaInverse と同じ Newton 法）。"""
    from scipy.special import polygamma
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y += dif
        if -dif / y < 1e-8:
            break
    return float(y)


def moderated_t(x: pd.DataFrame, a: list[str], b: list[str], groups: pd.Series | None = None) -> pd.DataFrame:
    """2群（a 対 b）の比較を、limma の eBayes と同じ考え方の「縮小した分散」の t 検定で行う。
    x は log2 の発現量（遺伝子 × 試料）。数え上げ（counts）が無く、正規化済みの発現量しか無いデータ用。
    groups（試料 → 群）を渡すと、limma で全群を1つの式に当てはめたときと同じく、x の全試料の群内分散から
    遺伝子ごとの分散を見積もる（自由度 = 試料数 − 群数。2群だけより自由度が大きい）。
    返り値: log2FoldChange（a − b の平均の差）, t, pvalue, padj, d0（事前の自由度）, s0sq"""
    from scipy.special import digamma, polygamma
    from scipy.stats import norm, t as tdist
    xa, xb = x[a].to_numpy(float), x[b].to_numpy(float)
    na, nb = xa.shape[1], xb.shape[1]
    diff = xa.mean(axis=1) - xb.mean(axis=1)
    if groups is None:
        df = na + nb - 2
        s2 = (((xa - xa.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)
              + ((xb - xb.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)) / df
    else:
        g = groups.reindex(x.columns)
        ss, df = np.zeros(len(x)), 0
        for _, cols in g.groupby(g.values).groups.items():
            v = x[list(cols)].to_numpy(float)
            ss += ((v - v.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)
            df += v.shape[1] - 1
        s2 = ss / df
    ok = s2 > 1e-12
    z = np.log(s2[ok])
    e = z - digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        s0sq = float(np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2)))
        post = (d0 * s0sq + df * s2) / (d0 + df)
        dft = df + d0
    else:                       # 分散がそろっている → 事前分布の自由度は無限大
        d0, s0sq = np.inf, float(np.exp(emean))
        post = np.full_like(s2, s0sq)
        dft = np.inf
    tstat = diff / np.sqrt(post * (1 / na + 1 / nb))
    p = 2 * (tdist.sf(np.abs(tstat), dft) if np.isfinite(dft) else norm.sf(np.abs(tstat)))
    out = pd.DataFrame({"log2FoldChange": diff, "t": tstat, "pvalue": p}, index=x.index)
    out["padj"] = bh(out["pvalue"])
    out.attrs.update({"d0": d0, "s0sq": s0sq})
    return out


def setup_plot():
    from common.util import setup_matplotlib
    return setup_matplotlib()
