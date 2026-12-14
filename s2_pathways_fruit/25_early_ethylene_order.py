"""s2-25：エチレン処理直後（0〜24 時間）の発現の順番を、論文の補足の発現表から調べる（RQ2 の補助）。

P10（Tong 2024）と P17（Li 2026）は、ヘイワードにエチレンを 24 時間処理し、2〜8 時間おきに RNA-seq をしている。
生データは公開されていないが、補足の表に「差次的発現遺伝子だけ」の FPKM（3反復）が載っている。
ここから、遺伝子ごとに「最初に有意に変わった時刻（立ち上がりの時刻）」を出し、
糖化（BAM など）と細胞壁の遺伝子のどちらが早く動くか、BAM の中ではどれが早いかを見る。

立ち上がりの時刻：時刻 0 と比べて |log2 倍率| ≥ lfc かつ Welch の t 検定で p < p_max になる状態が、
consecutive 時刻続けて同じ向きに起きた最初の時刻（config の consecutive、既定 2。偶然の早い「立ち上がり」を防ぐ）。
エチレンへの応答か：24 時間のエチレン区と 24 時間の対照区（CK24）を同じ基準で比べ、変わっていれば「エチレン依存」。

P10 と P17 は同じ RNA-seq の実験（同じ研究室）の試料を使っている：処理前・エチレン 24 時間・対照 24 時間の FPKM が
すべての遺伝子で完全に一致する。P10 は 2・6・10・14・18・22 時間、P17 は 4・8・16 時間を載せているので、
両方に載っている遺伝子は時刻を合わせて 1 本の時系列にする（config の merge）。独立した2つの研究としては数えない。

注意
  - 表は論文の著者が選んだ遺伝子だけ（P10 は糖化の酵素と転写因子の約100、P17 は約550）。
    ゲノム全体の割合や濃縮は出せない。順番の比較（どれが先か）にだけ使う。
  - 3反復の t 検定なので検出力は低い。立ち上がりの時刻は「これより遅くはない」程度の目安。

入力  : config/early_ethylene_tables.yaml、data_raw/P10/mmc2.xlsx、data_raw/P17/mmc2.xlsx
出力  : results/s2/early_ethylene_onset.tsv（遺伝子ごと）, early_ethylene_summary.tsv（群ごと）, early_ethylene.md
使い方: python s2_pathways_fruit/25_early_ethylene_order.py
"""
from __future__ import annotations

import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, gene_families, gene_labels, load_config, log, out_dir, strip_ver  # noqa: E402

PSEUDO = 0.1
warnings.filterwarnings("ignore", category=RuntimeWarning)


def read_table(spec: dict) -> tuple[pd.DataFrame, dict[str, float], str | None]:
    """FPKM の列を（時刻, 反復）に分ける。戻り値：log2(FPKM+0.1) の表、列→時刻、対照の列名の頭。"""
    d = pd.read_excel(ROOT / spec["file"], sheet_name=spec.get("sheet", 0), header=spec.get("header_row", 1))
    d = d[d[spec["id_col"]].astype(str).str.match(r"^Acc\d+")]
    d.index = strip_ver(pd.Index(d[spec["id_col"]].astype(str)))
    d = d[~d.index.duplicated()]
    pat = re.compile(spec["column_pattern"])          # 例 ^FPKM\.(CS0|E\d+|CK24)_[ABC]$
    cols, times = [], {}
    for c in d.columns:
        m = pat.match(str(c))
        if m:
            cols.append(c)
            times[c] = spec["time_of"].get(m.group(1), float(re.sub(r"\D", "", m.group(1)) or 0))
    x = np.log2(d[cols].apply(pd.to_numeric, errors="coerce") + PSEUDO)
    return x, times, spec.get("control_24h")


def md_table(df: pd.DataFrame) -> str:
    """Markdown の表（pandas の to_markdown は tabulate が要るので使わない）。"""
    cols = list(df.columns)
    fmt = lambda v: "" if (isinstance(v, float) and np.isnan(v)) else (f"{v:.3g}" if isinstance(v, float) else str(v))  # noqa: E731
    return "\n".join(["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
                     + ["| " + " | ".join(fmt(v) for v in r) + " |" for r in df.itertuples(index=False)])


def onset(x: pd.DataFrame, times: dict[str, float], ctrl: str | None, lfc: float, p_max: float, zero: str,
          consecutive: int = 1) -> pd.DataFrame:
    groups: dict[str, list[str]] = {}
    for c in x.columns:
        groups.setdefault(re.sub(r"_[A-Z]$", "", c), []).append(c)
    t0 = [c for g, cs in groups.items() if g.endswith(zero) for c in cs]
    eth = sorted({times[c] for c in x.columns if c not in t0 and not (ctrl and ctrl in c)})
    rows = []
    for gene, v in x.iterrows():
        base = v[t0].astype(float)
        first, way, lf_last = np.nan, 0, np.nan
        calls = []                                   # 時刻ごとの判定（+1 / −1 / 0）
        for t in eth:
            cs = [c for c in x.columns if times[c] == t and c not in t0 and not (ctrl and ctrl in c)]
            y = v[cs].astype(float)
            diff = y.mean() - base.mean()
            p = ttest_ind(y, base, equal_var=False).pvalue if y.std() + base.std() > 0 else (0.0 if diff != 0 else 1.0)
            calls.append(int(np.sign(diff)) if (abs(diff) >= lfc and p < p_max) else 0)
        # 補正なしの検定を時刻ごとに繰り返すので、1時刻だけの「有意」は偶然でも早い時刻に出やすい。
        # consecutive 時刻続けて同じ向きに有意な最初の時刻を立ち上がりとする（最後の時刻だけは続きが無いので1つで可）
        for i, c in enumerate(calls):
            run = calls[i:i + consecutive]
            if c != 0 and all(r == c for r in run) and (len(run) == consecutive or i + len(run) == len(calls)):
                first, way = eth[i], c
                break
        eth_dep = np.nan
        if ctrl:
            e_last = [c for c in x.columns if times[c] == max(eth) and not (ctrl and ctrl in c) and c not in t0]
            ck = [c for c in x.columns if ctrl in c]
            if e_last and ck:
                lf_last = v[e_last].astype(float).mean() - v[ck].astype(float).mean()
                pp = ttest_ind(v[e_last].astype(float), v[ck].astype(float), equal_var=False).pvalue
                eth_dep = bool(abs(lf_last) >= lfc and pp < p_max)
        rows.append({"gene": gene, "onset_h": first, "direction": way,
                     "log2FC_E_vs_CK_at_end": lf_last, "ethylene_dependent": eth_dep})
    return pd.DataFrame(rows).set_index("gene")


def main() -> None:
    p = ROOT / "config/early_ethylene_tables.yaml"
    if not p.exists():
        sys.exit("config/early_ethylene_tables.yaml がありません")
    cfg = load_config("early_ethylene_tables.yaml")
    lfc, p_max, consec = cfg.get("lfc", 1.0), cfg.get("p_max", 0.05), int(cfg.get("consecutive", 1))
    fam = gene_families()
    lab = gene_labels()
    focus = {g: n for g, n in cfg.get("focus", {}).items()}
    per, summ = [], []
    loaded: dict[str, tuple] = {}
    for name, spec in cfg["tables"].items():
        f = ROOT / spec["file"]
        if not f.exists():
            log(f"{name}: {spec['file']} がありません（飛ばします）")
            continue
        loaded[name] = read_table(spec) + (spec["time0_group"],)
    for mg in cfg.get("merge", []):
        a, b = mg["tables"]
        if a in loaded and b in loaded:
            xa, ta, ca, za = loaded[a]
            xb, tb, cb, zb = loaded[b]
            # b の列のうち、a と同じ時刻（処理前・24 時間・対照）のものは同じ試料なので落とす
            dup = {c for c in xb.columns if tb[c] in set(ta.values())}
            keep_b = [c for c in xb.columns if c not in dup]
            genes = xa.index.intersection(xb.index)
            xm = pd.concat([xa.loc[genes], xb.loc[genes, keep_b]], axis=1)
            tm = {**ta, **{c: tb[c] for c in keep_b}}
            loaded[mg["name"]] = (xm, tm, ca, za)
            log(f"{mg['name']}: {a} と {b} の両方にある {len(genes)} 遺伝子を1本の時系列に（時刻 {sorted(set(tm.values()))}）")
    for name, (x, times, ctrl, z0) in loaded.items():
        o = onset(x, times, ctrl, lfc, p_max, z0, consec)
        o.insert(0, "table", name)
        o["label"] = [focus.get(g) or lab.get(g, "") for g in o.index]
        if fam is not None:
            o = o.join(fam[["family", "category"]], how="left")
        else:
            o["family"], o["category"] = np.nan, np.nan
        per.append(o)
        log(f"{name}: {len(o)} 遺伝子、時刻 {sorted(set(times.values()))}、立ち上がりが決まった {o['onset_h'].notna().sum()}")
        up = o[o["direction"] > 0]
        cats = {c: up.loc[up["category"] == c, "onset_h"].dropna() for c in ("糖化", "細胞壁")}
        for c, s in cats.items():
            summ.append({"table": name, "group": c, "n_up": len(s), "median_onset_h": s.median() if len(s) else np.nan})
        a, b = cats["糖化"], cats["細胞壁"]
        if len(a) >= 3 and len(b) >= 3:
            summ.append({"table": name, "group": "糖化 vs 細胞壁（Mann–Whitney）", "n_up": len(a) + len(b),
                         "median_onset_h": np.nan, "pvalue": mannwhitneyu(a, b).pvalue})
    if not per:
        log("使える表がありませんでした")
        return
    out = out_dir("s2")
    allo = pd.concat(per)
    allo.to_csv(out / "early_ethylene_onset.tsv", sep="\t", index_label="gene")
    pd.DataFrame(summ).to_csv(out / "early_ethylene_summary.tsv", sep="\t", index=False)
    lines = ["# エチレン処理直後の立ち上がりの時刻（s2/25）", "",
             "論文の補足の発現表（著者が選んだ遺伝子だけ）から求めた。順番の比較にだけ使う。", "",
             "## 注目遺伝子", "", "| 表 | 遺伝子 | 名前 | 立ち上がり（時間） | 向き | 24 h のエチレン区 対 対照（log2） |", "|---|---|---|---|---|---|"]
    fo = allo[allo.index.isin(list(focus))]
    for g, r in fo.sort_values(["table", "onset_h"]).iterrows():
        lf = r["log2FC_E_vs_CK_at_end"]
        lines.append(f"| {r['table']} | {g} | {r['label']} | {'' if pd.isna(r['onset_h']) else int(r['onset_h'])} | "
                     f"{'上' if r['direction'] > 0 else ('下' if r['direction'] < 0 else '—')} | {'' if pd.isna(lf) else f'{lf:.2f}'} |")
    lines += ["", "## 群ごと（上がる遺伝子の立ち上がりの中央値）", "", md_table(pd.DataFrame(summ)) if summ else "（なし）"]
    (out / "early_ethylene.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    log(f"完了: {out}/early_ethylene_onset.tsv, early_ethylene_summary.tsv, early_ethylene.md")


if __name__ == "__main__":
    main()
