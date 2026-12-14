"""s3-31：Red5 の全遺伝子から転写因子を拾う（解析3、RQ3 の準備）。

PlantTFDB などの転写因子の一覧（Red5 の ID のもの）があれば、それを優先して使う：
  python s3_regulators/31_tf_annotation.py --list 一覧.tsv   （1列目が遺伝子ID、2列目がファミリー）
無ければ、config/tf_families.tsv の DNA 結合ドメイン（Pfam）を hmmsearch で探す。
1つの遺伝子が複数のファミリーに当たったら、表の上にあるものを採る。

使い方: python s3_regulators/31_tf_annotation.py [スレッド数=8] [--list 一覧.tsv]
入力  : work/s0_names/red5_longest.faa（s0_names/02 の出力）
出力  : results/s3/tf_list.tsv（gene, tf_family）
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.rnaseq import ROOT, log, out_dir, strip_ver  # noqa: E402
from common.util import path  # noqa: E402


def main() -> None:
    args = sys.argv[1:]
    out = out_dir("s3")
    if "--list" in args:
        f = Path(args[args.index("--list") + 1])
        d = pd.read_csv(f, sep="\t", header=None, comment="#", dtype=str).iloc[:, :2]
        d.columns = ["gene", "tf_family"]
        d["gene"] = strip_ver(d["gene"])
        d.drop_duplicates("gene").to_csv(out / "tf_list.tsv", sep="\t", index=False)
        log(f"{f} から {d['gene'].nunique()} 遺伝子 → {out/'tf_list.tsv'}")
        return
    threads = next((a for a in args if a.isdigit()), "8")
    prot = ROOT / "work/s0_names/red5_longest.faa"
    if not prot.exists():
        sys.exit("work/s0_names/red5_longest.faa がありません（s0_names/01・02 を先に）")
    spec = importlib.util.spec_from_file_location("gf", ROOT / "s0_names/06_gene_families.py")
    gf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gf)
    fams = pd.read_csv(ROOT / "config/tf_families.tsv", sep="\t")
    best: dict[str, str] = {}
    for _, f in fams.iterrows():
        hmm = gf.get_hmm(f["pfam"])
        tbl = path("work", "s3", f"tf_{f['pfam']}.domtbl")
        subprocess.run(["hmmsearch", "--cpu", threads, "--domtblout", str(tbl), "-E", "1e-3", str(hmm), str(prot)],
                       check=True, stdout=subprocess.DEVNULL)
        hits = gf.parse_domtbl(tbl, evalue=1e-5, min_cov=0.5)
        n_new = 0
        for g in hits:
            if g not in best:
                best[g] = f["tf_family"]
                n_new += 1
        log(f"{f['tf_family']}（{f['pfam']}）: {len(hits)} 遺伝子（新しく {n_new}）")
    pd.DataFrame(sorted(best.items()), columns=["gene", "tf_family"]).to_csv(out / "tf_list.tsv", sep="\t", index=False)
    log(f"転写因子 {len(best)} 遺伝子 → {out/'tf_list.tsv'}")


if __name__ == "__main__":
    main()
