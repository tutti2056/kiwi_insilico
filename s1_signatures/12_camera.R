#!/usr/bin/env Rscript
# s1-12：シグネチャーの再現を CAMERA（limma）で検定する（反復のある研究だけ）。
#
# CAMERA は遺伝子集合の検定で、集合内の遺伝子どうしの相関による偽陽性を補正する。
# 使い方: Rscript s1_signatures/12_camera.R
# 入力  : results/s1/signatures.tsv、results/rnaseq/<データ名>/gene_vst.tsv・samples_used.tsv、
#         config/analysis.yaml（validation）、config/datasets.yaml（比較の中身）
# 出力  : results/s1/camera.tsv（dataset, contrast, axis, signature, n_genes, direction, p, padj_BH）
suppressPackageStartupMessages({ library(limma); library(data.table); library(yaml) })
setwd(normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
cfg <- read_yaml("config/analysis.yaml"); dsc <- read_yaml("config/datasets.yaml")$datasets
sig <- fread("results/s1/signatures.tsv")
sets <- split(sig$gene, sig$signature)
strip <- function(x) ifelse(startsWith(x, "Acc"), sub("\\..*$", "", x), x)
rows <- list()
for (v in cfg$validation) {
  d <- v$dataset; ct <- v$contrast
  ct_def <- Filter(function(x) x[[4]] == ct, dsc[[d]]$contrasts)
  vf <- file.path("results/rnaseq", d, "gene_vst.tsv"); sf <- file.path("results/rnaseq", d, "samples_used.tsv")
  if (length(ct_def) == 0 || !file.exists(vf) || !file.exists(sf)) next
  ct_def <- ct_def[[1]]
  x <- fread(vf); g <- strip(x$gene); m <- as.matrix(x[, -1]); rownames(m) <- g
  m <- m[!duplicated(g), , drop = FALSE]
  s <- fread(sf, colClasses = "character"); s <- s[sample %in% colnames(m)]
  keep <- s[[ct_def[[1]]]] %in% c(ct_def[[2]], ct_def[[3]]); s <- s[keep]
  if (min(table(s[[ct_def[[1]]]])) < 2) next
  y <- m[, s$sample, drop = FALSE]
  grp <- factor(s[[ct_def[[1]]]], levels = c(ct_def[[3]], ct_def[[2]]))
  des <- model.matrix(~ grp)
  idx <- ids2indices(sets, rownames(y))
  r <- camera(y, idx, design = des, contrast = 2, inter.gene.cor = NA)
  rows[[length(rows) + 1]] <- data.table(dataset = d, contrast = ct, axis = v$axis, signature = rownames(r),
                                         n_genes = r$NGenes, direction = r$Direction, p = r$PValue)
}
if (length(rows) == 0) { message("CAMERA を行える比較がありません"); quit(save = "no") }
res <- rbindlist(rows)
res[, padj_BH := p.adjust(p, "BH")]
fwrite(res, "results/s1/camera.tsv", sep = "\t")
print(res)
message("完了: results/s1/camera.tsv")
