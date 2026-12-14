#!/usr/bin/env Rscript
# s0-5：遺伝子ごとの発現量と、研究内の条件比較（DESeq2）。
#
# 使い方: Rscript s0_rnaseq/05_deseq2.R <データ名> [--edger]
#   --edger : 主な比較を edgeR（quasi-likelihood F 検定）でも行い、de_edger_<比較名>.tsv を出す（結論の確認用）
# 入力  : work/quant/<データ名>/*/quant.sf, metadata/<データ名>_samplesheet.tsv, work/tx2gene.tsv
# 出力  : results/rnaseq/<データ名>/
#   gene_counts.tsv, gene_tpm.tsv, gene_vst.tsv   … 遺伝子 × 試料
#   samples_used.tsv                              … 使った試料と条件
#   de_<比較名>.tsv  … log2FoldChange（最尤推定）、lfc_shrunk（apeglm で縮小）、padj
#                      順位づけには lfc_shrunk を使う（低発現遺伝子の大げさな倍率を抑えるため）
#   pca.pdf          … 試料の主成分分析（反復がまとまるかの確認）
suppressPackageStartupMessages({
  library(yaml); library(data.table); library(tximport); library(DESeq2); library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("データ名を指定してください（例: P21）")
name <- args[1]
use_edger <- "--edger" %in% args
setwd(normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))

ds  <- yaml::read_yaml("config/datasets.yaml")$datasets[[name]]
ss  <- fread(sprintf("metadata/%s_samplesheet.tsv", name), colClasses = "character")
ss  <- ss[group != "要確認"]
qf  <- file.path("work/quant", name, ss$sample, "quant.sf")
ok  <- file.exists(qf)
if (!all(ok)) message("定量結果が無い試料を除きます: ", paste(ss$sample[!ok], collapse = ", "))
ss <- ss[ok]; qf <- qf[ok]
names(qf) <- ss$sample
out <- file.path("results/rnaseq", name); dir.create(out, recursive = TRUE, showWarnings = FALSE)

tx2gene <- fread("work/tx2gene.tsv", header = FALSE, col.names = c("tx", "gene"))
txi <- tximport(qf, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = FALSE)
if (mean(rownames(txi$counts) %in% tx2gene$gene) < 0.5) {
  txi <- tximport(qf, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)
}
wr <- function(m, f) fwrite(data.table(gene = rownames(m), m), file.path(out, f), sep = "\t")
wr(round(txi$counts), "gene_counts.tsv")
wr(txi$abundance, "gene_tpm.tsv")

coldata <- as.data.frame(ss)
rownames(coldata) <- ss$sample
for (cc in c("group", "treat")) if (cc %in% names(coldata)) coldata[[cc]] <- factor(coldata[[cc]])
coldata$day_num <- suppressWarnings(as.numeric(coldata$day))
fwrite(coldata, file.path(out, "samples_used.tsv"), sep = "\t")

design_str <- ds$design
has_reps <- max(table(coldata$group)) >= 2
if (is.null(design_str) || design_str == "none" || !has_reps) {
  message(name, ": 反復が無い／設計なし → 発現量の表だけ作ります")
  dds <- DESeqDataSetFromTximport(txi, coldata, ~ 1)
  dds <- dds[rowSums(counts(dds) >= 10) >= 1, ]
  vs <- varianceStabilizingTransformation(dds, blind = TRUE)
  wr(assay(vs), "gene_vst.tsv")
  quit(save = "no")
}

dds <- DESeqDataSetFromTximport(txi, coldata, as.formula(design_str))
keep <- rowSums(counts(dds) >= 10) >= min(table(coldata$group))
dds <- dds[keep, ]
dds <- DESeq(dds, quiet = TRUE)
vs <- vst(dds, blind = FALSE)
wr(assay(vs), "gene_vst.tsv")

pc <- plotPCA(vs, intgroup = "group", returnData = TRUE)
pv <- round(100 * attr(pc, "percentVar"))
p <- ggplot(pc, aes(PC1, PC2, color = group, label = name)) + geom_point(size = 3) +
  geom_text(size = 2.5, vjust = -1, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"), title = ds$title) + theme_bw()
ggsave(file.path(out, "pca.pdf"), p, width = 7, height = 5)

# apeglm は「係数」を縮小するので、対照側を基準水準にして係数を作り直す。
# 作り直しは対照側（基準水準）ごとに1回だけにする（P16 は 35 比較あるが、基準水準は CK_日 と D0 の8通り）
refit_cache <- new.env()
shrunk_lfc <- function(dds, col, num, den) {
  key <- paste(col, den, sep = "|")
  if (is.null(refit_cache[[key]])) {
    d2 <- dds
    d2[[col]] <- relevel(droplevels(d2[[col]]), ref = den)
    refit_cache[[key]] <- nbinomWaldTest(d2, quiet = TRUE)
  }
  d2 <- refit_cache[[key]]
  coef <- resultsNames(d2)[resultsNames(d2) == make.names(paste0(col, "_", num, "_vs_", den))]
  if (length(coef) != 1) return(rep(NA_real_, nrow(dds)))
  s <- lfcShrink(d2, coef = coef, type = "apeglm", quiet = TRUE)
  s$log2FoldChange
}

have_groups <- function(ct) all(c(ct[[2]], ct[[3]]) %in% unique(as.character(coldata[[ct[[1]]]])))
for (ct in ds$contrasts) {
  if (!have_groups(ct)) { message("  ", ct[[4]], ": 群がそろっていないので飛ばします（", ct[[2]], " / ", ct[[3]], "）"); next }
  res <- results(dds, contrast = c(ct[[1]], ct[[2]], ct[[3]]), alpha = 0.05)
  lfs <- tryCatch(shrunk_lfc(dds, ct[[1]], ct[[2]], ct[[3]]), error = function(e) {
    message("  apeglm の縮小に失敗（", ct[[4]], "）: ", conditionMessage(e)); rep(NA_real_, nrow(dds)) })
  dt <- data.table(gene = rownames(res), as.data.frame(res), lfc_shrunk = lfs)
  setorder(dt, padj)
  fwrite(dt, file.path(out, sprintf("de_%s.tsv", ct[[4]])), sep = "\t")
  message(sprintf("%s %s: padj<0.05 & |log2FC|>1 = 上がる %d / 下がる %d", name, ct[[4]],
                  sum(dt$padj < 0.05 & dt$log2FoldChange > 1, na.rm = TRUE),
                  sum(dt$padj < 0.05 & dt$log2FoldChange < -1, na.rm = TRUE)))
}

if (use_edger) {
  suppressPackageStartupMessages(library(edgeR))
  y <- DGEList(counts = round(txi$counts[rownames(dds), colnames(dds)]), group = coldata$group)
  y <- calcNormFactors(y)
  des <- model.matrix(~ 0 + group, data = coldata); colnames(des) <- levels(coldata$group)
  y <- estimateDisp(y, des); fit <- glmQLFit(y, des)
  for (ct in ds$contrasts) {
    if (!have_groups(ct)) next
    con <- rep(0, ncol(des)); names(con) <- colnames(des); con[ct[[2]]] <- 1; con[ct[[3]]] <- -1
    tt <- topTags(glmQLFTest(fit, contrast = con), n = Inf)$table
    fwrite(data.table(gene = rownames(tt), log2FoldChange = tt$logFC, padj = tt$FDR),
           file.path(out, sprintf("de_edger_%s.tsv", ct[[4]])), sep = "\t")
  }
  message(name, ": edgeR でも比較しました（de_edger_*.tsv）")
}
message("完了: ", out)
