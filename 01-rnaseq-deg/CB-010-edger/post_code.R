# CB-010: edgeR로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2와 무엇이 다른가 (R 실전)
# Tutorial: https://yumingming.tistory.com/77
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# 본문 코드 상자를 순서대로 옮긴 것(설치 명령 제외). R 4.5.2 · edgeR 4.8.2
suppressPackageStartupMessages({library(edgeR); library(pasilla); library(ggplot2)})
fn  <- system.file("extdata", "pasilla_gene_counts.tsv", package = "pasilla", mustWork = TRUE)
cts <- as.matrix(read.csv(fn, sep = "\t", row.names = "gene_id"))
group <- factor(ifelse(grepl("^treated", colnames(cts)), "treated", "untreated"),
                levels = c("untreated", "treated"))
print(group)
y <- DGEList(counts = cts, group = group)
print(dim(y)); print(y$samples)
keep <- filterByExpr(y, group = group)
y0 <- y
y <- y[keep, , keep.lib.sizes = FALSE]
print(table(keep))
y <- calcNormFactors(y)
print(y$samples)
design <- model.matrix(~ group)
print(colnames(design))
y <- estimateDisp(y, design)
print(sqrt(y$common.dispersion))
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)
print(topTags(qlf, n = 5))
print(summary(decideTests(qlf)))
res <- topTags(qlf, n = Inf)$table
res$gene <- rownames(res)
print(sum(res$FDR < 0.05))
print(sum(res$FDR < 0.05 & abs(res$logFC) > 1))
