# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

## E12 (bad) — 저발현 유전자를 걸러내지 않고 63,677개를 통째로 검정
## 에러는 나지 않는다. 조용히 결과 품질만 깎인다.

suppressPackageStartupMessages({
  library(airway)
  library(edgeR)
  library(limma)
  library(DESeq2)
})

data(airway)
counts <- assay(airway)
group  <- relevel(colData(airway)$dex, ref = "untrt")   # untrt 기준, trt 효과
design <- model.matrix(~ group)

cat("=== 입력 행렬 ===\n")
cat("genes x samples      :", dim(counts), "\n")
cat("all-zero genes       :", sum(rowSums(counts) == 0), "\n")
cat("rowSum < 10 genes    :", sum(rowSums(counts) < 10), "\n")
cat("filterByExpr 가 남길 유전자:",
    sum(filterByExpr(DGEList(counts, group = group), design)), "\n\n")

watch <- c("ENSG00000152583", "ENSG00000134686", "ENSG00000179094")

report <- function(padj, lfc, tool) {
  cat(sprintf("--- %s (필터링 없음) ---\n", tool))
  cat("tested genes        :", sum(!is.na(padj)), "\n")
  cat("DE at FDR < 0.05    :", sum(padj < 0.05, na.rm = TRUE), "\n")
  cat("DE at FDR < 0.01    :", sum(padj < 0.01, na.rm = TRUE), "\n")
  cat("min padj            :", format(min(padj, na.rm = TRUE), digits = 4), "\n")
  q <- quantile(padj, c(0, .25, .5, .75, 1), na.rm = TRUE)
  cat("padj quantiles      :", paste(sprintf("%.4f", q), collapse = " | "), "\n")
  cat("watch-gene padj     :",
      paste(sprintf("%s=%.3e", watch, padj[watch]), collapse = "  "), "\n\n")
}

## --- edgeR quasi-likelihood ---
dge <- DGEList(counts = counts, group = group)
dge <- calcNormFactors(dge)
dge <- estimateDisp(dge, design)
qlfit <- glmQLFit(dge, design)
cat("edgeR common dispersion (unfiltered):", round(dge$common.dispersion, 5), "\n")
## df.prior = 경험적 베이즈가 유전자별 QL 분산을 추세로 얼마나 끌어당길지 정하는 값.
## 저발현 유전자가 QL 분산을 인위적으로 균일해 보이게 만들면 이 값이 부풀고,
## 상위 유전자의 F 가 과하게 커져 p 값이 실제보다 작게 나온다.
cat("edgeR QL df.prior (unfiltered):", round(qlfit$df.prior, 4), "\n")
qlf <- glmQLFTest(qlfit, coef = 2)
tt_e <- topTags(qlf, n = Inf, sort.by = "none")$table
cat("edgeR top gene raw PValue:", format(min(tt_e$PValue), digits = 4),
    "| F =", round(max(tt_e$F), 2), "\n")
report(setNames(tt_e$FDR, rownames(tt_e)), tt_e$logFC, "edgeR QLF")

## --- limma-voom ---
v <- voom(dge, design, plot = FALSE, save.plot = TRUE)
L <- v$voom.line
cat("voom trend: y at min x =", round(L$y[1], 4),
    "| y at max x =", round(L$y[length(L$y)], 4),
    "| y drop =", round(L$y[1] - L$y[length(L$y)], 4), "\n")
cat("voom weights range:", paste(round(range(v$weights), 4), collapse = " .. "), "\n")
tt_v <- topTable(eBayes(lmFit(v, design)), coef = 2, number = Inf, sort.by = "none")
## 전부 0인 유전자들이 하나의 p 값으로 뭉치면, BH 가 큰 p 부터 누적 최솟값을
## 취하는 탓에 그 덩어리의 padj 하나가 위쪽 수만 개에 그대로 복사된다.
cat("voom unique raw p-values:", length(unique(signif(tt_v$P.Value, 12))),
    "of", nrow(tt_v), "\n")
plateau <- names(sort(table(round(tt_v$adj.P.Val, 4)), decreasing = TRUE))[1]
cat("voom most common padj value:", plateau, "shared by",
    sum(round(tt_v$adj.P.Val, 4) == as.numeric(plateau)), "genes\n")
report(setNames(tt_v$adj.P.Val, rownames(tt_v)), tt_v$logFC, "limma-voom")

## --- DESeq2 ---
dds <- DESeqDataSetFromMatrix(counts, colData(airway), ~ dex)
dds$dex <- relevel(dds$dex, ref = "untrt")
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, alpha = 0.05)
cat("DESeq2 independent filtering threshold:",
    round(metadata(res)$filterThreshold, 4), "\n")
cat("DESeq2 padj = NA genes:", sum(is.na(res$padj)), "\n")
report(setNames(res$padj, rownames(res)), res$log2FoldChange, "DESeq2")
