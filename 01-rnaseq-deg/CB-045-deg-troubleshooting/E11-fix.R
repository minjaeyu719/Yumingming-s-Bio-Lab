# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

## E11 (fix) — voom()에는 원시 카운트를 넣는다.
## 이미 로그·정규화된 행렬밖에 없다면 voom 대신 limma-trend 를 쓴다.

suppressPackageStartupMessages({
  library(airway)
  library(edgeR)
  library(limma)
})

data(airway)
counts <- assay(airway)
group  <- colData(airway)$dex          # levels: trt, untrt
design <- model.matrix(~ group)

dge  <- DGEList(counts = counts, group = group)
keep <- filterByExpr(dge, design)
dge  <- dge[keep, , keep.lib.sizes = FALSE]
dge  <- calcNormFactors(dge)            # 정규화는 "인자(factor)"로만 들고 간다
cat("filtered dim (genes x samples):", dim(dge), "\n\n")

trend_report <- function(v, label) {
  L <- v$voom.line
  slope <- (L$y[length(L$y)] - L$y[1]) / (L$x[length(L$x)] - L$x[1])
  cat(sprintf("[%s] trend y at min x = %.4f | y at max x = %.4f | y drop = %.4f | slope = %+.5f\n",
              label, L$y[1], L$y[length(L$y)], L$y[1] - L$y[length(L$y)], slope))
  invisible(slope)
}

## ---------------------------------------------------------------
## 해법 1 (권장): 카운트를 그대로 voom 에 넘긴다
##   DGEList 를 넘기면 calcNormFactors 로 구한 norm.factors 까지 voom 이 알아서 쓴다
## ---------------------------------------------------------------
v <- voom(dge, design, plot = FALSE, save.plot = TRUE)
trend_report(v, "voom(counts)")
cat("weights range:", paste(round(range(v$weights), 3), collapse = " .. "), "\n")
cat("v$E range    :", paste(round(range(v$E), 3), collapse = " .. "), "\n")

fit <- eBayes(lmFit(v, design))
tt  <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
cat("DE genes (adj.P.Val < 0.05):", sum(tt$adj.P.Val < 0.05, na.rm = TRUE), "\n")
cat("top 3 genes:", paste(rownames(tt)[1:3], collapse = ", "), "\n\n")

## ---------------------------------------------------------------
## 해법 2: logCPM 행렬밖에 없을 때 — voom 이 아니라 limma-trend
##   eBayes(trend = TRUE) 가 평균-분산 관계를 사전분포 쪽에서 흡수한다
## ---------------------------------------------------------------
logCPM <- cpm(dge, log = TRUE, prior.count = 3)
fit2   <- eBayes(lmFit(logCPM, design), trend = TRUE, robust = TRUE)
tt2    <- topTable(fit2, coef = 2, number = Inf, sort.by = "P")
cat("limma-trend DE genes (adj.P.Val < 0.05):",
    sum(tt2$adj.P.Val < 0.05, na.rm = TRUE), "\n")
cat("top 3 genes:", paste(rownames(tt2)[1:3], collapse = ", "), "\n")
cat("overlap with voom top 500:",
    length(intersect(rownames(tt)[1:500], rownames(tt2)[1:500])), "/ 500\n")
