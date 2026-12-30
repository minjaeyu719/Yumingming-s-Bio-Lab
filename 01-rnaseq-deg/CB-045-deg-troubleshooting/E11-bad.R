# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

## E11 (bad) — 이미 로그·정규화된 값을 voom()에 투입
## voom()은 "원시 카운트(raw counts)"를 전제한다. 내부에서
##   lib.size <- colSums(counts)  →  log2( (count + 0.5) / (lib.size + 1) * 1e6 )
## 를 다시 계산하므로, 정규화·로그가 끝난 행렬을 넣으면 변환이 두 번 걸린다.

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
dge  <- calcNormFactors(dge)
cat("filtered dim (genes x samples):", dim(dge), "\n\n")

## voom 트렌드가 살아 있는지 재는 보조 함수:
## voom 은 x = 평균 log2-count, y = sqrt(residual sd) 의 lowess 추세를 그린다.
## 건강한 카운트 데이터에서는 x 가 커질수록 y 가 내려간다(음의 기울기).
trend_report <- function(v, label) {
  L <- v$voom.line
  slope <- (L$y[length(L$y)] - L$y[1]) / (L$x[length(L$x)] - L$x[1])
  cat(sprintf("[%s] trend y at min x = %.4f | y at max x = %.4f | y drop = %.4f | slope = %+.5f\n",
              label, L$y[1], L$y[length(L$y)], L$y[1] - L$y[length(L$y)], slope))
  invisible(slope)
}

## ---------------------------------------------------------------
## (A) 조용히 잘못되는 경우: 로그를 안 취한 정규화 CPM (전부 양수라 에러가 안 난다)
## ---------------------------------------------------------------
cpm_mat <- cpm(dge, log = FALSE)        # 이미 라이브러리 크기로 정규화된 값
cat("CPM range:", paste(round(range(cpm_mat), 3), collapse = " .. "), "\n")

v_cpm <- voom(cpm_mat, design, plot = FALSE, save.plot = TRUE)
trend_report(v_cpm, "voom(CPM)   ")
## 정상값(E11-fix.R, 카운트 입력): y drop = 0.3208, slope = -0.01980, weights 1.789 .. 39.9
cat("weights range:", paste(round(range(v_cpm$weights), 3), collapse = " .. "), "\n")
cat("  -> 최소 가중치가 바닥에서 들려 있으면 저발현 유전자가 down-weight 되지 않았다는 뜻\n")
fit_cpm <- eBayes(lmFit(v_cpm, design))
tt_cpm  <- topTable(fit_cpm, coef = 2, number = Inf, sort.by = "P")
cat("DE genes (adj.P.Val < 0.05) from CPM input:",
    sum(tt_cpm$adj.P.Val < 0.05, na.rm = TRUE), "\n\n")

## ---------------------------------------------------------------
## (B) 대놓고 터지는 경우: logCPM (음수가 섞여 있다)
## ---------------------------------------------------------------
logCPM <- cpm(dge, log = TRUE, prior.count = 2)
cat("logCPM range:", paste(round(range(logCPM), 3), collapse = " .. "), "\n")
cat("negative values in logCPM:", sum(logCPM < 0), "\n\n")

v_bad <- voom(logCPM, design, plot = FALSE)   # <- 여기서 멈춘다
cat("이 줄은 출력되지 않는다\n")
