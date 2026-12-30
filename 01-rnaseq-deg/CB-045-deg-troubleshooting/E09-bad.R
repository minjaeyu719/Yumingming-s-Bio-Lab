# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressPackageStartupMessages({
  library(edgeR)
  library(airway)
  library(SummarizedExperiment)
})

data(airway)
airway$dex <- relevel(airway$dex, ref = "untrt")

y <- DGEList(counts = assay(airway, "counts"), group = airway$dex)
keep <- filterByExpr(y)
y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
design <- model.matrix(~ y$samples$group)

cat("common.dispersion =", ifelse(is.null(y$common.dispersion), "NULL", "set"), "\n\n")

# (1) edgeR 4.x 기본 경로: estimateDisp 없이도 그냥 통과한다 (에러 없음)
fit <- glmQLFit(y, design)
cat("[1] glmQLFit(legacy=FALSE) : 에러 없이 통과, dispersion =", fit$dispersion[1], "\n")

# (2) 예전 튜토리얼대로 classic LRT 경로를 타면 여기서 죽는다
cat("[2] glmFit() ->\n")
glmFit(y, design)
