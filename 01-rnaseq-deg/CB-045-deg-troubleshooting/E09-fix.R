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

# FIX: glmQLFit / glmFit 앞에 estimateDisp(y, design)를 반드시 넣는다
y <- estimateDisp(y, design)
cat("common.dispersion =", round(y$common.dispersion, 5), "\n")
cat("BCV =", round(sqrt(y$common.dispersion), 4), "\n")
cat("trended.dispersion set:", !is.null(y$trended.dispersion), "\n\n")

# QL 파이프라인 (권장)
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = 2)
cat("[QL] df.prior =", round(fit$df.prior[1], 3), "\n")
cat("[QL] DE genes (FDR<0.05) =", sum(decideTests(qlf) != 0), "\n")
print(topTags(qlf, n = 3))

# classic LRT 경로도 이제 통과한다
lrt <- glmLRT(glmFit(y, design), coef = 2)
cat("\n[LRT] DE genes (FDR<0.05) =", sum(decideTests(lrt) != 0), "\n")
