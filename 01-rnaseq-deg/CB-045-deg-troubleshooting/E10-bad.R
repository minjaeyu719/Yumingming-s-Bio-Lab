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
counts <- assay(airway, "counts")

# BAD: DGEList에 group을 안 넣고, filterByExpr에도 design을 안 준다
y <- DGEList(counts = counts)
cat("y$samples$group =", as.character(y$samples$group), "\n")
cat("nlevels(group)  =", nlevels(y$samples$group), "\n\n")

cat("--- filterByExpr(y) : group/design 둘 다 없음 ---\n")
keep_bad <- filterByExpr(y)
cat("kept =", sum(keep_bad), "genes\n\n")

# 비교: group을 제대로 넣은 경우
y2 <- DGEList(counts = counts, group = airway$dex)
cat("--- filterByExpr(y2) : group 지정 ---\n")
keep_good <- filterByExpr(y2)
cat("kept =", sum(keep_good), "genes\n\n")

cat("차이:", sum(keep_good) - sum(keep_bad), "genes\n")
cat("group에서만 살아남은 유전자:", sum(keep_good & !keep_bad), "\n")
cat("no-group에서만 살아남은 유전자:", sum(keep_bad & !keep_good), "\n")
