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
grp    <- airway$dex
design <- model.matrix(~ grp)

# FIX 1) DGEList를 만들 때 group을 넣는다
y <- DGEList(counts = counts, group = grp)
keep1 <- filterByExpr(y)

# FIX 2) 또는 filterByExpr에 design을 넘긴다 (복잡한 모델이면 이쪽)
y0 <- DGEList(counts = counts)
keep2 <- filterByExpr(y0, design = design)

cat("group 지정 :", sum(keep1), "genes\n")
cat("design 전달:", sum(keep2), "genes\n")
cat("두 결과 동일:", identical(keep1, keep2), "\n\n")

# 잘못 필터링한 경우와 비교: 버려진 유전자 중 진짜 DE가 있는가?
keep_bad <- suppressWarnings(filterByExpr(y0))
lost <- keep1 & !keep_bad
cat("group 없이 필터링해서 잃는 유전자:", sum(lost), "\n\n")

run_de <- function(k) {
  yy <- normLibSizes(y[k, , keep.lib.sizes = FALSE])
  yy <- estimateDisp(yy, design)
  glmQLFTest(glmQLFit(yy, design), coef = 2)
}

q_good <- run_de(keep1)
q_bad  <- run_de(keep_bad)

tt_good <- topTags(q_good, n = Inf)$table
de_good <- rownames(tt_good)[tt_good$FDR < 0.05]
tt_bad  <- topTags(q_bad,  n = Inf)$table
de_bad  <- rownames(tt_bad)[tt_bad$FDR < 0.05]

cat("DE genes (FDR<0.05) | group 지정 :", length(de_good), "\n")
cat("DE genes (FDR<0.05) | group 없음 :", length(de_bad), "\n")

missed <- setdiff(de_good, de_bad)
cat("group 없이 필터링해서 놓친 DE 유전자:", length(missed), "\n")
cat("그 중 애초에 필터에서 잘려나간 것 :", sum(missed %in% rownames(y)[lost]), "\n\n")

cat("놓친 DE 유전자 상위 5개:\n")
print(tt_good[head(missed[order(match(missed, rownames(tt_good)))], 5),
              c("logFC", "logCPM", "PValue", "FDR")])
