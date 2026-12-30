# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

cnt <- assay(airway)[1:2000, ]
cd  <- as.data.frame(colData(airway))

## (A) 샘플 수가 다를 때 — 저품질 샘플 하나를 카운트에서만 빼고 colData 는 그대로 둔 경우
cnt_drop <- cnt[, -1]                     # 8개 -> 7개 열
cat("ncol(countData):", ncol(cnt_drop), " nrow(colData):", nrow(cd), "\n")
try(DESeqDataSetFromMatrix(countData = cnt_drop, colData = cd, design = ~ dex))

## (B) 샘플 수는 같지만 순서가 어긋날 때 — 시료 시트를 알파벳순으로 정렬해 버린 경우
cd_shuf <- cd[c(2, 1, 4, 3, 6, 5, 8, 7), ]
cat("\ncolnames(countData):", colnames(cnt), "\n")
cat("rownames(colData)  :", rownames(cd_shuf), "\n\n")
DESeqDataSetFromMatrix(countData = cnt, colData = cd_shuf, design = ~ dex)
