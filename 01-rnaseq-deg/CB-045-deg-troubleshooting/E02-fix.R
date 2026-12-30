# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

cnt     <- assay(airway)[1:2000, ]
cd      <- as.data.frame(colData(airway))
cd_shuf <- cd[c(2, 1, 4, 3, 6, 5, 8, 7), ]   # 순서가 어긋난 시료 시트

# 1) 두 객체에 공통으로 있는 샘플만 남긴다 (샘플 수 불일치까지 같이 해결)
keep <- intersect(colnames(cnt), rownames(cd_shuf))
cnt2 <- cnt[, keep, drop = FALSE]

# 2) colData 를 countData 의 열 순서에 맞춰 다시 정렬한다 (이름 기준, 위치 기준 금지)
cd2  <- cd_shuf[keep, , drop = FALSE]

# 3) 넘기기 전에 계약을 검증한다 — 여기서 멈추는 편이 조용히 틀리는 것보다 낫다
stopifnot(ncol(cnt2) == nrow(cd2),
          identical(colnames(cnt2), rownames(cd2)))

cat("aligned:", identical(colnames(cnt2), rownames(cd2)), "\n")
cat("n samples:", ncol(cnt2), "\n")

dds <- DESeqDataSetFromMatrix(countData = cnt2, colData = cd2, design = ~ dex)
print(as.data.frame(colData(dds))[, c("dex", "cell")])

dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"))
cat("padj < 0.1 :", sum(res$padj < 0.1, na.rm = TRUE), "genes\n")
