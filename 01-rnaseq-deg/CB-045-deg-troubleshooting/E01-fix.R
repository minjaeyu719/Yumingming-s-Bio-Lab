# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

cnt <- assay(airway)[1:2000, ]
set.seed(1)
est <- cnt + runif(length(cnt), 0, 0.99)   # 소수점이 있는 추정 카운트
cd  <- as.data.frame(colData(airway))

# 해결: 정수로 반올림한 뒤 storage.mode 를 integer 로 맞춘다
int <- round(est)
mode(int) <- "integer"

cat("typeof after round:", typeof(int), "\n")
cat("all integers?", all(int == round(int)), "\n")

dds <- DESeqDataSetFromMatrix(countData = int,
                              colData   = cd,
                              design    = ~ dex)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"))

cat("dim(dds):", dim(dds), "\n")
cat("padj < 0.1 :", sum(res$padj < 0.1, na.rm = TRUE), "genes\n")
print(head(res[order(res$padj), c("baseMean", "log2FoldChange", "padj")], 3))
