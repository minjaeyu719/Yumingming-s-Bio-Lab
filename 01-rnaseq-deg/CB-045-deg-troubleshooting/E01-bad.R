# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

# salmon/kallisto 스타일 추정 카운트 흉내: 정수 카운트에 소수부를 붙인다
cnt <- assay(airway)[1:2000, ]
set.seed(1)
est <- cnt + runif(length(cnt), 0, 0.99)   # NumReads 처럼 소수점이 있는 값
cd  <- as.data.frame(colData(airway))

cat("--- class/typeof of estimated counts ---\n")
cat("class:", class(est), " typeof:", typeof(est), "\n")
cat("head:\n"); print(est[1:2, 1:3])

cat("--- DESeqDataSetFromMatrix() ---\n")
dds <- DESeqDataSetFromMatrix(countData = est,
                              colData   = cd,
                              design    = ~ dex)
print(dds)
