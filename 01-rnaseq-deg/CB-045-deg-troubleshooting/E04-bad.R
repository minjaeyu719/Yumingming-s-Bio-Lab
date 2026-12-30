# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E04 재현: 모든 유전자에 0이 하나씩 있어 크기인자(size factor) 계산 실패
# 상황: 얕게 시퀀싱한 저입력 라이브러리를 여러 샘플 모아 분석한다.
#       샘플 수가 늘수록 "모든 샘플에서 0이 아닌" 유전자가 사라진다.
suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)
airway$dex <- relevel(airway$dex, "untrt")

# 발현이 있는 상위 2,000 유전자만 사용(에러 성격은 전체 행렬과 동일)
keep <- rowSums(assay(airway)) > 0
sub <- airway[which(keep)[1:2000], ]
cnt <- assay(sub)

set.seed(42)
# (1) 리드를 0.1%만 남기는 thinning — 얕은 시퀀싱 깊이를 흉내낸다
#     8개 샘플을 각각 3벌씩 만들어 24 샘플 코호트를 구성
thin <- do.call(cbind, lapply(1:3, function(i)
  matrix(rbinom(length(cnt), size = cnt, prob = 1e-3), nrow = nrow(cnt))))
# (2) 저입력 라이브러리의 드롭아웃 — 샘플마다 20% 유전자가 검출되지 않는다
thin <- thin * matrix(rbinom(length(thin), 1, 0.8), nrow = nrow(thin))

rownames(thin) <- rownames(cnt)
colnames(thin) <- paste0(rep(colnames(cnt), 3), "_r", rep(1:3, each = 8))
cd <- data.frame(dex = rep(sub$dex, 3), row.names = colnames(thin))

cat("행렬 크기:", nrow(thin), "x", ncol(thin), "\n")
cat("전체 0 비율:", round(mean(thin == 0), 3), "\n")
cat("모든 샘플에서 0이 아닌 유전자 수:", sum(rowSums(thin == 0) == 0), "\n")
cat("중앙 라이브러리 크기:", median(colSums(thin)), "\n\n")

dds <- DESeqDataSetFromMatrix(countData = thin, colData = cd, design = ~ dex)

# 기본 median-of-ratios는 유전자마다 로그 기하평균을 먼저 구한다
dds <- estimateSizeFactors(dds)
print(sizeFactors(dds))
