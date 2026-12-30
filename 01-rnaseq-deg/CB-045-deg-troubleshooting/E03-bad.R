# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E03 재현: design 행렬이 full rank가 아님
# 상황: 처리군(trt)과 대조군(untrt)을 서로 다른 배치에서 시퀀싱했다.
#       batch를 보정하겠다고 design에 함께 넣으면 dex와 완전히 겹친다.
suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)
airway$dex <- relevel(airway$dex, "untrt")

# 배치가 처리와 완전히 겹치도록 메타데이터를 구성(교란, confounding)
airway$batch <- factor(ifelse(airway$dex == "trt", "B1", "B2"))
print(table(airway$dex, airway$batch))

# 시간 단축을 위해 상위 2,000행만 사용(에러 성격은 동일)
keep <- rowSums(assay(airway)) > 0
sub <- airway[which(keep)[1:2000], ]

# batch와 dex를 함께 넣는 순간 모델 행렬의 열이 선형종속이 된다
dds <- DESeqDataSet(sub, design = ~ batch + dex)
dds <- DESeq(dds)
res <- results(dds)
print(head(res))
