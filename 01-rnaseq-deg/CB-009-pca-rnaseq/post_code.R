# CB-009: 주성분분석(PCA)으로 RNA-seq 샘플 QC하기 — vst·plotPCA·prcomp·배치효과 (R 실전)
# Tutorial: https://yumingming.tistory.com/69
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

library(DESeq2)
library(airway)
library(ggplot2)

data("airway")
airway$dex <- relevel(airway$dex, ref = "untrt")   # 비처리(untrt)를 기준으로

dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) > 1, ]             # 카운트 합이 0 또는 1인 유전자 제거(가벼운 사전 필터)
dds

vsd <- vst(dds, blind = FALSE)   # 분산안정화 변환 (로그 스케일 비슷)
# 샘플이 적거나(n<30) 깊이 편차가 크면 rlog(dds, blind=FALSE)가 더 안전

plotPCA(vsd, intgroup = "dex")               # 처리 여부로 색
# plotPCA(vsd, intgroup = c("dex", "cell"))   # 두 변수 함께
# plotPCA(vsd, intgroup = "dex", pcsToUse = 3:4)  # PC3 vs PC4도 가능

pcaData <- plotPCA(vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))   # 각 축의 설명 분산 %

ggplot(pcaData, aes(PC1, PC2, color = dex, shape = cell)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed() +            # 두 축의 스케일을 같게(거리 왜곡 방지)
  theme_bw()

# plotPCA 내부와 동일하게: 분산 상위 500개 유전자 선택
rv     <- matrixStats::rowVars(assay(vsd))     # base R 함수가 아니므로 패키지 이름을 함께 적는다
select <- order(rv, decreasing = TRUE)[seq_len(min(500, length(rv)))]

pr <- prcomp(t(assay(vsd)[select, ]))   # t()로 샘플을 행에 배치. vst 값에는 scale. 불필요
pv <- pr$sdev^2 / sum(pr$sdev^2)        # 설명 분산 비율

barplot(100 * pv[seq_len(min(8, length(pv)))],
        names.arg = paste0("PC", seq_len(min(8, length(pv)))),
        ylab = "% variance explained", main = "Scree plot (airway)")

# pr$x      : 점수(scores) — 샘플 × PC  → 산점도에 찍는 값
# pr$rotation: 적재(loadings) — 유전자 × PC → 어떤 유전자가 그 축을 만드는가
# pr$sdev    : 각 PC의 표준편차
print(round(100*pv,2))
