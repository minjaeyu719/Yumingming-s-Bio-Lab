# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E08-bad.R -- ENSEMBL 버전 접미사와 중복 유전자 심볼
# 상황: GENCODE 기반 정량화(salmon+tximport, featureCounts 등) 결과를 받았다.
# 유전자 ID가 "ENSG00000000003.14" 처럼 버전 접미사를 달고 있다.
suppressPackageStartupMessages({
  library(airway)
  library(SummarizedExperiment)
})

data(airway)

keep <- rowSums(assay(airway)) >= 10
cnt  <- assay(airway)[keep, ]
ann  <- data.frame(
  ensembl = rowData(airway)$gene_id[keep],
  symbol  = rowData(airway)$gene_name[keep],
  stringsAsFactors = FALSE
)

# GENCODE 스타일 버전 접미사를 붙인다 (실제 파일이 이렇게 생겼다)
set.seed(42)
rownames(cnt) <- paste0(rownames(cnt), ".", sample(1:20, nrow(cnt), replace = TRUE))

cat("== 받은 counts의 rownames ==\n")
print(head(rownames(cnt), 4))
cat("\n== 내가 가진 annotation의 키 ==\n")
print(head(ann$ensembl, 4))
cat("\n")

# ---------------------------------------------------------------
# 실패 1: 버전 접미사 때문에 annotation 매칭이 통째로 실패한다
# ---------------------------------------------------------------
idx <- match(rownames(cnt), ann$ensembl)
cat("== 실패 1: match() 결과 ==\n")
cat("매칭된 유전자 수:", sum(!is.na(idx)), "/", nrow(cnt), "\n")
cat("NA 비율:", round(mean(is.na(idx)) * 100, 1), "%\n\n")

sym_bad <- ann$symbol[idx]
cnt_df  <- as.data.frame(cnt)

cat("== 실패 1-2: 전부 NA인 심볼을 rownames로 넣으면 ==\n")
try(rownames(cnt_df) <- sym_bad)
cat("\n")

# ---------------------------------------------------------------
# 실패 2: 버전을 떼도, 중복 심볼 때문에 rownames 지정이 막힌다
# ---------------------------------------------------------------
ens_clean <- sub("\\..*$", "", rownames(cnt))
idx2 <- match(ens_clean, ann$ensembl)
cat("== 버전 제거 후 match() ==\n")
cat("매칭된 유전자 수:", sum(!is.na(idx2)), "/", nrow(cnt), "\n\n")

sym <- ann$symbol[idx2]
cat("== 실패 2: 중복 심볼 현황 ==\n")
cat("중복된 심볼 개수:", sum(duplicated(sym)), "\n")
print(head(sort(table(sym[sym %in% sym[duplicated(sym)]]), decreasing = TRUE), 6))
cat("\n")

cat("== 실패 2-2: 중복 심볼을 rownames로 넣으면 ==\n")
try(rownames(cnt_df) <- sym)
cat("\n")

# ---------------------------------------------------------------
# 실패 3: CSV로 저장했다가 read.csv(row.names=1)로 읽어도 같은 벽
# ---------------------------------------------------------------
tmp <- file.path(tempdir(), "counts_symbol.csv")
write.csv(data.frame(gene = sym, cnt, check.names = FALSE),
          tmp, row.names = FALSE)
cat("== 실패 3: read.csv(row.names = 1) ==\n")
try(x <- read.csv(tmp, row.names = 1))
cat("\n")

# ---------------------------------------------------------------
# 실패 4 (가장 위험): 행렬(matrix)은 중복 rownames를 '조용히' 허용한다
# ---------------------------------------------------------------
mat <- cnt
rownames(mat) <- sym            # 에러 없음!
cat("== 실패 4: matrix에는 에러가 안 난다 ==\n")
cat("에러 없이 대입됨. nrow:", nrow(mat), " unique rownames:", length(unique(rownames(mat))), "\n")
cat("IDS 유전자가 실제로 있는 행 수:", sum(rownames(mat) == "IDS"), "\n")
cat("mat['IDS', ] 로 꺼내면 몇 행이 나오나:",
    ifelse(is.null(dim(mat["IDS", ])), 1, nrow(mat["IDS", ])), "\n")
cat("\n-- 실제 IDS 두 행의 값 --\n")
print(mat[rownames(mat) == "IDS", , drop = FALSE][, 1:4])
cat("\n-- mat['IDS', ] 가 돌려주는 값 (첫 행만 조용히 선택됨) --\n")
print(mat["IDS", ][1:4])
