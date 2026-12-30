# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E08-fix.R -- 버전 접미사 제거 + 중복 심볼 처리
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
set.seed(42)
rownames(cnt) <- paste0(rownames(cnt), ".", sample(1:20, nrow(cnt), replace = TRUE))

# ---------------------------------------------------------------
# 1) 버전 접미사만 정확히 제거한다 (_PAR_Y 꼬리표는 살린다)
# ---------------------------------------------------------------
strip_version <- function(x) sub("\\.[0-9]+(_PAR_Y)?$", "\\1", x)

ens <- strip_version(rownames(cnt))
cat("== 1) 버전 제거 ==\n")
cat("before:", rownames(cnt)[1], " after:", ens[1], "\n")

# _PAR_Y 안전성 확인 (airway엔 없지만 GENCODE엔 있다)
demo <- c("ENSG00000000003.14", "ENSG00000002586.20_PAR_Y", "ENSG00000002586.20")
cat("\n-- 순진한 sub(\"\\\\..*$\") 는 PAR_Y를 뭉갠다 --\n")
print(setNames(sub("\\..*$", "", demo), demo))
cat("-- strip_version() 은 구분을 유지한다 --\n")
print(setNames(strip_version(demo), demo))

cat("\nENSEMBL ID 고유한가:", !any(duplicated(ens)), "\n")
rownames(cnt) <- ens

idx <- match(rownames(cnt), ann$ensembl)
cat("매칭:", sum(!is.na(idx)), "/", nrow(cnt), "\n\n")
sym <- ann$symbol[idx]

# ---------------------------------------------------------------
# 2) 원칙: rownames는 ENSEMBL로 두고, 심볼은 '컬럼'으로 들고 다닌다
# ---------------------------------------------------------------
cnt_df <- data.frame(cnt, check.names = FALSE)   # rownames = ENSEMBL, 고유함
res_tbl <- data.frame(
  ensembl = rownames(cnt),
  symbol  = sym,
  total   = rowSums(cnt),
  row.names = NULL,
  stringsAsFactors = FALSE
)
cat("== 2) ENSEMBL을 키로 유지 (권장) ==\n")
cat("에러 없이 생성됨. dim:", dim(res_tbl), "\n")
print(head(res_tbl, 3))
cat("\nIDS 두 사본이 모두 살아있다:\n")
print(res_tbl[res_tbl$symbol == "IDS", ])
cat("\n")

# ---------------------------------------------------------------
# 3) 히트맵 등 심볼 라벨이 꼭 필요할 때: 대표 1행만 남긴다
#    (같은 심볼이면 총 발현이 가장 큰 행을 대표로)
# ---------------------------------------------------------------
ord  <- order(rowSums(cnt), decreasing = TRUE)
pick <- ord[!duplicated(sym[ord])]
mat_sym <- cnt[pick, ]
rownames(mat_sym) <- sym[pick]

cat("== 3) 심볼당 대표 1행 (총 발현 최대) ==\n")
cat("행 수:", nrow(cnt), "->", nrow(mat_sym), "\n")
cat("rownames 고유한가:", !any(duplicated(rownames(mat_sym))), "\n")
cat("남은 IDS 행의 값:\n")
print(mat_sym["IDS", , drop = FALSE][, 1:4])
cat("\n")

# ---------------------------------------------------------------
# 4) 급할 때: make.unique() 로 이름만 구분 (데이터는 안 합침)
# ---------------------------------------------------------------
df_uni <- as.data.frame(cnt)
rownames(df_uni) <- make.unique(sym)
cat("== 4) make.unique() ==\n")
cat("에러 없이 대입됨. 행 수:", nrow(df_uni), "\n")
print(grep("^IDS", rownames(df_uni), value = TRUE))
cat("\n")

# ---------------------------------------------------------------
# 5) CSV 왕복도 정상 동작
# ---------------------------------------------------------------
tmp <- file.path(tempdir(), "counts_fixed.csv")
write.csv(data.frame(gene = rownames(cnt), cnt, check.names = FALSE),
          tmp, row.names = FALSE)
x <- read.csv(tmp, row.names = 1, check.names = FALSE)
cat("== 5) read.csv(row.names = 1) ==\n")
cat("정상 로드. dim:", dim(x), "\n")
cat("rownames 고유한가:", !any(duplicated(rownames(x))), "\n")
