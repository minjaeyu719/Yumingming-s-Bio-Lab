# CB-037: bedtools 설치(conda)와 사용법, intersect·merge·coverage·closest 예제와 BED 포맷
# Tutorial: https://yumingming.tistory.com/183
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# 본문 예제의 출력을 GenomicRanges로 다시 계산한다. BED(0부터, 끝 제외) → GRanges(1부터, 끝 포함)는 시작에 1을 더한다.
suppressPackageStartupMessages(library(GenomicRanges))
gr <- function(s, e, n = NULL) GRanges("chr1", IRanges(s + 1, e), name = n)
bed <- function(g) data.frame(chr = "chr1", start = start(g) - 1, end = end(g), mcols(g))
A <- gr(c(100, 400, 700), c(200, 500, 900), paste0("peak", 1:3)); B <- gr(c(150, 800), c(350, 1000), c("geneA", "geneB"))
h <- findOverlaps(A, B)
cat("intersect\n"); print(bed(pintersect(A[queryHits(h)], B[subjectHits(h)], ignore.strand = TRUE)))
cat("-wa -wb\n"); print(cbind(bed(A[queryHits(h)]), bed(B[subjectHits(h)])))
cat("-v\n"); print(bed(A[!A %over% B])); cat("-c\n"); print(countOverlaps(A, B)); cat("-u\n"); print(bed(A[A %over% B]))
R <- gr(c(100, 180, 400, 480, 900), c(200, 300, 500, 600, 1000)); m <- reduce(R, with.revmap = TRUE)
cat("merge\n"); print(data.frame(start(m) - 1, end(m), n = lengths(m$revmap)))
cat("merge -d 350 (gap 100, 300)\n"); print(reduce(R, min.gapwidth = 351))
cat("merge -d 300\n"); print(reduce(R, min.gapwidth = 301))
cat("subtract\n"); print(setdiff(A, B)); d <- distanceToNearest(A, B); cat("closest (bedtools = GRanges 거리 + 1, 겹침은 0)\n"); print(d); print(countOverlaps(A,B))
cat("slop 50\n"); print(data.frame(start(B) - 1 - 50, end(B) + 50))
cat("getfasta 길이", width(gr(0, 100)), width(gr(4, 5)), start(gr(4,5)), "\n")
cat("closest tie peak2: geneA 끝 350, geneB 시작 800 → 빈 염기", 400 - 350, 800 - 500, "\n")
