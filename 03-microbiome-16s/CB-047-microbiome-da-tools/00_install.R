# CB-047: ANCOM-BC2·MaAsLin 3·ALDEx2·DESeq2 비교, 같은 16S에서 유의 OTU 0~49개
# Tutorial: https://yumingming.tistory.com/234
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

options(repos = BiocManager::repositories(), Ncpus = 4)
need <- c("ANCOMBC", "ALDEx2", "microbiome", "MicrobiomeBenchmarkData", "mia", "MicrobiomeStat")
miss <- need[!need %in% rownames(installed.packages())]
cat("installing:", miss, "\n")
if (length(miss)) BiocManager::install(miss, ask = FALSE, update = FALSE, type = "binary")
ip <- installed.packages()
for (p in c(need, "maaslin3", "DESeq2", "phyloseq", "TreeSummarizedExperiment")) cat(sprintf("%-26s %s\n", p, if (p %in% rownames(ip)) ip[p, "Version"] else "MISSING"))
