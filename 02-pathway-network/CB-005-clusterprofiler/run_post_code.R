# CB-005: clusterProfiler로 GO·KEGG·GSEA 농축분석하기 — DEG 목록의 생물학적 의미 해석 (R 실전)
# Tutorial: https://yumingming.tistory.com/37
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# 본문 코드 상자(code1~6.R)를 순서대로 실행한다. 설치 상자(code0.R)는 제외. ggridges 가 없어 ridgeplot 만 오류가 난다
options(width=100)
for (i in 1:6) { cat("\n######## code", i, "\n"); for (x in parse(paste0("code", i, ".R"), encoding="UTF-8")) { pdf(NULL)
  r <- tryCatch(withVisible(eval(x, globalenv())), error=function(e) {cat("에러:", conditionMessage(e), "\n"); NULL}); if (!is.null(r) && r$visible) { if (inherits(r$value,"ggplot")||inherits(r$value,"gglist")||inherits(r$value,"aplot")) {invisible(print(r$value)); cat("그림 ok\n")} else print(r$value) }; dev.off() } }
cat("개수", nrow(sig), length(sig_entrez), length(universe), " GO", nrow(as.data.frame(ego)), " KEGG", nrow(as.data.frame(ekegg)), " gseGO", nrow(as.data.frame(egse)), " H", nrow(as.data.frame(egse_h)), "\n"); print(head(as.data.frame(ego)$Description,10)); print(head(as.data.frame(ekegg)[,c("Description","p.adjust")],5)); e<-as.data.frame(egse); print(table(e$NES>0)); print(as.data.frame(egse_h)[,c("NES","p.adjust")])
png("cp-fig-dotplot.png",7,8,"in",res=300); print(dotplot(ego, showCategory=15)); invisible(dev.off())
png("cp-fig-gseaplot.png",7,6,"in",res=300); print(gseaplot2(egse_h, geneSetID=1, title=egse_h$Description[1])); invisible(dev.off())
g <- gseaplot2(egse_h, geneSetID=1); d <- enrichplot:::gsInfo(egse_h, 1); write.csv(d[,c("x","runningScore","position","geneList")], "es_adipogenesis.csv", row.names=FALSE)
print(sessionInfo()$R.version$version.string); for(p in c("clusterProfiler","enrichplot","msigdbr","org.Hs.eg.db","DESeq2","fgsea")) cat(p, as.character(packageVersion(p)), "\n")
