# CB-004: DESeq2로 RNA-seq 차등발현(DEG) 분석하기 — 카운트부터 볼케이노까지 (R 실전)
# Tutorial: https://yumingming.tistory.com/32
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressPackageStartupMessages({library(DESeq2);library(airway);library(org.Hs.eg.db);library(AnnotationDbi)})
options(width=100)
data("airway"); se<-airway; se$dex<-relevel(se$dex,ref="untrt")
cat("## colData\n"); print(colData(se)[,c("cell","dex")])
dds<-DESeqDataSet(se,design=~cell+dex); cat("## dds\n"); print(dds)
cat("nrow all",nrow(dds),"\n")
k1<-rowSums(counts(dds))>=10; k2<-rowSums(counts(dds)>=10)>=4
cat("keep sum>=10",sum(k1)," keep >=10 in >=4",sum(k2),"\n")
run<-function(keep,alpha){d<-dds[keep,];d<-suppressMessages(DESeq(d));r<-results(d,contrast=c("dex","trt","untrt"),alpha=alpha);list(d=d,r=r)}
A<-run(k1,0.1);cat("## old filter alpha .1\n");summary(A$r);cat("padj<.05:",sum(A$r$padj<.05,na.rm=TRUE)," &|lfc|>1:",sum(A$r$padj<.05&abs(A$r$log2FoldChange)>1,na.rm=TRUE),"\n")
r05<-results(A$d,contrast=c("dex","trt","untrt"),alpha=.05);cat("## old filter alpha .05\n");summary(r05);cat("padj<.05:",sum(r05$padj<.05,na.rm=TRUE)," &|lfc|>1:",sum(r05$padj<.05&abs(r05$log2FoldChange)>1,na.rm=TRUE),"\n")
B<-run(k2,0.05);cat("## new filter alpha .05\n");summary(B$r);cat("padj<.05:",sum(B$r$padj<.05,na.rm=TRUE)," &|lfc|>1:",sum(B$r$padj<.05&abs(B$r$log2FoldChange)>1,na.rm=TRUE),"\n")
b1<-results(B$d,contrast=c("dex","trt","untrt"));cat("new filter alpha .1 -> padj<.05:",sum(b1$padj<.05,na.rm=TRUE),"\n")
res<-B$r[order(B$r$padj),];cat("## head\n");print(head(res));print(resultsNames(B$d));cat("size factors\n");print(round(sizeFactors(B$d),3))
# CSV round trip
cts<-assay(se);cd<-as.data.frame(colData(se)[,c("cell","dex")])
write.csv(cts,"counts.csv");write.csv(cd,"coldata.csv")
c2<-as.matrix(read.csv("counts.csv",row.names=1,check.names=FALSE));m2<-read.csv("coldata.csv",row.names=1)
cat("## csv\n");print(head(c2[,1:4],3));print(m2)
cat("order ok:",all(rownames(m2)==colnames(c2)),"\n")
set.seed(1);m3<-m2[sample(nrow(m2)),];cat("shuffled ok:",all(rownames(m3)==colnames(c2)),"\n");c3<-c2[,rownames(m3)];cat("after reorder:",all(rownames(m3)==colnames(c3)),"\n")
e<-try(DESeqDataSetFromMatrix(countData=c2,colData=m3,design=~cell+dex),silent=TRUE);cat("shuffled object class:",class(e)[1],"\n");if(inherits(e,"try-error"))cat(e)
m2$cell<-factor(m2$cell);m2$dex<-factor(m2$dex,levels=c("untrt","trt"))
d2<-DESeqDataSetFromMatrix(countData=c2,colData=m2,design=~cell+dex);d2<-d2[rowSums(counts(d2)>=10)>=4,];d2<-suppressMessages(DESeq(d2));r2<-results(d2,alpha=.05)
cat("csv route identical padj:",isTRUE(all.equal(r2$padj,B$r$padj))," lfc:",isTRUE(all.equal(r2$log2FoldChange,B$r$log2FoldChange)),"\n");print(resultsNames(d2))
# default level when factor not set
m4<-read.csv("coldata.csv",row.names=1);d4<-suppressWarnings(DESeqDataSetFromMatrix(c2,m4,~cell+dex));cat("levels without setting:",levels(d4$dex),"\n")
# symbols
res$symbol<-suppressMessages(mapIds(org.Hs.eg.db,keys=rownames(res),column="SYMBOL",keytype="ENSEMBL",multiVals="first"))
cat("## symbols\n");print(head(as.data.frame(res),6));cat("no symbol:",sum(is.na(res$symbol)),"of",nrow(res),"\n")
write.csv(as.data.frame(res),"DESeq2_dex_trt_vs_untrt.csv");sig<-subset(res,padj<.05&abs(log2FoldChange)>1);write.csv(as.data.frame(sig),"DESeq2_sig.csv");cat("sig rows",nrow(sig)," up",sum(sig$log2FoldChange>0)," down",sum(sig$log2FoldChange<0),"\n")
cat("NA padj:",sum(is.na(res$padj))," NA pvalue:",sum(is.na(res$pvalue)),"\n")
# shrink
s<-suppressMessages(lfcShrink(B$d,coef="dex_trt_vs_untrt",type="apeglm"));cat("shrink: |lfc|>1 & padj<.05",sum(s$padj<.05&abs(s$log2FoldChange)>1,na.rm=TRUE),"\n")
o<-order(-abs(B$r$log2FoldChange-s$log2FoldChange))[1:3];print(cbind(as.data.frame(B$r)[o,c("baseMean","log2FoldChange","padj")],shrunk=s$log2FoldChange[o]))
v<-vst(B$d,blind=FALSE);p<-plotPCA(v,intgroup="dex",returnData=TRUE);cat("PCA var:",round(100*attr(p,"percentVar")),"\n")
# forget cell
d5<-dds[k2,];design(d5)<-~dex;d5<-suppressMessages(DESeq(d5));r5<-results(d5,alpha=.05);cat("design ~dex only padj<.05:",sum(r5$padj<.05,na.rm=TRUE),"\n")
# replicates: 2 vs 2, 3 vs 3
for(n in 2:3){cl<-levels(factor(se$cell))[1:n];i<-se$cell%in%cl;d6<-dds[,i];d6$cell<-droplevels(d6$cell);d6<-d6[rowSums(counts(d6)>=10)>=n,];d6<-suppressMessages(DESeq(d6));r6<-results(d6,alpha=.05);full<-rownames(B$r)[which(B$r$padj<.05)];s6<-rownames(r6)[which(r6$padj<.05)];cat("n per group",n,"sig",length(s6)," overlap with n=4:",length(intersect(full,s6)),"of",length(full),"\n")}
cat(R.version.string,as.character(packageVersion("DESeq2")),as.character(packageVersion("org.Hs.eg.db")),"\n")
