# CB-031: samtools·bcftools 사용법, BAM 정렬·인덱싱과 VCF 변이 필터링
# Tutorial: https://yumingming.tistory.com/148
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

suppressMessages(library(Rsamtools)); print(packageVersion("Rsamtools")); print(packageVersion("Rhtslib"))
asBam("toy.sam","toyR",overwrite=TRUE,indexDestination=FALSE)
print(try(indexBam("toyR.bam")))
pp<-PileupParam(max_depth=1000,min_base_quality=0,min_mapq=0,min_nucleotide_depth=0,distinguish_strands=FALSE,distinguish_nucleotides=FALSE,include_deletions=FALSE)
p<-pileup("toyR.bam",pileupParam=pp); for(r in c("ref","ref2")){q<-p[p$seqnames==r,];cat(r,nrow(q),sum(q$count),"\n");print(setNames(q$count,q$pos))}
b<-scanBam("toyR.bam")[[1]]; print(data.frame(b$qname,b$flag,b$mapq)); print(as.integer(b$qual[[1]])[1:5])
# name-sorted -> index
sortBam("toyR.bam","toyname",byQname=TRUE); print(try(indexBam("toyname.bam")))
f<-system.file("extdata","ex1.bam",package="Rsamtools"); print(f)
b<-scanBam(f,param=ScanBamParam(what=c("qname","flag","rname","strand","pos","qwidth","mapq","cigar","mrnm","mpos","isize")))[[1]]
d<-as.data.frame(b); write.table(d,"ex1.tsv",sep="\t",quote=FALSE,row.names=FALSE); print(nrow(d)); print(sort(table(d$flag),decreasing=TRUE)); print(scanBamHeader(f)[[1]]$targets)
pp<-PileupParam(max_depth=8000,min_base_quality=0,min_mapq=0,min_nucleotide_depth=0,distinguish_strands=FALSE,distinguish_nucleotides=FALSE,include_deletions=FALSE)
p<-pileup(f,pileupParam=pp); write.table(p,"ex1_depth.tsv",sep="\t",quote=FALSE,row.names=FALSE)
L<-scanBamHeader(f)[[1]]$targets
for(r in names(L)){q<-p[p$seqnames==r,];cat(r,L[r],"cov",nrow(q),nrow(q)/L[r]*100,"mean",sum(q$count)/L[r],"max",max(q$count),"\n")}
