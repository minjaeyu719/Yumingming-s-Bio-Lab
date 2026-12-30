# CB-002: QIIME2 사용법, Docker 설치부터 16S rRNA 분석(DADA2·diversity·taxonomy)까지
# Tutorial: https://yumingming.tistory.com/17
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# /17 QIIME2 글의 그림 자료. R 패키지 mia 1.18.0 의 extdata 에 들어 있는 Moving Pictures 결과(QIIME 2 2020.8, trunc-len 120)를 읽는다.
# Rscript analysis.R  (내려받는 파일 없음)
suppressMessages({library(qiime2R); library(phyloseq); library(vegan); library(ape)})
d <- system.file('extdata', package='mia'); q <- function(f) file.path(d, f)
tab <- read_qza(q('table.qza'))$data; tree <- read_qza(q('tree.qza'))$data; tax <- read_qza(q('taxonomy.qza'))$data
m <- read.delim(q('sample-metadata.tsv'), check.names=FALSE); m <- m[m[[1]] != '#q2:types',]; rownames(m) <- m[[1]]
cat('table', dim(tab), 'tree', length(tree$tip.label), 'tax', nrow(tax), 'match', all(rownames(tab) %in% tree$tip.label), all(rownames(tab) %in% tax$Feature.ID), '\n')
dep <- colSums(tab); print(sort(dep)); print(table(m[colnames(tab),'body-site']))
print(head(tax$Taxon, 3))
depth <- 1103; k <- names(dep)[dep >= depth]; cat('남은 시료', length(k), '제외', setdiff(names(dep), k), m[setdiff(names(dep), k),'body-site'], '\n')
cat('read 유지', length(k)*depth, sum(dep), length(k)*depth/sum(dep), '\n')
set.seed(17); rar <- t(rrarefy(t(tab[,k]), depth))
rar <- rar[rowSums(rar) > 0,]
# Faith's PD: 시료의 ASV 에서 뿌리까지 가지 길이의 합
faith <- function(tr, ids){ tr <- reorder(tr,'postorder'); n <- length(tr$tip.label); has <- c(tr$tip.label %in% ids, rep(FALSE, tr$Nnode)); for(i in seq_len(nrow(tr$edge))) if(has[tr$edge[i,2]]) has[tr$edge[i,1]] <- TRUE; sum(tr$edge.length[has[tr$edge[,2]]]) }
pd <- sapply(k, function(s) faith(tree, rownames(rar)[rar[,s] > 0]))
obs <- colSums(rar > 0)
# unweighted UniFrac: 두 시료 가운데 한쪽에만 이어진 가지 길이 / 어느 쪽에든 이어진 가지 길이 (phyloseq::UniFrac 은 세 갈래 뿌리에서 경고가 나 직접 계산)
edge <- function(tr, ids){ has <- c(tr$tip.label %in% ids, rep(FALSE, tr$Nnode)); for(i in seq_len(nrow(tr$edge))) if(has[tr$edge[i,2]]) has[tr$edge[i,1]] <- TRUE; has[tr$edge[,2]] }
tp <- reorder(tree,'postorder'); E1 <- sapply(k, function(s) edge(tp, rownames(rar)[rar[,s] > 0])); w <- tp$edge.length
uf <- matrix(0, length(k), length(k), dimnames=list(k,k)); for(i in seq_along(k)) for(j in seq_along(k)) uf[i,j] <- sum(w[xor(E1[,i],E1[,j])])/sum(w[E1[,i]|E1[,j]]); uf <- as.dist(uf)
ps <- phyloseq(otu_table(rar, taxa_are_rows=TRUE), phy_tree(multi2di(keep.tip(tree, rownames(rar))))); cat('phyloseq 대조 최대 차이', max(abs(UniFrac(ps, weighted=FALSE)-uf)), '\n')
pc <- pcoa(uf); ax <- pc$vectors[,1:2]; ev <- pc$values$Eigenvalues; rel <- ev/sum(ev)
cat('PCoA', rel[1:3], ev[1:3]/sum(ev[ev>0]), 'min ev', min(ev), 'rooted', is.rooted(tree), '\n')
site <- m[k,'body-site']; sub <- m[k,'subject']
print(tapply(pd, site, function(x) round(c(n=length(x), median=median(x), min=min(x), max=max(x)),2)))
print(kruskal.test(pd, factor(site))); print(kruskal.test(pd, factor(sub)))
print(pairwise.wilcox.test(pd, site, p.adjust.method='BH', exact=FALSE))
set.seed(17); print(adonis2(uf ~ site, data=data.frame(site=site), permutations=999)); set.seed(17); print(adonis2(uf ~ sub, data=data.frame(sub=sub), permutations=999))
M <- as.matrix(uf); same <- outer(site, site, '=='); up <- upper.tri(M); cat('거리 같은 부위', median(M[up&same]), '다른 부위', median(M[up&!same]), '\n')
write.csv(data.frame(sample=k, site, subject=sub, depth=dep[k], pd, obs, pc1=ax[,1], pc2=ax[,2]), 'samples.csv', row.names=FALSE)
write.csv(data.frame(sample=names(dep), site=m[names(dep),'body-site'], depth=dep), 'depth.csv', row.names=FALSE)
writeLines(as.character(rel[1:2]), 'pcoa_var.txt')
# 분류군 조성: 시료별 비율의 부위별 평균(전체 table, 바 플롯과 같은 입력)
tx <- setNames(tax$Taxon, tax$Feature.ID)[rownames(tab)]; g <- function(p) { x <- sub(paste0('.*', p, '([^;]*).*'), '\\1', tx); x[!grepl(p, tx, fixed=TRUE) | x==''] <- NA; trimws(x) }
for (lv in c('p__','g__')) { x <- g(lv); x[is.na(x)] <- '미분류'; a <- rowsum(tab, x); r <- sweep(a, 2, colSums(a), '/'); mn <- sapply(split(colnames(r), m[colnames(r),'body-site']), function(s) rowMeans(r[,s,drop=FALSE])); mn <- mn[order(-rowMeans(mn)),]; cat(lv, nrow(mn), '\n'); print(round(100*head(mn,14),1)); write.csv(mn, paste0('mean_', substr(lv,1,1), '.csv')) ; if(lv=='p__') write.csv(r, 'phylum_by_sample.csv')}
# 깊이별 남는 시료
for (dd in c(500,1103,2000,3000,5000)) cat(dd, sum(dep>=dd), '\n')
x <- g('g__'); x[is.na(x)] <- '미분류'; a <- rowsum(tab, x); r <- sweep(a,2,colSums(a),'/'); cat('Bacteroides 비율\n'); print(round(100*sort(r['Bacteroides',]),1))
