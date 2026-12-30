# Pathway Enrichment & Co-expression Networks

[← Repo Root](../README.md) · [Open Web & AI Hub](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) · [Full Blog (Auto-EN)](https://yumingming.tistory.com/?lang=en) · [✉ Email Alerts](https://follow.it/yumingming-s-bio-lab?leanpub)

Verified R scripts for GO/KEGG Over-Representation Analysis (ORA), ranked GSEA (`clusterProfiler`), and single-sample pathway scoring (`GSVA`), paired with WGCNA and Python GSEApy tutorials.

> GO·KEGG·GSEA 농축분석(clusterProfiler)과 샘플별 경로 활성 점수(GSVA) 실행 스크립트 및 WGCNA·GSEApy 해설 가이드입니다.

## Runnable Scripts in This Folder

| Code | Script File | Run Command (inside subfolder) | Verified Scope |
|---|---|---|---|
| `CB-005` | [CB-005-clusterprofiler/run_post_code.R](CB-005-clusterprofiler/run_post_code.R) | `Rscript run_post_code.R` | airway DEGs — bitr ID mapping, enrichGO/KEGG (ORA) & gseGO (GSEA) |
| `CB-019` | [CB-019-gsva/run_gsva.R](CB-019-gsva/run_gsva.R) | `Rscript run_gsva.R` | MSigDB Hallmark single-sample pathway scores + limma |

## Linked Tutorials & English Briefs

| Code | Topic (English & Korean) | English Brief | Full Tutorial |
|---|---|---|---|
| `CB-005` | **clusterProfiler GO, KEGG, ORA & GSEA pathway enrichment (R)**<br><sub>clusterProfiler로 GO·KEGG·GSEA 농축분석하기 — DEG 목록의 생물학적 의미 해석 (R 실전)</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/clusterprofiler-go-kegg-gsea-guide.html) | [Auto-EN](https://yumingming.tistory.com/37?lang=en) · [KR](https://yumingming.tistory.com/37) |
| `CB-019` | **GSVA single-sample pathway activity scoring (MSigDB Hallmark, R)**<br><sub>GSVA로 샘플별 경로 활성 점수 매기기 (R 실전)</sub> | — | [Auto-EN](https://yumingming.tistory.com/102?lang=en) · [KR](https://yumingming.tistory.com/102) |
| `CB-011` | **WGCNA gene co-expression networks (GTEx modules & hub genes)**<br><sub>WGCNA로 유전자 공발현 네트워크 분석하기 — 모듈부터 허브 유전자까지 (R 실전)</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/wgcna-coexpression-network-guide.html) | [Auto-EN](https://yumingming.tistory.com/84?lang=en) · [KR](https://yumingming.tistory.com/84) |
| `CB-034` | **GSEApy in Python: ORA (Enrichr) and preranked GSEA pathway analysis**<br><sub>gseapy 설치와 사용법, 파이썬으로 ORA(enrichr)와 GSEA(prerank) 실행하기</sub> | — | [Auto-EN](https://yumingming.tistory.com/166?lang=en) · [KR](https://yumingming.tistory.com/166) |
