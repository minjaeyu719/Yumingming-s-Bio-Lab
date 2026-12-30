# 16S rRNA Microbiome Analysis & Differential Abundance Benchmark

[← Repo Root](../README.md) · [Open Web & AI Hub](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) · [Full Blog (Auto-EN)](https://yumingming.tistory.com/?lang=en) · [✉ Email Alerts](https://follow.it/yumingming-s-bio-lab?leanpub)

Empirical 4-tool differential abundance benchmark (`ANCOM-BC2`, `MaAsLin 3`, `ALDEx2`, `DESeq2`) on HMP gingival 16S data with 20 null random splits, plus QIIME2 downstream analysis scripts.

> 같은 HMP 16S 데이터에서 ANCOM-BC2·MaAsLin 3·ALDEx2·DESeq2 4종을 실측 비교한 벤치마크 스크립트와 QIIME2 후속 분석 코드입니다.

## Runnable Scripts in This Folder

| Code | Script File | Run Command (inside subfolder) | Verified Scope |
|---|---|---|---|
| `CB-047` | [CB-047-microbiome-da-tools/00_install.R](CB-047-microbiome-da-tools/00_install.R) | `Rscript 00_install.R` | Install MicrobiomeBenchmarkData, ANCOMBC, maaslin3, ALDEx2, DESeq2 |
| `CB-047` | [CB-047-microbiome-da-tools/post_code.R](CB-047-microbiome-da-tools/post_code.R) | `Rscript post_code.R` | HMP 2012 gingival 16S — 0–49 OTUs + 20 null split false-positive audit |
| `CB-002` | [CB-002-qiime2-16s/qiime2_downstream.R](CB-002-qiime2-16s/qiime2_downstream.R) | `Rscript qiime2_downstream.R` | QIIME2 export downstream diversity & taxonomy visualization in R |

## Linked Tutorials & English Briefs

| Code | Topic (English & Korean) | English Brief | Full Tutorial |
|---|---|---|---|
| `CB-047` | **16S DA 4-tool benchmark: ANCOM-BC2 vs MaAsLin 3 vs ALDEx2 vs DESeq2**<br><sub>ANCOM-BC2·MaAsLin 3·ALDEx2·DESeq2 비교, 같은 16S에서 유의 OTU 0~49개</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/16s-differential-abundance-benchmark.html) | [Auto-EN](https://yumingming.tistory.com/234?lang=en) · [KR](https://yumingming.tistory.com/234) |
| `CB-002` | **QIIME2 16S rRNA workflow (Docker, DADA2, diversity, taxonomy)**<br><sub>QIIME2 사용법, Docker 설치부터 16S rRNA 분석(DADA2·diversity·taxonomy)까지</sub> | — | [Auto-EN](https://yumingming.tistory.com/17?lang=en) · [KR](https://yumingming.tistory.com/17) |
| `CB-003` | **phyloseq downstream 16S diversity & composition visualization (R)**<br><sub>Phyloseq로 마이크로바이옴 분석하기 — R에서 QIIME2 결과의 다양성·조성 시각화</sub> | — | [Auto-EN](https://yumingming.tistory.com/23?lang=en) · [KR](https://yumingming.tistory.com/23) |
