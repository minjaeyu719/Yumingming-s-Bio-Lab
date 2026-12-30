# NGS Pipelines, Genomic Intervals & Public GEO Reanalysis

[← Repo Root](../README.md) · [Open Web & AI Hub](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) · [Full Blog (Auto-EN)](https://yumingming.tistory.com/?lang=en) · [✉ Email Alerts](https://follow.it/yumingming-s-bio-lab?leanpub)

Verified scripts for downloading and reanalyzing public GEO expression datasets (`GEOquery`), plus `samtools`/`bcftools` and `bedtools` CLI verification workflows.

> GEO 공개 발현 데이터 재분석(GEOquery), samtools/bcftools, bedtools 검증 스크립트 및 NGS 파이프라인(FastQC·STAR·GATK·pysam·Nextflow) 가이드입니다.

## Runnable Scripts in This Folder

| Code | Script File | Run Command (inside subfolder) | Verified Scope |
|---|---|---|---|
| `CB-012` | [CB-012-geoquery/geoquery_reanalysis.R](CB-012-geoquery/geoquery_reanalysis.R) | `Rscript geoquery_reanalysis.R` | GEOquery ExpressionSet retrieval, QC & differential analysis |
| `CB-031` | [CB-031-samtools-bcftools/verify_samtools_bcftools.R](CB-031-samtools-bcftools/verify_samtools_bcftools.R) | `Rscript verify_samtools_bcftools.R` | BAM sorting/indexing & VCF filtering verification |
| `CB-037` | [CB-037-bedtools/verify_bedtools.R](CB-037-bedtools/verify_bedtools.R) | `Rscript verify_bedtools.R` | BED coordinate intervals: intersect, merge, coverage, closest |

## Linked Tutorials & English Briefs

| Code | Topic (English & Korean) | English Brief | Full Tutorial |
|---|---|---|---|
| `CB-012` | **GEOquery public gene expression download & reanalysis (R)**<br><sub>GEOquery로 GEO 공개 발현 데이터 받아서 재분석하기 (R 실전)</sub> | — | [Auto-EN](https://yumingming.tistory.com/87?lang=en) · [KR](https://yumingming.tistory.com/87) |
| `CB-031` | **samtools & bcftools BAM sorting/indexing and VCF variant filtering**<br><sub>samtools·bcftools 사용법, BAM 정렬·인덱싱과 VCF 변이 필터링</sub> | — | [Auto-EN](https://yumingming.tistory.com/148?lang=en) · [KR](https://yumingming.tistory.com/148) |
| `CB-037` | **bedtools genomic intervals (intersect, merge, coverage, closest)**<br><sub>bedtools 설치(conda)와 사용법, intersect·merge·coverage·closest 예제와 BED 포맷</sub> | — | [Auto-EN](https://yumingming.tistory.com/183?lang=en) · [KR](https://yumingming.tistory.com/183) |
| `CB-025` | **FastQC & fastp sequencing read QC and trimming (NGS CLI 1)**<br><sub>FastQC·fastp로 시퀀싱 리드 품질검사·트리밍 (NGS Pipelines 1)</sub> | — | [Auto-EN](https://yumingming.tistory.com/118?lang=en) · [KR](https://yumingming.tistory.com/118) |
| `CB-026` | **BWA-MEM & STAR read alignment from FASTQ to BAM (NGS CLI 2)**<br><sub>BWA-MEM·STAR 사용법, FASTQ에서 BAM까지 리드 정렬 (NGS Pipelines 2)</sub> | — | [Auto-EN](https://yumingming.tistory.com/119?lang=en) · [KR](https://yumingming.tistory.com/119) |
| `CB-027` | **GATK HaplotypeCaller variant calling from BAM to VCF (NGS CLI 3)**<br><sub>GATK으로 변이 호출하기 — BAM에서 VCF까지 (NGS Pipelines 3)</sub> | — | [Auto-EN](https://yumingming.tistory.com/120?lang=en) · [KR](https://yumingming.tistory.com/120) |
| `CB-043` | **pysam in Python: BAM, VCF & FASTA fetch coordinates and pileup**<br><sub>pysam 사용법, 파이썬으로 BAM·VCF·FASTA 다루기(fetch 좌표계·pileup·필터링)</sub> | — | [Auto-EN](https://yumingming.tistory.com/219?lang=en) · [KR](https://yumingming.tistory.com/219) |
| `CB-044` | **Nextflow DSL2 & nf-core/rnaseq pipeline execution guide**<br><sub>Nextflow·nf-core 사용법, DSL2 채널·프로세스와 nf-core/rnaseq 실행</sub> | — | [Auto-EN](https://yumingming.tistory.com/225?lang=en) · [KR](https://yumingming.tistory.com/225) |
