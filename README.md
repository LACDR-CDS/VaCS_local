# VaCS — Variant Concern Scoring

VaCS is a computational framework for identifying, annotating and prioritizing genetic variants of potential concern in cell and gene therapy products. It integrates clinical, cancer-associated and predicted functional evidence into interpretable variant concern scores and supports gene-level prioritization.

VaCS can be used with RNA-seq, whole-exome sequencing (WES), whole-genome sequencing (WGS), or previously called variants in VCF format. The RNA-seq workflow is also available through the [online platform](https://vacs-platform.web.app/).

> **Development status:** This repository is being prepared for release. Download links, container tags and software versions marked TBD must be finalized. The unified pipeline and installation instructions have not yet been validated on a clean installation.

## Contents

1. [Download reference resources](#1-download-reference-resources)
2. [Run RNA-seq using Docker](#2-run-rna-seq-using-docker)
3. [Local installation](#3-local-installation)
4. [Run RNA-seq locally](#4-run-rna-seq-locally)
5. [Run WES or WGS locally](#5-run-wes-or-wgs-locally)
6. [Annotate and score an existing VCF](#6-annotate-and-score-an-existing-vcf)
7. [Arguments and outputs](#7-arguments-and-outputs)
8. [Manuscript reproducibility](#8-manuscript-reproducibility)

## 1. Download reference resources

Clone the repository and run subsequent commands from its root (the directory containing `main.sh`). Replace placeholders before executing commands.

```bash
git clone <PUBLIC_REPOSITORY_URL>
cd <REPOSITORY_NAME>
mkdir -p data/resources results
```

### Reference genome and annotation files

Large reference resources are distributed separately through Google Cloud Storage. Download the files required for your workflow and preserve the directory structure expected by the scripts.

| Resource | Required for | Download |
|---|---|---|
| GRCh38 reference FASTA, FASTA index and sequence dictionary | FASTQ workflows | Google Cloud resource directory |
| RefSeq GTF (GTF dictionary generated locally) | All workflows | Google Cloud resource directory |
| STAR genome index | RNA-seq | Generated locally from FASTA and GTF |
| BWA genome index | WES/WGS | Google Cloud resource directory |
| GATK known-sites VCFs and indexes | FASTQ workflows using BQSR | Google Cloud resource directory |
| Public variant annotation database (`variantDB_public.json`) | All workflows | Google Cloud resource directory |
| COSMIC v99 archives | Annotation and scoring | Download separately from COSMIC (account required) |
| VEP offline cache | All workflows | Ensembl (see below) |

Install the Google Cloud CLI and download the selected resources from the repository root. Do not synchronize the entire bucket: STAR indices, the GTF dictionary, raw COSMIC files and the combined annotation JSON are intentionally excluded.

```bash
mkdir -p data/resources/annotationFiles
BASE=gs://vacs-references-2026/resources
REF=GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set

gcloud storage cp \
    "$BASE/$REF.fna" \
    "$BASE/$REF.dict" \
    "$BASE/$REF.fna.fai" \
    "$BASE/$REF.fna.amb" \
    "$BASE/$REF.fna.ann" \
    "$BASE/$REF.fna.bwt" \
    "$BASE/$REF.fna.pac" \
    "$BASE/$REF.fna.sa" \
    "$BASE/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf" \
    "$BASE/adapters.fa" \
    "$BASE/phix174_ill.ref.fa.gz" \
    "$BASE/chromAliases.pickle" \
    "$BASE/decoys.bed" \
    "$BASE/resources_broad_hg38_v0_1000G_phase1.snps.high_confidence.hg38.vcf.gz" \
    "$BASE/resources_broad_hg38_v0_1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi" \
    "$BASE/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz" \
    "$BASE/resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz.tbi" \
    "$BASE/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
    "$BASE/resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi" \
    data/resources/

# Download the precomputed non-COSMIC annotation JSON.
gcloud storage cp "$BASE/annotationFiles/variantDB_public.json" data/resources/annotationFiles/
```

If access is restricted, authenticate with `gcloud auth login` and obtain read permission. The public JSON is prepared and uploaded by the maintainer; users do not need to build it. Do not distribute the locally merged JSON or GTF pickle.

### COSMIC installation (required for the current scoring configuration)

Register with [COSMIC](https://www.cosmickb.org/), accept the applicable licence, and download these three v99 GRCh38 TSV archives into `data/resources/`:

- `Cosmic_Classification_Tsv_v99_GRCh38.tar`
- `Cosmic_MutantCensus_Tsv_v99_GRCh38.tar`
- `Cosmic_CancerGeneCensus_Tsv_v99_GRCh38.tar`

After completing the Google Cloud downloads above and installing the Python environment (Section 3), run from the repository root. `prepareCOSMIC.py` requires the downloaded public JSON and does not download or rebuild it:

```bash
python prepareCOSMIC.py
```

The script extracts the required TSV files and merges COSMIC annotations into `annotationFiles/variantDB_public.json`, writing `annotationFiles/variantDB_new.json`. Existing output is not overwritten unless `--force` is supplied. The Cancer Gene Census TSV is retained for scoring. For Docker-only installation, after pulling the image in Section 2, run:

```bash
docker run --rm -v "$PWD/data:/app/data" -w /app \
    --entrypoint python ghcr.io/rafaella-buzatu/vacs_local:0.1.1 prepareCOSMIC.py
```

The GTF dictionary is generated automatically by `variantAnnotation.py` if absent. Do not download or distribute an existing dictionary. Keep all locally licensed data and generated resources out of Git and container images.

The reference assembly is GRCh38, using `GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna` (including hs38d1 decoys and excluding alternate haplotypes). Known paths in the current scripts include:

```text
data/resources/
├── GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
├── GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gtf
├── gtfDictNCBI_new.pickle  # generated locally
├── resources_broad_hg38_v0_Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
├── resources_broad_hg38_v0_1000G_phase1.snps.high_confidence.hg38.vcf.gz
├── resources_broad_hg38_v0_Homo_sapiens_assembly38.known_indels.vcf.gz
├── Cosmic_CancerGeneCensus_v99_GRCh38.tsv.gz
└── annotationFiles/
    ├── variantDB_public.json  # downloaded
    └── variantDB_new.json  # generated locally
```

Include the corresponding indexes and aligner resources. The GTF dictionary can be generated by the annotation script if absent. The STAR index is generated locally by the alignment workflow when missing (the index-generation helper uses the reference FASTA and GTF, with default sjdbOverhang=100). Allow sufficient disk space and RAM for the first run. Do not create an empty genomeIndices directory in advance if the alignment script checks directory existence. BWA indexes are supplied with the reference. The automatic STAR index check in bulkAlignment.py remains to be verified.

### Ensembl VEP cache

The current annotation workflow uses Ensembl VEP 115.2 with the offline human GRCh38 cache release 115. Download the cache once from Ensembl:

```bash
mkdir -p "$HOME/.vep"
wget -c https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_vep_115_GRCh38.tar.gz \
    -P "$HOME/.vep/"
tar -xzf "$HOME/.vep/homo_sapiens_vep_115_GRCh38.tar.gz" -C "$HOME/.vep/"
ls "$HOME/.vep/homo_sapiens/115_GRCh38/"
```

The current local annotation script mounts `$HOME/.vep` into the VEP container at `/opt/vep/.vep`. The standalone VaCS container should use the same cache via a bind mount. The cache URL and pinned VEP image tag should be checked before release.

### Input FASTQ files

Place each sample in its own directory, for example:

```text
data/sample_01/
├── sample_01_1.fastq.gz
└── sample_01_2.fastq.gz
```

Use a unique project name for each sample. Examples assume paired-end reads.

## 2. Run RNA-seq using Docker

Install Docker Engine and download the reference resources in Section 1. The standalone image is intended to include the RNA-seq software and Python dependencies, so a separate local Conda environment is not required.

```bash
docker pull ghcr.io/rafaella-buzatu/vacs_local:0.1.1
```

```bash
docker run --rm \
    --shm-size=32g \
    -v "$PWD/data:/app/data" \
    -v "$PWD/results:/app/results" \
    -v "$HOME/.vep:/opt/vep/.vep:ro" \
    -w /app --entrypoint bash \
    ghcr.io/rafaella-buzatu/vacs_local:0.1.1 \
    main.sh -i data/sample_01 -p sample_01 -d bulk -v GATK -n 8 -m 60
```

The workflow performs preprocessing/alignment, variant calling, annotation, conversion, VaCS scoring and HTML report generation. Bulk RNA-seq (GATK) additionally produces sVaCS = sum of gVaCS / number of genes with at least 10 counted fragments, using RefSeq gene bodies and HCbamout.bam. Gene-body counts and SAF annotations are temporary files and are removed after reporting. All reports contain gene_scores.csv (gene, gVaCS, number_of_variants); bulk RNA-seq GATK reports additionally contain sample_score.csv. Exome and VCF reports do not calculate sVaCS. The bind mounts preserve data and results outside the container.

**Release requirement:** The public image must be rebuilt with the unified `main.sh` and a container-compatible annotation implementation that invokes VEP directly rather than launching a nested Docker container. The existing worker image may use different arguments. The command above describes the intended public release, not a verified published image.

### Build and publish the standalone Docker image (maintainers)

Use the existing working RNA-seq Dockerfile as the starting point. Copy only public pipeline code and `requirements.txt` into the image; exclude data, results, credentials and cloud deployment code. Install the pinned external tools and VEP inside the image. The container annotation implementation must call VEP directly, not launch Docker recursively. Keep reference resources and the VEP cache as bind mounts.

Once the standalone Dockerfile is ready, build and test locally:

```bash
docker build -f Dockerfile.public -t ghcr.io/rafaella-buzatu/vacs_local:0.1.1 .
docker run --rm --entrypoint bash ghcr.io/rafaella-buzatu/vacs_local:0.1.1 -c 'python --version; STAR --version; gatk --version; vep --help'
```

Run a complete sample using the command in Section 2, substituting `ghcr.io/rafaella-buzatu/vacs_local:0.1.1` for the image placeholder. After successful testing, publish to GitHub Container Registry (replace `YOUR_GITHUB_OWNER` with the lowercase account or organization name):

```bash
export IMAGE=ghcr.io/YOUR_GITHUB_OWNER/vacs
# Authenticate with a token authorized to publish packages.
read -rs CR_PAT
printf '%s' "$CR_PAT" | docker login ghcr.io -u YOUR_GITHUB_OWNER --password-stdin
unset CR_PAT
docker tag ghcr.io/rafaella-buzatu/vacs_local:0.1.1 "$IMAGE:0.1.0"
docker push "$IMAGE:0.1.0"
```

Set package visibility to public if authorized, then test pulling without credentials. Record the release tag and digest. The Dockerfile and public image are not yet validated.

## 3. Local installation

Use Linux with Bash, standard GNU command-line utilities, Conda (or Mamba), and sufficient disk space and memory. Docker is also required by the current local VEP wrapper, even though the remainder of VaCS runs natively.

### 3.1 External bioinformatics software

Versions below are those reported in the manuscript.

| Tool | Version | Purpose |
|---|---|---|
| BBTools (BBDuk) | 38.95 | Adapter, quality and length trimming; phiX removal |
| STAR | 2.7.10a | RNA-seq alignment |
| Subread (featureCounts) | 2.0.3 | RNA-seq gene-body counting |
| BWA-MEM | 0.7.17-r1188 | DNA alignment |
| SAMtools | 1.13 | BAM/FASTA processing and coverage |
| GATK | 4.4.0.0 | Variant calling, recalibration and filtering |
| Picard | 3.1.0 (standalone); GATK bundles 3.0.0 | Sequence dictionaries and read groups |
| UMI-tools | 1.1.6 | UMI deduplication |
| FastQC | 0.11.9 | Read quality control |
| BCFtools | 1.18 | VCF sorting, BGZF compression and indexing |
| Java | OpenJDK 21.0.13.1 (observed local runtime; not a minimum requirement) | Java runtime |
| Ensembl VEP | 115.2 | Functional consequence prediction |
| VEP cache | 115 (human GRCh38) | Offline annotation |
| Docker Engine | 29.10.1 (observed local version) | VEP container execution |

### 3.2 Python environment

Download `environment.yml` and `requirements.txt` together with the repository. From the repository root:

```bash
conda env create -f environment.yml
conda activate vacs
```

Alternatively, in an existing compatible Python environment:

```bash
python -m pip install -r requirements.txt
```

These files specify Python dependencies only. Install the external executables listed in Section 3.1 separately. 

| Python package | Version | Purpose |
|---|---|---|
| NumPy | 1.24.4 | Numerical operations |
| SciPy | 1.10.1 | Imported by alignment preprocessing |
| pandas | 2.0.3 | Variant tables |
| pysam | 0.23.3 | VCF/BAM parsing |
| cyvcf2 | 0.31.4 | VCF annotation and writing |
| Plotly | 7.1.0 | Interactive HTML reports |
| tqdm | 4.67.1 | Progress reporting (candidate dependency) |
| intervaltree | 3.1.0 | Genomic interval operations (candidate dependency) |
| UMI-tools | 1.1.6 | UMI processing |

Install external tools using their official distributions or Bioconda. For example, the following installs the known aligner/preprocessing versions:

```bash
conda install -c conda-forge -c bioconda \
    bbmap=38.95 star=2.7.10a bwa=0.7.17 samtools=1.13
```

### 3.3 Configure executable paths

Ensure all command-line tools are available on `PATH`. The current GATK script also calls Picard using `java -jar $PICARD`, so set the environment variable to the actual JAR file:

```bash
export PICARD=/absolute/path/to/picard.jar
```

Check the installed tools and record their versions:

```bash
python --version
STAR --version
bwa 2>&1 | head -n 5
samtools --version
gatk --version
java -version
java -jar "$PICARD" CreateSequenceDictionary --version
umi_tools --version
fastqc --version
bcftools --version
bbduk.sh --version
docker --version
```

The current local annotation script launches `ensemblorg/ensembl-vep` via Docker. Pin the image to a verified tag or digest corresponding to VEP 115.2 before release; an unversioned image is not reproducible. Confirm Docker is accessible and the cache from Section 1 is installed. No native Perl/VEP installation is required with this wrapper.

## 4. Run RNA-seq locally

Activate the environment and run from the repository root:

```bash
conda activate vacs
bash main.sh -i data/sample_01 -p sample_01 -d bulk -v GATK -n 8 -m 60
```

RNA-seq alignment uses STAR, followed by RNA-aware GATK processing including SplitNCigarReads. Annotation, conversion, scoring and report generation follow automatically.

## 5. Run WES or WGS locally

The current DNA branch uses BWA and `GATK_exome.py` and is selected with `-d exome`.

### WES

```bash
bash main.sh -i data/WES_sample_01 -p WES_sample_01 -d exome -v GATK_exome -n 16 -m 60
```

### WGS

```bash
bash main.sh -i data/WGS_sample_01 -p WGS_sample_01 -d exome -v GATK_exome -n 30 -m 200
```

Both workflows share the same downstream annotation and scoring steps. Thread and memory values are examples, not minimum requirements.

## 6. Annotate and score an existing VCF

To skip read alignment and variant calling, supply a single-sample GRCh38 VCF (compressed or uncompressed):

```bash
bash main.sh -i data/sample_01.vcf.gz -p sample_01 -d vcf -n 8
```

VaCS sorts and BGZF-compresses the input using BCFtools and creates a Tabix (`.tbi`) index automatically. An existing index is not required. The source VCF is preserved unless it is itself the designated results file. Annotation, conversion, scoring and report generation then run as usual.

Input must contain called variants rather than gVCF reference blocks, use compatible chromosome identifiers, and provide appropriate depth information. The current converter uses the first sample; provide a single-sample VCF. Input FILTER values are preserved; GATK-specific hard filters are not applied to externally called variants.

For an already converted compatible annotated CSV, scoring can also be run directly:

```bash
python scoreVariants.py allAnnotated.csv all_variants_scored.csv.gz
python generateReport.py all_variants_scored.csv.gz report.html --sample sample_01
```

## 7. Arguments and outputs

| Argument | Description | Default |
|---|---|---|
| `-i` | FASTQ directory or VCF path | Required |
| `-p` | Project/sample name | Required |
| `-d` | `bulk`, `exome` or `vcf` | Required |
| `-v` | Variant caller | `GATK` for bulk; `GATK_exome` for exome; unused for VCF |
| `-n` | Thread count | 40 |
| `-m` | RAM parameter in GB | 250; unused in VCF mode |

Results are organized by sample and caller (e.g. `GATK` or `VCF`):

```text
results/sample_01/VCF/
├── variants.vcf.gz
├── variants.vcf.gz.tbi
├── variants_annotated.vcf.gz
├── variants_annotated_full.vcf.gz
├── vep_output.txt
└── report/
    ├── allAnnotated.csv
    ├── all_variants_scored.csv.gz
    ├── prioritized_variants.csv
    └── report.html
```

The report includes a variant score distribution, interactive variant explorer and gene-level scores. The default prioritized CSV threshold is 0.4. FastQC outputs are included when available. VaCS is a prioritization framework, not a standalone demonstration of product safety.

## 8. Manuscript reproducibility

The original manuscript analyses used Python 3.8.19, NumPy 1.24.4, pandas 2.0.3, matplotlib 3.7.5 and seaborn 0.13.2. The original VCF conversion implementation (`vcfConversion_old.py`) is retained for reproducibility. The cleaned-up public implementation improves allele-specific parsing, reference depth reporting and VEP annotation recovery and may produce differences from the original analysis.

Additional packages present in the research environment and potentially needed for figure reproduction include:

```bash
python -m pip install -r requirements-figures.txt
```

## Citation and license

Manuscript citation, release DOI, software license and third-party resource terms: TBD.
