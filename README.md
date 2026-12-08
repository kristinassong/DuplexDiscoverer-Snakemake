# DuplexDiscovereR-Snakemake

A [Snakemake](https://snakemake.readthedocs.io/en/stable/) 🐍 workflow that detects **snoRNA – partner RNA interactions** in RNA crosslinking and proximity-ligation data. It supports seven protocols and works for any organism with a genome FASTA and GTF (e.g. human, mouse). It calls duplex groups with [DuplexDiscovereR](https://bioconductor.org/packages/DuplexDiscovereR). It scores each snoRNA–partner duplex with [IntaRNA](https://github.com/BackofenLab/IntaRNA). It then merges interactions across samples and protocols into one table.

🌟 DuplexDiscovereR reference 🌟<br/>
https://pubmed.ncbi.nlm.nih.gov/40219963/

## Supported protocols

| Protocol    | Layout | Strandedness | Type                | Crosslinker                |
| ----------- | ------ | ------------ | ------------------- | -------------------------- |
| PARIS       | SE     | forward      | duplex crosslinking | psoralen (AMT)             |
| PARIS2      | SE     | forward      | duplex crosslinking | psoralen (AMT, amotosalen) |
| SPLASH      | SE     | forward      | duplex crosslinking | biotinylated psoralen      |
| LIGR-seq    | SE     | forward      | duplex crosslinking | psoralen (AMT)             |
| KARR-seq    | PE     | reverse      | proximity ligation  | kethoxal                   |
| snoKARR-seq | PE     | reverse      | proximity ligation  | kethoxal                   |
| RIC-seq     | PE     | reverse      | proximity ligation  | formaldehyde               |

Psoralen crosslinks base-paired RNA directly. Proximity ligation also captures RNAs that are near each other but not base-paired. So DGs from protocols listed in `proximity_protocols` are kept only if IntaRNA predicts ≥ `intarna_min_bp` base pairs.

Any combination of protocols and any number of samples can be run: list only the samples you want in the sample sheet.

## Example dataset

The provided sample sheet lists 71 human (hg38) samples from all seven protocols:

| Protocol    | Reference                                   | Accession            | Samples | Layout |
| ----------- | ------------------------------------------- | -------------------- | ------: | ------ |
| PARIS       | Lu et al. 2016 *Cell*                       | GSE74353             | 5       | SE     |
| PARIS2      | Zhang et al. 2021 *Nature Communications*   | GSE149493            | 10      | SE     |
| PARIS2      | Zhang et al. 2023 *PNAS*                    | GSE234689            | 9       | SE     |
| SPLASH      | Aw et al. 2016 *Molecular Cell*             | PRJNA318958          | 13      | SE     |
| LIGR-seq    | Sharma et al. 2016 *Molecular Cell*         | GSE80167             | 2       | SE     |
| KARR-seq    | Wu et al. 2024 *Nature Biotechnology*       | GSE166155            | 10      | PE     |
| snoKARR-seq | Liu et al. 2025 *Cell*                      | GSE261702            | 18      | PE     |
| RIC-seq     | Cai et al. 2020 *Nature*                    | GSE127188            | 4       | PE     |

Per-sample details (protocol, layout, FASTQ paths, organism, cell type, reference) are in [`resources/hg38_samples.txt`](resources/hg38_samples.txt).

## Using other samples or organisms

- **Other samples:** write your own sample sheet (format under [Samples](#2-samples)) and point `samples` in `config/config.yaml` to it. If you download with the `wget_fq` rule, also update the list `sra_ids` points to.
- **Other organisms (e.g. mouse):** in `config/config.yaml`, change:
  - `genome_fasta` and `genome_gtf` to that organism's genome and annotation
  - `rdna_fasta` to its rDNA repeat unit (e.g. GenBank BK000964 for mouse), and `rdna_mask_region` / `rdna_mask_exclude` to the 45S region and any repeats to exclude in that sequence
  - `snorna_bed` to that organism's snoRNAs, with gene IDs matching the GTF
  - `sjdb_overhang` to the maximum read length − 1

  Chromosome names must be Ensembl style (`1`, `X`, `MT`, not `chr1`): the snoRNA junction filter keeps only chromosomes 1–22, X, Y and MT.

## Requirements

- **Snakemake 7.x.** Tested with Snakemake `v7.32.4` and Python `v3.9.18`.
- **Conda.** Each rule's software is installed from `workflow/envs/` (`use-conda: True` in the profile).
- **Environment modules.** The `rdna_mask` rule loads `StdEnv/2023`, `gcc/12.3`, `blast+/2.15.0` and `bedtools/2.31.0` as modules (`use-envmodules: True`), as on the Digital Research Alliance of Canada clusters. Edit the `envmodules:` line in `workflow/rules/mapping.smk` for other clusters.
- **DuplexDiscovereR** is installed automatically by the `install_duplexdiscoverer` rule. It clones the package from Bioconductor git into `resources/DuplexDiscovereR/` and patches it for the current `cigarillo` API. This rule needs internet access.

## Setup

### 1. Reference files (`config/config.yaml`)

| Key            | Description |
| -------------- | ----------- |
| `genome_fasta` | Ensembl GRCh38 release 110 primary assembly FASTA |
| `genome_gtf`   | Gene annotation GTF matching the genome (Ensembl GRCh38 release 110 was used here) |
| `rdna_fasta`   | Human rDNA repeat unit (GenBank [KY962518.1](https://www.ncbi.nlm.nih.gov/nuccore/KY962518.1)), included in `resources/` |
| `snorna_bed`   | snoRNAs of interest (BED6, gene ID in column 4), included as `resources/snoFlake_sno.bed` |

The `genome_fasta` and `genome_gtf` paths in `config/config.yaml` point to the author's project space; change them to your own copies.

### 2. Samples

- **Sample sheet** (`samples` in `config/config.yaml`; example: `resources/hg38_samples.txt`): tab-separated, one row per sample.

  | Column      | Description |
  | ----------- | ----------- |
  | `sample_id` | Unique sample name (the example uses `{protocol}_hg38_{SRR}`) |
  | `protocol`  | One of `PARIS`, `PARIS2`, `SPLASH`, `LIGRseq`, `KARRseq`, `snoKARRseq`, `RICseq` |
  | `layout`    | `SE` or `PE` |
  | `r1`, `r2`  | FASTQ paths (`r2` empty for SE) |
  | `organism`, `cell_type`, `reference` | Sample information (not used by the workflow) |

- **Download list** (`sra_ids` in `config/config.yaml`; example: `resources/hg38_sra_ids.txt`): two tab-separated columns, a prefix (the example uses `{protocol}_hg38`) and the FASTQ URL from [SRA Explorer](https://sra-explorer.info/). Each file is saved as `resources/data/{prefix}_{file name}`, which must match the `r1`/`r2` paths in the sample sheet.

### 3. SLURM profile

In `profile_slurm/cluster_config.yaml`, replace `account` and `mail-user` under `__default__` with your own SLURM account and email. Per-rule CPU, memory and time requests are set in the same file.

## Workflow

1. **Download** (`wget_fq`): fetch all FASTQ files in the download list into `resources/data/`. Verify the downloads before continuing.
2. **Preprocessing** (fastp):
   - PARIS: 3′ adapter trimming → deduplication → 5′ UMI/barcode trimming (11 nt)
   - PARIS2, SPLASH, LIGR-seq: quality and length filtering (no deduplication)
   - KARR-seq, snoKARR-seq: merge read pairs, deduplicate
   - RIC-seq: merge read pairs, deduplicate, trim poly(X) tails

   Paired-end samples enter STAR as merged single-end reads.
3. **Mapping** (STAR): align to the genome plus the rDNA unit (contig `rDNA`), with chimeric detection settings tuned per protocol group. Chimeras from reverse-stranded libraries (KARR-seq, snoKARR-seq, RIC-seq) get their strands flipped.
4. **snoRNA junction filter**:
   - Keep chimeric reads with a breakpoint on a snoRNA from `snorna_bed` (padded by 25 nt).
   - Reads whose best placement has an arm on the rDNA mask (the 45S region of the rDNA unit plus its rRNA-like copies in the genome, found with BLAST) are set aside in `*_Chimeric.rRNA.junction` and not used downstream.
   - Keep only the best-scoring placements on the numbered chromosomes, X, Y and MT (Ensembl-style names, no `chr` prefix).
5. **DuplexDiscovereR**: cluster chimeric reads into duplex groups (DGs) per sample and annotate each arm with the GTF.
6. **IntaRNA**: for each snoRNA – partner DG (partner biotype in `partner_biotypes`), predict the hybrid between the two arms and record the base pairs (`n_bp`), energy and binding sites.
7. **Aggregation**:
   - For proximity-ligation protocols (KARR-seq, snoKARR-seq, RIC-seq), keep only DGs with at least `intarna_min_bp` predicted base pairs.
   - Merge DGs across samples around seeds: the DG with the most reads is the seed, and every DG overlapping it by ≥ `merge_min_frac` of the shorter arm on **both** arms joins its interaction.
   - Pool read support and take the annotation and IntaRNA hybrid from the seed DG.
8. **MultiQC**: QC summary of fastp and STAR.

## Running the workflow

From the repository root:

```
snakemake -n                          # dry run
snakemake --profile profile_slurm     # submit all jobs to SLURM
```

## Output

| File | Description |
| ---- | ----------- |
| `results/interactions/snoRNA_interactions_merged.tsv`   | All merged snoRNA – partner interactions |
| `results/interactions/snoRNA_interactions_filtered.tsv` | Interactions with `n_reads` ≥ `filter_min_reads` |
| `results/interactions/superset_gi.rds`                  | Merged interactions as a `GInteractions` object |
| `results/duplexdiscoverer/{sample}/`                    | Per-sample DGs (`_dgs.tsv`, `_dgs.rds`) and chimeric read statistics |
| `results/intarna/{sample}/{sample}_intarna.tsv`         | Per-sample IntaRNA predictions |
| `results/star/{sample}/`                                | STAR output, filtered snoRNA chimeras (`_Chimeric.sno.junction`), rRNA chimeras (`_Chimeric.rRNA.junction`) |
| `results/multiqc/multiqc_report.html`                   | QC report |

### Columns of the interaction tables

The left arm is always the snoRNA; the right arm is the partner. Coordinates are 1-based and inclusive.

| Column | Description |
| ------ | ----------- |
| `left_name`, `left_id`, `left_type` | snoRNA gene name, Ensembl ID, biotype |
| `left_chrom`, `left_start`, `left_end`, `left_strand` | snoRNA arm: span of all merged DG arms |
| `right_name`, `right_id`, `right_type` | Partner gene name, Ensembl ID, biotype |
| `right_chrom`, `right_start`, `right_end`, `right_strand` | Partner arm: span of all merged DG arms |
| `n_reads` | Total chimeric reads supporting the interaction, over all samples |
| `n_samples`, `n_protocols` | Number of supporting samples and protocols |
| `protocols` | Supporting protocols |
| `reads_by_protocol` | Read count per protocol (`protocol:reads;...`) |
| `left_site_start`, `left_site_end` | IntaRNA binding site on the snoRNA (genomic coordinates) |
| `right_site_start`, `right_site_end` | IntaRNA binding site on the partner (genomic coordinates) |
| `n_bp` | Predicted intermolecular base pairs |
| `hybrid_E` | IntaRNA hybrid energy (kcal/mol) |
| `hybridDP` | Hybrid structure in dot-bracket notation |
| `site_support` | Fraction of the interaction's reads whose own DG hybrid overlaps the seed's binding sites on both RNAs (`NA` if the seed has no hybrid) |

Annotation and binding site come from the seed DG (the DG with the most reads). Partners on the mitochondrial chromosome are kept; filter on `right_chrom` if needed. Reads with tied best placements count at each placement.

## Key parameters (`config/config.yaml`)

| Key | Default | Description |
| --- | ------- | ----------- |
| `sjdb_overhang` | 288 | STAR `--sjdbOverhang` (max read length − 1) |
| `collapse_n_inter` | 5 | DuplexDiscovereR: collapse similar reads before clustering |
| `gap_collapse_similar` | 2 | DuplexDiscovereR: max gap for collapsing similar reads |
| `partner_biotypes` | `[protein_coding]` | Partner biotypes kept |
| `proximity_protocols` | `[KARRseq, snoKARRseq, RICseq]` | Protocols filtered by `intarna_min_bp` |
| `intarna_min_bp` | 5 | Minimum predicted base pairs for proximity-ligation DGs |
| `intarna_no_seed` | true | Run IntaRNA without a seed requirement |
| `merge_min_frac` | 0.5 | Arm overlap needed to merge DGs across samples |
| `filter_min_reads` | 5 | Minimum `n_reads` in the filtered table |
| `rdna_mask_*` | | Region, BLAST thresholds and overlap fraction for the rDNA mask |

## Contact

If you have any specific questions regarding this Snakemake workflow, please contact [Kristina Sungeun Song](mailto:kristina.song@usherbrooke.ca). Questions on the technicalities of DuplexDiscovereR should be addressed to the [original authors](mailto:irmtraud.meyer@cantab.net).
