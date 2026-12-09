# DuplexDiscoverer-Snakemake

A Snakemake 🐍 workflow that detects **snoRNA – partner RNA interactions** in RNA crosslinking and proximity-ligation data. It supports various protocols and works for any organism with a genome FASTA and GTF (e.g. human, mouse). It calls duplex groups with [DuplexDiscovereR](https://bioconductor.org/packages/DuplexDiscovereR) and scores each snoRNA–partner duplex with [IntaRNA](https://github.com/BackofenLab/IntaRNA).

🌟 DuplexDiscovereR reference 🌟<br/>
https://pubmed.ncbi.nlm.nih.gov/40219963/

## Workflow

1. **Download**: fetch FASTQ files into `resources/data/`.
2. **Preprocessing** (fastp): protocol-specific trimming and deduplication; paired-end reads are merged.
3. **Mapping** (STAR): align to the genome plus the rDNA unit, with chimeric settings tuned per protocol.
4. **snoRNA filter**: keep chimeric reads with an arm on a snoRNA in `snorna_bed`; set aside rRNA chimeras.
5. **DuplexDiscovereR**: cluster chimeric reads into duplex groups (DGs) per sample and annotate them.
6. **IntaRNA**: predict the hybrid between the two arms of each snoRNA – partner DG.
7. **Aggregation**: merge DGs across samples and protocols into one table of interactions.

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

Psoralen crosslinks base-paired RNA directly. Proximity ligation also captures RNAs that are near each other but not necessarily base-paired. So DGs from protocols listed in `proximity_protocols` are kept only if IntaRNA predicts ≥ `intarna_min_bp` base pairs.

Any combination of protocols and any number of samples can be run: list only the samples you want in the sample sheet.

## Requirements

- Tested with Snakemake `v7.32.4` and Python `v3.9.18`.
- **Conda**
- **Environment modules.** The `rdna_mask` rule loads BLAST+ and bedtools as modules (`use-envmodules: True`), as on the Digital Research Alliance of Canada clusters. Edit its `envmodules:` line in `workflow/rules/mapping.smk` for other clusters.
- **DuplexDiscovereR** is installed automatically from Bioconductor git (needs internet access).

## Setup

### 1. Reference files (`config/config.yaml`)

| Key            | Description |
| -------------- | ----------- |
| `genome_fasta` | Genome FASTA |
| `genome_gtf`   | Gene annotation GTF matching the genome |
| `rdna_fasta`   | rDNA repeat unit |
| `snorna_bed`   | snoRNAs of interest (BED6, gene ID in column 4) |

### 2. Samples

- **Sample sheet** (`resources/hg38_samples.txt`)

  | Column      | Description |
  | ----------- | ----------- |
  | `sample_id` | Unique sample name |
  | `protocol`  | e.g., `PARIS` |
  | `layout`    | `SE` or `PE` |
  | `r1`, `r2`  | FASTQ paths (`r2` empty for SE) |
  | `organism`, `cell_type`, `reference` | Sample information (optional) |

- **Download list** (`resources/hg38_sra_ids.txt`): two tab-separated columns, a prefix and the FASTQ URL from [SRA Explorer](https://sra-explorer.info/). Each file is saved as `resources/data/{prefix}_{file name}`, which must match the `r1`/`r2` paths in the sample sheet.

### 3. Parameters

All other parameters are set and commented in `config/config.yaml`. The ones most often changed are `partner_biotypes`, `proximity_protocols`, `intarna_min_bp`, `merge_min_frac` and `filter_min_reads`.

### 4. SLURM profile

In `profile_slurm/cluster_config.yaml`, replace `account` and `mail-user` under `__default__` with your own SLURM account and email. Per-rule CPU, memory and time requests are set in the same file.

### 5. Other organisms (e.g. mouse)

In `config/config.yaml`, change:
- `genome_fasta`, `genome_gtf` and `snorna_bed` to that organism's files (snoRNA gene IDs must match the GTF)
- `rdna_fasta` to its rDNA repeat unit, and `rdna_mask_region` / `rdna_mask_exclude` to the 45S region and any repeats to exclude in it
- `sjdb_overhang` to the maximum read length − 1

Chromosome names must be Ensembl style (`1`, `X`, `MT`, not `chr1`).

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
| `results/duplexdiscoverer/{sample}/`                    | Per-sample DGs and chimeric read statistics |
| `results/intarna/{sample}/{sample}_intarna.tsv`         | Per-sample IntaRNA predictions |
| `results/multiqc/multiqc_report.html`                   | QC report |

### Columns of the interaction tables

The left arm is always the snoRNA; the right arm is the partner. Coordinates are 1-based and inclusive. DGs merged into one interaction must overlap the DG with the most reads (the seed) on both arms; annotation and binding site come from the seed.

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
| `left_site_start`, `left_site_end` | IntaRNA binding site on the snoRNA |
| `right_site_start`, `right_site_end` | IntaRNA binding site on the partner |
| `n_bp` | Predicted intermolecular base pairs |
| `hybrid_E` | IntaRNA hybrid energy (kcal/mol) |
| `hybridDP` | Hybrid structure in dot-bracket notation |
| `site_support` | Fraction of the interaction's reads whose own DG hybrid overlaps the seed's binding sites on both RNAs (`NA` if the seed has no hybrid) |

## Contact

If you have any specific questions regarding this Snakemake workflow, please contact [Kristina Sungeun Song](mailto:kristina.song@usherbrooke.ca). Questions on the technicalities of DuplexDiscovereR should be addressed to the [original authors](mailto:irmtraud.meyer@cantab.net).
