###############################################################
# DuplexDiscovereR
###############################################################

rule install_duplexdiscoverer:
    output:
        touch("resources/.duplexdiscoverer_installed"),
    conda:
        "../envs/r.yaml"
    log:
        "results/logs/install_duplexdiscoverer.log",
    message:
        "Installing DuplexDiscovereR from Bioconductor git."
    shell:
        """
        rm -rf resources/DuplexDiscovereR
        git clone https://git.bioconductor.org/packages/DuplexDiscovereR resources/DuplexDiscovereR 2> {log}
        sed -i 's/GenomicAlignments::cigarWidthAlongReferenceSpace/cigarillo::cigar_extent_along_ref/g' resources/DuplexDiscovereR/R/utils_preproc.R
        sed -i 's/cigarWidthAlongReferenceSpace(/cigarillo::cigar_extent_along_ref(/g' resources/DuplexDiscovereR/R/utils_preproc.R
        sed -i 's/@importFrom GenomicAlignments cigarWidthAlongReferenceSpace/@importFrom cigarillo cigar_extent_along_ref/' resources/DuplexDiscovereR/R/DuplexDiscovereR-package.R
        R CMD INSTALL resources/DuplexDiscovereR >> {log} 2>&1
        """

rule run_duplexdiscoverer:
    input:
        chim = rules.filter_snoRNA_junctions.output.sno_junc,
        sj = "results/star/{sample}/{sample}_SJ.out.tab",
        gene_counts = "results/star/{sample}/{sample}_ReadsPerGene.out.tab",
        gtf = config["genome_gtf"],
        installed = rules.install_duplexdiscoverer.output
    output:
        dg = "results/duplexdiscoverer/{sample}/{sample}_dgs.tsv",
        stats = "results/duplexdiscoverer/{sample}/{sample}_chimeric_stats.tsv",
        rds = "results/duplexdiscoverer/{sample}/{sample}_dgs.rds"
    log:
        "results/logs/duplexdiscoverer/{sample}.log"
    params:
        lib = "SE",
        collapse_n_inter = config["collapse_n_inter"],
        gap_collapse_similar = config["gap_collapse_similar"],
        compute_p_values = config["compute_p_values"],
        min_arm_len = lambda wc: 15 if (wc.sample in paris_samples or wc.sample in karr_samples or wc.sample in ricseq_samples) else 5,
        trim_alignments = config["trim_alignments"],
        trim_length = config["trim_length"]
    threads:
        1
    conda:
        "../envs/r.yaml"
    message:
        "Run DuplexDiscovereR for {wildcards.sample}."
    script:
        "../scripts/duplexdiscoverer.R"

###############################################################
# IntaRNA base-pairing score per duplex group
###############################################################

rule faidx_genome:
    input:
        fasta = config["genome_fasta"]
    output:
        fai = "resources/genome_fasta.fai"
    log:
        "results/logs/intarna/faidx_genome.log"
    conda:
        "../envs/intarna.yaml"
    message:
        "Index the genome FASTA into {output.fai}."
    shell:
        """
        python -I -c 'import sys; from pyfaidx import Faidx; Faidx(sys.argv[1], indexname=sys.argv[2])' \
            {input.fasta} {output.fai} 2> {log}
        """

rule run_intarna:
    input:
        dg = "results/duplexdiscoverer/{sample}/{sample}_dgs.tsv",
        fasta = config["genome_fasta"],
        fai = rules.faidx_genome.output.fai,
        snorna_list = config["snorna_bed"]
    output:
        tsv = "results/intarna/{sample}/{sample}_intarna.tsv"
    log:
        "results/logs/intarna/{sample}.log"
    params:
        partner = config["partner_biotypes"],
        no_seed = config.get("intarna_no_seed", False),
        out_max_e = config.get("intarna_out_max_e", 0),
    threads:
        4
    conda:
        "../envs/intarna.yaml"
    message:
        "Score duplex group hybridization with IntaRNA for {wildcards.sample}."
    script:
        "../scripts/run_intarna.py"

rule aggregate_interactions:
    input:
        rds = expand("results/duplexdiscoverer/{sample}/{sample}_dgs.rds", sample=samples.index),
        snorna_list = config["snorna_bed"],
        intarna = expand(rules.run_intarna.output.tsv, sample=samples.index),
        installed = rules.install_duplexdiscoverer.output
    output:
        merged       = "results/interactions/snoRNA_interactions_merged.tsv",
        filtered     = "results/interactions/snoRNA_interactions_filtered.tsv",
        superset_rds = "results/interactions/superset_gi.rds"
    params:
        samples   = list(samples.index),
        protocols = list(samples["protocol"]),
        cell_types = list(samples["cell_type"].fillna("NA")) if "cell_type" in samples.columns else ["NA"] * len(samples),
        min_reads   = config.get("filter_min_reads", 5),
        partner     = config["partner_biotypes"],
        proximity_samples = list(proximity_samples),
        intarna_min_bp = config.get("intarna_min_bp", 0),
        merge_min_frac = config.get("merge_min_frac", 0.5)
    log:
        "results/logs/interactions/aggregate_interactions.log"
    conda:
        "../envs/r.yaml"
    message:
        "Merge snoRNA - partner interactions across samples and protocols."
    script:
        "../scripts/aggregate_interactions.R"
