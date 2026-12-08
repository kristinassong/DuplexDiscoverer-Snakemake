###############################################################
# Map reads to the genome
###############################################################

def get_star_input(wildcards):
    """Route correct fastp output to STAR — all samples enter as SE."""
    if wildcards.sample in pe_samples:
        return "results/fastp/{sample}_merged.fastq.gz".format(sample=wildcards.sample)
    else:
        return "results/fastp/{sample}.fastq.gz".format(sample=wildcards.sample)

rule STAR_index:
    input:
        fasta = config["genome_fasta"],
        rdna = config["rdna_fasta"],
        gtf = config["genome_gtf"]
    output:
        genome = "results/star/genome/Genome"
    params:
        outdir = "results/star/genome",
        overhang = config.get("sjdb_overhang", 149)
    conda:
        "../envs/star.yaml"
    threads:
        8
    log:
        "results/logs/star/index.log"
    message:
        "Build STAR genome index (genome + rDNA unit)."
    shell:
        """
        STAR \
            --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {params.outdir} \
            --genomeFastaFiles {input.fasta} {input.rdna} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.overhang} \
            2> {log}
        """

rule STAR_align_PARIS2_snoKARRseq_SPLASH_LIGRseq:
    input:
        fq = get_star_input,
        idx = rules.STAR_index.output.genome
    output:
        bam = temp("results/star/{sample}/{sample}_Aligned.out.bam"),
        chim_junc = "results/star/{sample}/{sample}_Chimeric.out.junction",
        log_final = "results/star/{sample}/{sample}_Log.final.out",
        gene_counts = "results/star/{sample}/{sample}_ReadsPerGene.out.tab",
        sj = "results/star/{sample}/{sample}_SJ.out.tab"
    params:
        output_prefix = "results/star/{sample}/{sample}_",
        genomedir = "results/star/genome"
    conda:
        "../envs/star.yaml"
    threads:
        8
    log:
        "results/logs/star/{sample}.log"
    wildcard_constraints:
        sample="|".join(paris2_samples.tolist() + snokarr_samples.tolist()
                    + splash_samples.tolist() + ligrseq_samples.tolist())
            if len(paris2_samples) + len(snokarr_samples) + len(splash_samples) + len(ligrseq_samples) > 0 else "NOMATCH"
    message:
        "Align {wildcards.sample} reads to the reference genome using STAR."
    shell:
        """
        STAR \
            --runMode alignReads \
            --runThreadN {threads} \
            --genomeDir {params.genomedir} \
            --readFilesIn {input.fq} \
            --readFilesCommand zcat \
            --outFileNamePrefix {params.output_prefix} \
            --outSAMtype BAM Unsorted \
            --outSAMattributes All \
            --outReadsUnmapped Fastx \
            --genomeLoad NoSharedMemory \
            --outFilterMultimapNmax 100 \
            --outFilterScoreMinOverLread 0 \
            --outFilterMatchNminOverLread 0 \
            --outSJfilterReads All \
            --alignIntronMin 1 \
            --alignIntronMax 10 \
            --scoreGapNoncan 0 \
            --scoreGapGCAG 0 \
            --scoreGapATAC 0 \
            --scoreGenomicLengthLog2scale -1 \
            --chimOutType Junctions \
            --chimSegmentMin 5 \
            --chimJunctionOverhangMin 5 \
            --chimOutJunctionFormat 1 \
            --chimScoreJunctionNonGTAG 0 \
            --chimScoreDropMax 80 \
            --chimMultimapNmax 200 \
            --chimMainSegmentMultNmax 200 \
            --chimFilter banGenomicN \
            --limitOutSJcollapsed 10000000 \
            --limitIObufferSize 1500000000 1500000000 \
            --quantMode GeneCounts \
            2> {log}
        """

rule STAR_align_PARIS_KARRseq:
    input:
        fq = get_star_input,
        idx = rules.STAR_index.output.genome
    output:
        bam = temp("results/star/{sample}/{sample}_Aligned.out.bam"),
        chim_junc = "results/star/{sample}/{sample}_Chimeric.out.junction",
        log_final = "results/star/{sample}/{sample}_Log.final.out",
        gene_counts = "results/star/{sample}/{sample}_ReadsPerGene.out.tab",
        sj = "results/star/{sample}/{sample}_SJ.out.tab"
    params:
        output_prefix = "results/star/{sample}/{sample}_",
        genomedir = "results/star/genome"
    conda:
        "../envs/star.yaml"
    threads:
        8
    log:
        "results/logs/star/{sample}.log"
    wildcard_constraints:
        sample="|".join(paris_samples.tolist() + karr_samples.tolist()) \
            if len(paris_samples) + len(karr_samples) > 0 else "NOMATCH"
    message:
        "Align {wildcards.sample} reads to the reference genome using STAR."
    shell:
        """
        STAR \
            --runMode alignReads \
            --runThreadN {threads} \
            --genomeDir {params.genomedir} \
            --readFilesIn {input.fq} \
            --readFilesCommand zcat \
            --outFileNamePrefix {params.output_prefix} \
            --outSAMtype BAM Unsorted \
            --outSAMattributes All \
            --outReadsUnmapped Fastx \
            --genomeLoad NoSharedMemory \
            --outFilterMultimapNmax 100 \
            --outFilterScoreMinOverLread 0 \
            --outFilterMatchNminOverLread 0 \
            --outSJfilterReads All \
            --alignIntronMin 1 \
            --alignIntronMax 10 \
            --scoreGapNoncan -4 \
            --scoreGapGCAG -4 \
            --scoreGapATAC -4 \
            --scoreGenomicLengthLog2scale -0.25 \
            --chimOutType Junctions \
            --chimSegmentMin 15 \
            --chimJunctionOverhangMin 15 \
            --chimOutJunctionFormat 1 \
            --chimScoreJunctionNonGTAG -1 \
            --chimScoreDropMax 20 \
            --chimMultimapNmax 200 \
            --chimMainSegmentMultNmax 200 \
            --chimFilter banGenomicN \
            --limitOutSJcollapsed 10000000 \
            --limitIObufferSize 1500000000 1500000000 \
            --quantMode GeneCounts \
            2> {log}
        """

rule STAR_align_RICseq:
    input:
        fq = get_star_input,
        idx = rules.STAR_index.output.genome
    output:
        bam = temp("results/star/{sample}/{sample}_Aligned.out.bam"),
        chim_junc = "results/star/{sample}/{sample}_Chimeric.out.junction",
        log_final = "results/star/{sample}/{sample}_Log.final.out",
        gene_counts = "results/star/{sample}/{sample}_ReadsPerGene.out.tab",
        sj = "results/star/{sample}/{sample}_SJ.out.tab"
    params:
        output_prefix = "results/star/{sample}/{sample}_",
        genomedir = "results/star/genome"
    conda:
        "../envs/star.yaml"
    threads:
        8
    log:
        "results/logs/star/{sample}.log"
    wildcard_constraints:
        sample="|".join(ricseq_samples.tolist()) if len(ricseq_samples) > 0 else "NOMATCH"
    message:
        "Align {wildcards.sample} reads to the reference genome using STAR."
    shell:
        """
        STAR \
            --runMode alignReads \
            --runThreadN {threads} \
            --genomeDir {params.genomedir} \
            --readFilesIn {input.fq} \
            --readFilesCommand zcat \
            --outFileNamePrefix {params.output_prefix} \
            --outSAMtype BAM Unsorted \
            --outSAMattributes All \
            --outReadsUnmapped Fastx \
            --genomeLoad NoSharedMemory \
            --outFilterMultimapNmax 100 \
            --outFilterScoreMinOverLread 0 \
            --outFilterMatchNminOverLread 0 \
            --outSJfilterReads All \
            --alignIntronMin 1 \
            --alignIntronMax 10 \
            --scoreGapNoncan -4 \
            --scoreGapGCAG -4 \
            --scoreGapATAC -4 \
            --scoreGenomicLengthLog2scale -0.25 \
            --chimOutType Junctions \
            --chimSegmentMin 15 \
            --chimJunctionOverhangMin 15 \
            --alignSJoverhangMin 15 \
            --alignSJDBoverhangMin 10 \
            --alignSJstitchMismatchNmax 5 -1 5 5 \
            --chimOutJunctionFormat 1 \
            --chimScoreJunctionNonGTAG -1 \
            --chimScoreDropMax 20 \
            --chimMultimapNmax 200 \
            --chimMainSegmentMultNmax 200 \
            --chimFilter banGenomicN \
            --limitOutSJcollapsed 10000000 \
            --limitIObufferSize 1500000000 1500000000 \
            --quantMode GeneCounts \
            2> {log}
        """

rule flip_strands:
    input:
        chim_junc = "results/star/{sample}/{sample}_Chimeric.out.junction"
    output:
        flipped = "results/star/{sample}/{sample}_Chimeric.flipped.junction"
    wildcard_constraints:
        sample = "|".join(sorted(REVERSE_STRANDED)) if len(REVERSE_STRANDED) > 0 else "NOMATCH"
    log:
        "results/logs/star/{sample}_flip_strands.log"
    message:
        "Flip donor and acceptor strands for {wildcards.sample} (reverse-stranded library)."
    shell:
        """
        awk 'BEGIN{{ FS = OFS = "\\t" }}
             $2 !~ /^[0-9]+$/ {{ print; next }}
             {{ $3 = ($3 == "+" ? "-" : "+"); $6 = ($6 == "+" ? "-" : "+"); print }}
        ' {input.chim_junc} > {output.flipped} 2> {log}
        """

def get_chim_junc(wildcards):
    tmpl = ("results/star/{s}/{s}_Chimeric.flipped.junction"
            if wildcards.sample in REVERSE_STRANDED
            else "results/star/{s}/{s}_Chimeric.out.junction")
    return tmpl.format(s=wildcards.sample)

rule pad_snoRNA_bed:
    input:
        bed = config["snorna_bed"]
    output:
        bed = "resources/snoRNA_padded.bed"
    params:
        pad = config.get("snorna_pad", 25)
    log:
        "results/logs/star/pad_snoRNA_bed.log"
    message:
        "Pad the input snoRNA BED by {params.pad} nt on each side for junction prefiltering."
    shell:
        """
        {{
        awk -F'\\t' -v pad={params.pad} 'BEGIN{{ OFS = "\\t" }}
            /^(#|track|browser)/ {{ next }}
            NF >= 3 {{
                s = $2 - pad; if (s < 0) s = 0;
                $2 = s; $3 = $3 + pad;
                print
            }}' {input.bed} \
            | sort -k1,1 -k2,2n > {output.bed}
        }} 2> {log}
        """

rule rdna_mask:
    input:
        genome = config["genome_fasta"],
        rdna   = config["rdna_fasta"]
    output:
        bed = "resources/rDNA_mask.bed"
    params:
        region     = config.get("rdna_mask_region", "1-13332"),
        exclude    = config.get("rdna_mask_exclude", "6081-6189"),
        min_len    = config.get("rdna_mask_min_len", 50),
        min_pident = config.get("rdna_mask_min_pident", 90)
    envmodules:
        "StdEnv/2023", "gcc/12.3", "blast+/2.15.0", "bedtools/2.31.0"
    threads: 4
    log:
        "results/logs/star/rdna_mask.log"
    message:
        "Build the rDNA mask: 45S region of the rDNA unit plus its rRNA-like copies in the genome."
    shell:
        """
        {{
        set -euo pipefail
        tmp=$(mktemp -d -p ${{SLURM_TMPDIR:-/tmp}})
        makeblastdb -in {input.genome} -dbtype nucl -parse_seqids -out $tmp/genome > /dev/null
        blastn -task megablast -query {input.rdna} -query_loc {params.region} -db $tmp/genome \
            -perc_identity {params.min_pident} -evalue 1e-10 -max_target_seqs 5000 \
            -num_threads {threads} -outfmt "6 sseqid sstart send qstart qend pident length" \
            > $tmp/hits.tsv
        echo "BLAST hits: $(wc -l < $tmp/hits.tsv)"

        # hits -> BED6 on the rRNA-sense strand; drop short hits and hits mostly in the excluded repeat
        {{
        awk -v ex={params.exclude} -v ml={params.min_len} 'BEGIN{{ OFS = "\\t"; split(ex, e, "-") }}
            $7 < ml {{ next }}
            {{ n = split($1, f, "|"); if (n > 1) $1 = f[2] }}  # gb|KI270733.1| -> KI270733.1
            {{ ov = ($5 < e[2] ? $5 : e[2]) - ($4 > e[1] ? $4 : e[1]) + 1
               if (ov > ($5 - $4 + 1) / 2) next }}
            $2 <= $3 {{ print $1, $2 - 1, $3, "rRNA_like", 0, "+"; next }}
                     {{ print $1, $3 - 1, $2, "rRNA_like", 0, "-" }}
        ' $tmp/hits.tsv
        # the 45S region of the rDNA contig itself (KY962518.1 is 45S-sense)
        echo {params.region} | awk -F- 'BEGIN{{ OFS = "\\t" }} {{ print "rDNA", $1 - 1, $2, "rDNA_45S", 0, "+" }}'
        }} | sort -k1,1 -k2,2n \
           | bedtools merge -s -c 4,5,6 -o distinct,max,distinct -i stdin > {output.bed}

        echo "mask: $(wc -l < {output.bed}) intervals, $(awk '{{ s += $3 - $2 }} END {{ print s }}' {output.bed}) nt"
        cut -f1 {output.bed} | sort | uniq -c | sort -k1,1nr | head -30
        rm -rf $tmp
        }} > {log} 2>&1
        """

rule filter_snoRNA_junctions:
    input:
        chim_junc = get_chim_junc,
        sno_bed   = rules.pad_snoRNA_bed.output.bed,
        rdna_mask = rules.rdna_mask.output.bed
    output:
        sno_junc = "results/star/{sample}/{sample}_Chimeric.sno.junction",
        # snoRNA chimeras whose best placement is on the rDNA mask; not used downstream
        rrna_junc = "results/star/{sample}/{sample}_Chimeric.rRNA.junction",
        read_placements  = "results/star/{sample}/{sample}_read_placements.tsv"
    params:
        keep     = "results/star/{sample}/{sample}.tmp.keep",
        filtered = "results/star/{sample}/{sample}.tmp.filtered",
        rrna     = "results/star/{sample}/{sample}.tmp.rrna_reads",
        mask_frac = config.get("rdna_mask_min_frac", 0.5)
    conda:
        "../envs/bedtools.yaml"
    log:
        "results/logs/star/{sample}_filter_snoRNA_junctions.log"
    message:
        "Keep chimeras with a breakpoint on a snoRNA, then retain the best-scoring placements per read for {wildcards.sample}."
    shell:
        """
        {{
        awk 'BEGIN{{ OFS = "\\t" }} $2 ~ /^[0-9]+$/ {{
            print $1, ($2 > 0 ? $2 - 1 : 0), $2, NR
            print $4, ($5 > 0 ? $5 - 1 : 0), $5, NR
        }}' {input.chim_junc} \
            | bedtools intersect -c -a stdin -b {input.sno_bed} \
            | awk '
                NR % 2 == 1 {{ id = $4; aS = $5; next }}
                aS > 0 || $5 > 0 {{ print id }}
            ' > {params.keep}
        echo "chimeric lines kept (snoRNA - any): $(wc -l < {params.keep})"

        awk -v kf={params.keep} '
            FILENAME == kf {{ k[$1] = 1; next }}
            /^#/ {{ next }}
            $2 !~ /^[0-9]+$/ {{ print; next }}
            (FNR in k)
        ' {params.keep} {input.chim_junc} > {params.filtered}

        awk '$2 ~ /^[0-9]+$/ {{ print $10 "\\t" $15 }}' {params.filtered} \
            | sort -u > {output.read_placements}

        # reads whose best-scoring placement has an arm on the rDNA mask (45S on
        # the rDNA contig, or an rRNA-like genomic copy; same strand, >= mask_frac
        # of the arm) are rRNA chimeras: drop all of that read's placements
        awk 'BEGIN{{ FS = OFS = "\\t" }}
             function span(c,   l) {{
                 l = 0
                 while (match(c, /[0-9]+[MDN=X]/)) {{ l += substr(c, RSTART, RLENGTH - 1); c = substr(c, RSTART + RLENGTH) }}
                 return l
             }}
             $2 ~ /^[0-9]+$/ && $18 == $19 {{
                 a = span($12); b = span($14)
                 if (a > 0) print $1, $11 - 1, $11 - 1 + a, $10, 0, $3
                 if (b > 0) print $4, $13 - 1, $13 - 1 + b, $10, 0, $6
             }}
        ' {params.filtered} \\
            | bedtools intersect -u -s -f {params.mask_frac} -a stdin -b {input.rdna_mask} \\
            | cut -f4 | sort -u > {params.rrna}
        echo "reads dropped (best placement on the rDNA mask): $(wc -l < {params.rrna})"

        : > {output.rrna_junc}
        # snoRNA chimeras for DuplexDiscovereR -> sno_junc; the dropped rRNA
        # reads' best placements (rDNA or standard chromosomes) -> rrna_junc,
        # same format, kept for later snoRNA - rRNA analysis (not used downstream)
        awk -v rf={params.rrna} -v rout={output.rrna_junc} 'BEGIN{{ FS = OFS = "\\t" }}
             FILENAME == rf {{ r[$1] = 1; next }}
             $2 !~ /^[0-9]+$/ {{ print; print > rout; next }}
             $18 != $19 {{ next }}
             $10 in r {{
                 if ($1 ~ /^([1-9]|1[0-9]|2[0-2]|X|Y|MT|rDNA)$/ && $4 ~ /^([1-9]|1[0-9]|2[0-2]|X|Y|MT|rDNA)$/) {{
                     m[$10]++; $10 = $10 "_" m[$10]; $15 = 1; print > rout
                 }}
                 next
             }}
             $1 !~ /^([1-9]|1[0-9]|2[0-2]|X|Y|MT)$/ {{ next }}
             $4 !~ /^([1-9]|1[0-9]|2[0-2]|X|Y|MT)$/ {{ next }}
             {{ n[$10]++; $10 = $10 "_" n[$10]; $15 = 1; print }}
        ' {params.rrna} {params.filtered} > {output.sno_junc}

        # check: no rRNA read and no rDNA arm in the DuplexDiscovereR input
        awk -v rf={params.rrna} 'BEGIN{{ FS = "\\t" }}
             FILENAME == rf {{ r[$1] = 1; next }}
             $2 !~ /^[0-9]+$/ {{ next }}
             {{ id = $10; sub(/_[0-9]+$/, "", id) }}
             $1 == "rDNA" || $4 == "rDNA" || id in r {{ bad++ }}
             END {{ if (bad) {{ print "ERROR: " bad " rRNA lines in sno_junc"; exit 1 }} }}
        ' {params.rrna} {output.sno_junc}
        echo "sno_junc (DuplexDiscovereR input): $(grep -vc '^chr_donorA' {output.sno_junc}) lines, no rRNA reads"
        echo "rrna_junc (snoRNA - rRNA, not used downstream): $(grep -vc '^chr_donorA' {output.rrna_junc}) lines"
        }} > {log} 2>&1

        rm -f {params.keep} {params.filtered} {params.rrna}
        """

rule multiqc:
    input:
        fastp = expand("results/fastp/{sample}_fastp.json", sample=samples.index),
        star = expand("results/star/{sample}/{sample}_Log.final.out", sample=samples.index)
    output:
        "results/multiqc/multiqc_report.html"
    conda:
        "../envs/multiqc.yaml"
    log:
        "results/logs/multiqc/multiqc.log"
    message:
        "Aggregate QC reports with MultiQC."
    shell:
        """
        multiqc results/fastp/ results/star/ \
            --outdir results/multiqc/ \
            --filename multiqc_report.html \
            --force \
            2> {log}
        """
