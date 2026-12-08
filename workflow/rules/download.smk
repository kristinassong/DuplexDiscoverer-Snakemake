###############################################################
# Download FASTQ files
###############################################################

rule wget_fq:
    input:
        config["sra_ids"]
    output:
        "resources/data/download_status.txt"
    threads: 4
    message:
        "Downloading FASTQ files."
    shell:
        """
        mkdir -p resources/data
        echo 'Downloading fastq files...' > {output}.tmp
        export STATUS={output}.tmp
        awk -F'\\t' 'NF>=2 {{print $1"\\t"$2}}' {input} | \
        xargs -P {threads} -L 1 bash -c '
            protocol="$0"; url="$1"
            srr=$(basename "$url" .fastq.gz)
            outfile="resources/data/${{protocol}}_${{srr}}.fastq.gz"
            if wget -q -c --tries=5 --timeout=60 -O "$outfile" "$url"; then
                echo "Done: $outfile" >> "$STATUS"
            else
                echo "FAILED: $outfile" >> "$STATUS"
            fi
        '
        if grep -q '^FAILED' {output}.tmp; then
            echo 'Some downloads failed; see {output}.tmp' >&2
            exit 1
        fi
        echo 'Download complete.' >> {output}.tmp
        mv {output}.tmp {output}
        """