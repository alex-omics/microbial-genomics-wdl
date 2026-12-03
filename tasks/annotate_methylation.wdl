version 1.0

task annotate_methylation {

    input {
        File     bedmethyl
        String   sample_name
        File     reference_gff
        File     reference_fai
        Int      flank_upstream    = 300
        Boolean  trim_to_intergenic = true
        Int      min_coverage      = 10
        Float    min_percent       = 50.0
        Int      min_mod_reads     = 3
        String   feature_type      = "CDS"
        Int      cpu               = 2
        Int      mem_gb            = 8
        Int      disk_gb           = 50
        String   docker            = "staphb/bedtools:2.31.1@sha256:52d4a9359d3adaa6ac8f8ebbdc5596bae791a738974e9a85f72892486a43336e"
    }

    parameter_meta {
        bedmethyl:          "bedMethyl from modkit_pileup, in the reference's coordinate space"
        sample_name:        "Some identifier for naming outputs"
        reference_gff:      "Annotation of the SAME assembly the bedMethyl was called against — normally this isolate's own Bakta GFF3. Its locus tags are what the pangenome later maps onto shared ortholog groups."
        reference_fai:      "samtools faidx index of that assembly, used to build the genome file bedtools flank requires"
        flank_upstream:     "Bases upstream of each feature to treat as putative promoter/regulatory region (default = 300)"
        trim_to_intergenic: "Subtract annotated feature bodies from the upstream windows. Bacterial genomes are operonic and densely packed, so a fixed upstream window routinely lands inside the neighbouring gene (default = true)"
        min_coverage:       "Minimum Nvalid_cov for a site to be carried into the annotated table (default = 10)"
        min_percent:        "Minimum percent-modified for a site to be carried into the annotated table. modkit reports every evaluated A and C, so a percent floor is essential; without one, site counts track gene length. The value is a starting point: restriction-modification methylation is typically near 100%, so a lower cut also keeps partially methylated sites. Re-thresholding reruns only this task and the ortholog join (default = 50.0)"
        min_mod_reads:      "Minimum number of reads carrying the modification (bedMethyl Nmod, column 12). Percent and coverage interact: at 10x, 20% is two reads and indistinguishable from noise, while at 100x it is twenty. An absolute count lets min_percent be lowered without admitting thinly supported calls (default = 3)"
        feature_type:       "GFF feature type to annotate against (default = CDS)"
        cpu:                "Number of CPUs delegated to task (default = 2)"
        mem_gb:             "Amount of memory in GB delegated to task (default = 8)"
        disk_gb:            "Amount of disk space in GB delegated to task (default = 50)"
        docker:             "Container image"
    }

    command <<<
        set -euo pipefail

        # bedtools flank needs chrom sizes; the .fai already has them.
        cut -f1,2 ~{reference_fai} > genome.txt

        # GFF is 1-based inclusive, BED is 0-based half-open. Converting here
        # explicitly (start-1, end unchanged) rather than leaning on bedtools'
        # extension sniffing means the coordinate shift is visible and auditable
        # instead of being a silent one-base error in every downstream motif.
        #
        # locus_tag is pulled preferentially because it is the stable join key
        # to expression and abundance data; gene and product ride along for
        # readability.
        awk -F'\t' -v ftype="~{feature_type}" 'BEGIN {OFS="\t"}
            /^#/ {next}
            $3==ftype {
                lt="NA"; gn="NA"; pr="NA"
                n=split($9, kv, ";")
                for (i=1; i<=n; i++) {
                    if (kv[i] ~ /^locus_tag=/) { lt=substr(kv[i], 11) }
                    else if (kv[i] ~ /^gene=/)  { gn=substr(kv[i], 6)  }
                    else if (kv[i] ~ /^product=/) { pr=substr(kv[i], 9) }
                }
                gsub(/\t/, " ", pr)
                print $1, $4-1, $5, lt, gn, $7, pr
            }' ~{reference_gff} | sort -k1,1 -k2,2n > features.bed

        if [ ! -s features.bed ]; then
            echo "ERROR: no ~{feature_type} features parsed from ~{reference_gff}." >&2
            echo "       Check the feature type and that this is a GFF3." >&2
            exit 1
        fi
        echo "Parsed $(wc -l < features.bed) ~{feature_type} features"

        # Three floors, applied before annotating. bedMethyl column 10 is
        # Nvalid_cov, 11 is percent modified, 12 is Nmod (reads carrying the
        # modification).
        #
        # Coverage alone is not enough: modkit emits a row for every evaluated A
        # and C in the genome, so a coverage-only filter keeps millions of ~0%
        # positions and any downstream count of "sites" degenerates into gene
        # length.
        #
        # Percent alone is not enough either, because percent and depth
        # interact. Nmod is the absolute-support floor that decouples them, so
        # min_percent can be lowered to chase partially-methylated sites without
        # the table filling with two-read calls.
        awk -F'\t' -v mincov=~{min_coverage} -v minpct=~{min_percent} -v minmod=~{min_mod_reads} \
            'BEGIN {OFS="\t"} $10>=mincov && $11>=minpct && $12>=minmod' ~{bedmethyl} \
            | sort -k1,1 -k2,2n > sites.bed

        echo "Retained $(wc -l < sites.bed) sites at >=~{min_coverage}x, >=~{min_percent}% modified, >=~{min_mod_reads} modified reads"

        # Contig-name mismatch between the pileup and the annotation is the
        # classic silent failure: intersect returns zero rows and looks exactly
        # like "no methylation here". It has to be checked against the RAW
        # bedMethyl and the assembly index, never against the filtered sites:
        # sites.bed is empty whenever no site clears the thresholds, which is
        # indistinguishable from a naming mismatch and produced a misleading
        # "no contig names shared" error for a sample that simply had no sites.
        # (awk 'NR<=3' rather than head: head can SIGPIPE the producer, which
        # kills the script under pipefail.)
        awk -F'\t' '!seen[$1]++ {print $1}' ~{bedmethyl} | LC_ALL=C sort > pileup.contigs
        cut -f1 genome.txt                 | LC_ALL=C sort > assembly.contigs
        cut -f1 features.bed               | LC_ALL=C sort -u > feature.contigs

        if [ ! -s pileup.contigs ]; then
            echo "ERROR: the bedMethyl has no rows at all, so nothing was evaluated." >&2
            echo "  This is an upstream problem (no mapped reads, or modkit emitted nothing)," >&2
            echo "  not a lack of methylation. Check this isolate's align_modbam flagstat/" >&2
            echo "  stdout and its modkit_pileup log." >&2
            exit 1
        fi
        # comm has to collate the way the sorts above did.
        BAD_PILEUP=$(LC_ALL=C comm -23 pileup.contigs assembly.contigs | awk 'NR<=3' | tr '\n' ' ')
        if [ -n "${BAD_PILEUP}" ]; then
            echo "ERROR: bedMethyl contig names absent from the assembly index: ${BAD_PILEUP}" >&2
            echo "  assembly: $(awk 'NR<=3' assembly.contigs | tr '\n' ' ')" >&2
            exit 1
        fi
        BAD_FEATURES=$(LC_ALL=C comm -23 feature.contigs assembly.contigs | awk 'NR<=3' | tr '\n' ' ')
        if [ -n "${BAD_FEATURES}" ]; then
            echo "ERROR: annotation contig names absent from the assembly index: ${BAD_FEATURES}" >&2
            echo "  assembly: $(awk 'NR<=3' assembly.contigs | tr '\n' ' ')" >&2
            exit 1
        fi

        # Reaching here, names are consistent, so an empty sites.bed means what
        # it says: no row cleared the thresholds. Whether that says anything
        # about the isolate depends on there having been depth to judge from,
        # so the two cases are worded differently.
        if [ ! -s sites.bed ]; then
            COVERED=$(awk -F'\t' -v mincov=~{min_coverage} '$10>=mincov {n++} END {print n+0}' ~{bedmethyl})
            echo "WARNING: $(wc -l < ~{bedmethyl}) bedMethyl rows, ${COVERED} at >=~{min_coverage}x, none at >=~{min_coverage}x, >=~{min_percent}% modified, >=~{min_mod_reads} modified reads. Writing an empty annotated table." >&2
            if [ "${COVERED}" -eq 0 ]; then
                echo "WARNING: no row reaches ~{min_coverage}x, so this is NOT evidence that methylation is absent. Check this isolate's depth." >&2
            fi
        fi

        # --- Sites inside feature bodies -------------------------------------
        #
        # Deliberately NOT using -s. Methylation is strand-specific and many
        # bacterial RM motifs are palindromic, methylated on both strands; a
        # site on the minus strand inside a plus-strand gene is still relevant
        # to that gene. Both strands are kept and the distinction is preserved
        # in the output columns for filtering later.
        # Column map after -wa -wb: bedMethyl is 18 columns and features.bed is
        # 7, so the feature fields land at 19-25 (22=locus_tag, 23=gene,
        # 24=strand, 25=product), checked against bedtools 2.31.1 output.
        # region_length ($21-$20) is carried so site counts can be normalised
        # into a density. Without it a long gene looks more methylated than a
        # short one purely by having more positions to be methylated at.
        bedtools intersect -a sites.bed -b features.bed -wa -wb \
            | awk -F'\t' 'BEGIN {OFS="\t"} {
                print $1, $2, $3, $6, $4, $10, $11, $22, $23, $24, ($21-$20), $25, "genic"
              }' > genic.tsv || true

        # --- Sites in upstream / putative promoter regions --------------------
        bedtools flank -i features.bed -g genome.txt -l ~{flank_upstream} -r 0 -s \
            | sort -k1,1 -k2,2n > upstream_raw.bed

        ~{if trim_to_intergenic
            then "bedtools subtract -a upstream_raw.bed -b features.bed | sort -k1,1 -k2,2n > upstream.bed"
            else "cp upstream_raw.bed upstream.bed"}

        if [ -s upstream.bed ]; then
            bedtools intersect -a sites.bed -b upstream.bed -wa -wb \
                | awk -F'\t' 'BEGIN {OFS="\t"} {
                    print $1, $2, $3, $6, $4, $10, $11, $22, $23, $24, ($21-$20), $25, "upstream"
                  }' > upstream_sites.tsv || true
        else
            : > upstream_sites.tsv
        fi

        {
            printf "sample\tchrom\tstart\tend\tsite_strand\tmod_code\tn_valid_cov\tpercent_modified\tlocus_tag\tgene\tfeature_strand\tregion_length\tproduct\tregion\n"
            cat genic.tsv upstream_sites.tsv \
                | sort -k1,1 -k2,2n \
                | awk -F'\t' -v s="~{sample_name}" 'BEGIN {OFS="\t"} {print s, $0}'
        } > ~{sample_name}_methylation_annotated.tsv

        awk 'NR>1' ~{sample_name}_methylation_annotated.tsv | wc -l > N_ANNOTATED
        awk -F'\t' 'NR>1 && $14=="genic"    {n++} END {print n+0}' ~{sample_name}_methylation_annotated.tsv > N_GENIC
        awk -F'\t' 'NR>1 && $14=="upstream" {n++} END {print n+0}' ~{sample_name}_methylation_annotated.tsv > N_UPSTREAM

        # Distinct loci carrying at least one methylation call, which is the
        # count that actually maps onto a gene list for multi-omics joining.
        awk -F'\t' 'NR>1 && $9!="NA" {seen[$9]=1} END {print length(seen)}' \
            ~{sample_name}_methylation_annotated.tsv > N_LOCI
    >>>

    output {
        File    annotated_tsv   = "~{sample_name}_methylation_annotated.tsv"
        File    features_bed    = "features.bed"
        File    upstream_bed    = "upstream.bed"
        Int     n_annotated     = read_int("N_ANNOTATED")
        Int     n_genic         = read_int("N_GENIC")
        Int     n_upstream      = read_int("N_UPSTREAM")
        Int     n_loci_with_methylation = read_int("N_LOCI")
    }

    runtime {
        docker:         docker
        memory:         "~{mem_gb} GB"
        cpu:            cpu
        disks:          "local-disk ~{disk_gb} SSD"
        preemptible:    1
        # A deterministic filter and join: a failure repeats identically.
        # Preemption is covered by preemptible above.
        maxRetries:     0
    }
}
