#!/usr/bin/env bash
#
# Fixture tests for this repo's workflows.
#
# These run the real WDL tasks and workflows through miniwdl rather than a copy of
# their logic, so the tests cannot drift from what actually executes. Fixtures
# hold planted ground truth, so results are asserted exactly rather than eyeballed.
#
# Sections:
#   - methylation tasks: annotation floors and column layout, ortholog join,
#     REBASE search, motif landscape statistics, and the whole methylation workflow on
#     a synthetic panel with one unmethylated isolate
#   - pyseer_gwas: the annotation join, and the whole workflow end to end against
#     the real pyseer image
#   - rna_seq_counts: sample-to-assembly matching, and the whole workflow on
#     synthetic isolates with planted per-gene counts
#   - classify_kraken2_batched: the whole workflow against a tiny kraken2 database,
#     on BAMs whose reads have planted classifications
#   - call_ospA_type: the whole workflow against the LISTT image, on real ospA windows
#     from two PubMLST genomes and synthetic ospA genes with planted properties,
#     covering every flag (OK, SM, UK, DS, QF)
#   - filter_reads: the whole workflow on eight planted reads, as a modBAM (with and
#     without a qs tag) and as FASTQ: length and quality filters, cropping, tag
#     preservation, and every refusal
#
# Requires: miniwdl, docker, python3. All sections run offline once the images
# are pulled.
# Usage: tests/run_unit_tests.sh

set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FIX="${REPO}/tests/fixtures/methylation"
WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT

PASS=0
FAIL=0

check() {
    local label="$1" expected="$2" actual="$3"
    if [ "${expected}" = "${actual}" ]; then
        printf '  ok    %-52s %s\n' "${label}" "${actual}"
        PASS=$((PASS + 1))
    else
        printf '  FAIL  %-52s expected [%s] got [%s]\n' "${label}" "${expected}" "${actual}"
        FAIL=$((FAIL + 1))
    fi
}

command -v miniwdl >/dev/null || { echo "miniwdl not found"; exit 1; }
docker info >/dev/null 2>&1  || { echo "docker not running";  exit 1; }

# --------------------------------------------------------------------------
echo "annotate_methylation"
# Fixture exercises every filter: one clean site, one below the percent floor,
# one below the coverage floor, one at 15% with strong read support (below the
# default percent floor but recoverable by lowering it), one 4mC site, and one
# site in an upstream window.
miniwdl run "${REPO}/tasks/annotate_methylation.wdl" \
    bedmethyl="${FIX}/pileup.bedmethyl.bed" \
    sample_name=test \
    reference_gff="${FIX}/reference.gff3" \
    reference_fai="${FIX}/reference.fa.fai" \
    --dir "${WORK}/annotate" --verbose > "${WORK}/annotate.log" 2>&1 || {
        echo "  task failed; see ${WORK}/annotate.log"; sed -n '$p' "${WORK}/annotate.log"; exit 1; }

OUT="$(find "${WORK}/annotate" -name 'test_methylation_annotated.tsv' | head -1)"

check "rows kept after all three floors" "3" "$(awk 'NR>1' "${OUT}" | wc -l | tr -d ' ')"
check "genic sites"                      "2" "$(awk -F'\t' 'NR>1 && $14=="genic"    {n++} END{print n+0}' "${OUT}")"
check "upstream sites"                   "1" "$(awk -F'\t' 'NR>1 && $14=="upstream" {n++} END{print n+0}' "${OUT}")"
# The off-by-one regression: these two must not hold coordinates.
check "feature_strand column is a strand" "-" "$(awk -F'\t' 'NR==2{print $11}' "${OUT}")"
check "region_length is gene length"    "500" "$(awk -F'\t' 'NR==2{print $12}' "${OUT}")"
check "product survives its comma"  "L-aspartate oxidase, FAD-binding" \
      "$(awk -F'\t' 'NR>1 && $9=="TEST_00002" && $14=="genic" {print $13; exit}' "${OUT}")"
check "6mA code preserved"               "a" "$(awk -F'\t' 'NR==2{print $6}' "${OUT}")"

# Lowering the percent floor must recover the well-supported 15% site.
miniwdl run "${REPO}/tasks/annotate_methylation.wdl" \
    bedmethyl="${FIX}/pileup.bedmethyl.bed" \
    sample_name=lowthresh \
    reference_gff="${FIX}/reference.gff3" \
    reference_fai="${FIX}/reference.fa.fai" \
    min_percent=10 \
    --dir "${WORK}/lowthresh" > "${WORK}/lowthresh.log" 2>&1 || {
        echo "  task failed; see ${WORK}/lowthresh.log"; exit 1; }
OUT2="$(find "${WORK}/lowthresh" -name 'lowthresh_methylation_annotated.tsv' | head -1)"
check "min_percent=10 recovers partial site" "4" "$(awk 'NR>1' "${OUT2}" | wc -l | tr -d ' ')"

# Zero sites is a result, not an error: rows are evaluated, none pass, and the
# table comes out header-only. (The contig check once ran on the filtered sites,
# so this case failed as "no contig names shared".)
am_run() {   # am_run NAME BEDMETHYL GFF [key=value ...]
    local name="$1" bed="$2" gff="$3"; shift 3
    miniwdl run "${REPO}/tasks/annotate_methylation.wdl" \
        bedmethyl="${bed}" sample_name="${name}" reference_gff="${gff}" \
        reference_fai="${FIX}/reference.fa.fai" "$@" \
        --dir "${WORK}/${name}" --verbose > "${WORK}/${name}.log" 2>&1
}
am_zero() {   # am_zero LABEL NAME key=value
    local label="$1" name="$2"; shift 2
    if am_run "${name}" "${FIX}/pileup.bedmethyl.bed" "${FIX}/reference.gff3" "$@"; then
        local tsv; tsv="$(find "${WORK}/${name}" -path '*/out/*' -name "${name}_methylation_annotated.tsv" | head -1)"
        check "${label}: header-only table" "1/0" \
            "$(wc -l < "${tsv}" | tr -d ' ')/$(awk 'NR>1' "${tsv}" | wc -l | tr -d ' ')"
        check "${label}: counts are zero" "0 0" \
            "$(cat "$(find "${WORK}/${name}" -name N_ANNOTATED | head -1)" | tr -d ' ') $(cat "$(find "${WORK}/${name}" -name N_LOCI | head -1)" | tr -d ' ')"
    else
        check "${label}: task succeeds" "success" "failed"
    fi
}
said() { grep -rqF -- "$2" "${WORK}/$1" "${WORK}/$1.log" && echo yes || echo no; }
am_refuses() {   # am_refuses LABEL NAME BEDMETHYL GFF EXPECTED_TEXT
    if am_run "$2" "$3" "$4"; then
        check "$1" "refused" "succeeded"
    else
        check "$1" "yes" "$(said "$2" "$5")"
    fi
}

am_zero "no site passes" am_zero_site min_percent=101
check "...and the log says why" "yes" "$(said am_zero_site 'none at >=10x')"
am_zero "no site has depth" am_no_depth min_coverage=100000
check "...and is not read as unmethylated" "yes" "$(said am_no_depth 'NOT evidence that methylation is absent')"

: > "${WORK}/empty.bed"
am_refuses "empty bedMethyl is refused" am_empty "${WORK}/empty.bed" "${FIX}/reference.gff3" \
    "no rows at all"
awk 'BEGIN{FS=OFS="\t"} {$1="chrX"; print}' "${FIX}/pileup.bedmethyl.bed" > "${WORK}/renamed.bed"
am_refuses "unknown bedMethyl contig is named" am_bad_bed "${WORK}/renamed.bed" "${FIX}/reference.gff3" \
    "absent from the assembly index: chrX"
sed 's/^NC_TEST/ctg_renamed/' "${FIX}/reference.gff3" > "${WORK}/renamed.gff3"
am_refuses "unknown annotation contig is named" am_bad_gff "${FIX}/pileup.bedmethyl.bed" "${WORK}/renamed.gff3" \
    "annotation contig names absent from the assembly index: ctg_renamed"

# --------------------------------------------------------------------------
echo "methylation_orthologs"
miniwdl run "${REPO}/tasks/methylation_orthologs.wdl" \
    gene_presence_absence="${FIX}/gene_presence_absence.csv" \
    annotated_tables="${FIX}/isoA_methylation_annotated.tsv" \
    annotated_tables="${FIX}/isoB_methylation_annotated.tsv" \
    sample_names=isoA sample_names=isoB \
    --dir "${WORK}/ortho" > "${WORK}/ortho.log" 2>&1 || {
        echo "  task failed; see ${WORK}/ortho.log"; sed -n '$p' "${WORK}/ortho.log"; exit 1; }

MAT="$(find "${WORK}/ortho" -name 'methylation_by_ortholog_matrix.tsv' | head -1)"
LONG="$(find "${WORK}/ortho" -name 'methylation_by_ortholog_long.tsv'   | head -1)"

get() { awk -F'\t' -v g="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==g{print $(h[c])}' "$3"; }

# The distinction the whole matrix rests on: absent gene vs present-unmethylated.
check "absent gene is NA, not 0"    "NA" "$(get group_B isoA "${MAT}")"
check "present but unmethylated is 0" "0" "$(get group_A isoB "${MAT}")"
check "methylated gene counts sites" "2"  "$(get group_A isoA "${MAT}")"
check "quoted comma kept in annotation" "efflux pump, RND family" \
      "$(get group_A annotation "${MAT}")"
check "paralogues collapse into one group" "1" "$(get group_C isoA "${MAT}")"

DENS="$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
        $1=="group_A" && $5=="isoA" {print $(h["genic_sites_per_kb"])}' "${LONG}")"
check "density normalises by length" "2.000" "${DENS}"

# --------------------------------------------------------------------------
echo "rebase_blastp (real BLASTP + regression guard on the evalue bug)"
# evalue is a String, not a Float, on purpose: WDL renders a Float this small
# (1e-25) as the fixed-decimal text "0.000000", which blastp then rejects as
# a non-positive e-value cutoff. This ran cleanly against a live default
# before that fix was in place -- miniwdl check cannot catch it, since it is
# a runtime string-interpolation behaviour, not a syntax error. Only a real
# execution with the actual default value catches a regression here.
REBASE_FIX="${REPO}/tests/fixtures/rebase"
miniwdl run "${REPO}/tasks/rebase_mtase_search.wdl" --task rebase_blastp \
    faa="${REBASE_FIX}/query.faa" \
    sample_name=test \
    rebase_goldset_fasta="${REBASE_FIX}/goldset.faa" \
    --dir "${WORK}/blastp" --verbose > "${WORK}/blastp.log" 2>&1 || {
        echo "  task failed; see ${WORK}/blastp.log"; sed -n '$p' "${WORK}/blastp.log"; exit 1; }
HITS="$(find "${WORK}/blastp" -path '*/out/*' -name '*_blast_hits.tsv' | head -1)"
check "blastp finds the planted 100% identity hit" "ISO1_00010	M.AacDam" \
    "$(cut -f1,2 "${HITS}")"

# --------------------------------------------------------------------------
echo "rebase_mtase_search (join logic)"
# BLASTP hit with a characterised REBASE motif must carry it through; a hit
# whose REBASE entry has no known recognition sequence (Motif="?") must be
# kept as NA rather than silently dropped, since "homology confirmed, motif
# unknown" is still real information about the isolate.
MOTIF_FIX="${REPO}/tests/fixtures/motif_landscape"
# rebase_blastp itself was already exercised above through real docker. This
# section is join.py specifically -- extracted and run directly, the way the
# ortholog join is tested, since the branching (characterised vs. unknown
# motif) is the part actually worth a regression check.
sed -n '/^        cat > join.py/,/^        PY$/p' "${REPO}/tasks/rebase_mtase_search.wdl" | sed '1d;$d' | sed 's/^        //' > "${WORK}/rebase_join.py"
python3 "${WORK}/rebase_join.py" \
    "${MOTIF_FIX}/blast_hits.tsv" "${MOTIF_FIX}/rebase_motif_data.tsv" iso1 "${WORK}/rebase_out.tsv"
check "characterised motif carried through" "GATC" \
    "$(awk -F'\t' '$2=="ISO1_00010"{print $7}' "${WORK}/rebase_out.tsv")"
check "unknown-motif hit kept as NA, not dropped" "NA" \
    "$(awk -F'\t' '$2=="ISO1_00099"{print $7}' "${WORK}/rebase_out.tsv")"
# REBASE entries recognising more than one degenerate sequence for the same
# enzyme (e.g. M.BceSV: "GGCC,GCNGC,CCGG,GGNCC") pack them into one
# comma-joined Motif field. Passing that string through unsplit produced a
# non-IUPAC "motif" that crashed motif_landscape's regex translation on the
# literal comma -- caught only by running the real 14-isolate panel.
check "comma-joined REBASE motif splits into separate rows" "2" \
    "$(awk -F'\t' '$2=="ISO1_00040"' "${WORK}/rebase_out.tsv" | wc -l | tr -d ' ')"
check "each split motif is valid IUPAC, no literal comma" "GCNGC
GGCC" \
    "$(awk -F'\t' '$2=="ISO1_00040"{print $7}' "${WORK}/rebase_out.tsv" | sort)"

# --------------------------------------------------------------------------
echo "build_motif_list"
miniwdl run "${REPO}/tasks/motif_landscape.wdl" --task build_motif_list \
    find_motifs_tsv="${MOTIF_FIX}/find_motifs.tsv" \
    rebase_mtases_tsv="${MOTIF_FIX}/rebase_mtases.tsv" \
    --dir "${WORK}/bml" --verbose > "${WORK}/bml.log" 2>&1 || {
        echo "  task failed; see ${WORK}/bml.log"; exit 1; }
LIST="$(find "${WORK}/bml" -path '*/out/*' -name 'motif_list.tsv' | head -1)"
check "de novo and REBASE agreement dedupes to one row" "1" \
    "$(awk -F'\t' 'NR>1 && $1=="GATC" && $2=="a"' "${LIST}" | wc -l | tr -d ' ')"
check "REBASE-only motif also present" "1" \
    "$(awk -F'\t' 'NR>1 && $1=="CCWGG" && $2=="m"' "${LIST}" | wc -l | tr -d ' ')"
check "row count matches expected dedup" "2" "$(awk 'NR>1' "${LIST}" | wc -l | tr -d ' ')"
# find-motifs' offset (index of the modified base) rides along so motif_landscape
# can score that base alone; a motif known only from REBASE has none.
check "de novo motif carries find-motifs' offset" "1"  "$(awk -F'\t' '$1=="GATC"{print $3}' "${LIST}")"
check "REBASE-only motif has no offset"           "NA" "$(awk -F'\t' '$1=="CCWGG"{print $3}' "${LIST}")"

# The offset is trusted only if it lands on a base that modification can sit on
# (A for 6mA, C for 4mC/5mC). One that does not means modkit's convention is not
# what the scoring was written against, and scoring on it would silently test the
# wrong base, so that motif falls back to window scoring with a warning. Run
# directly from the extracted script, as the REBASE join is above.
sed -n '/^        cat > merge.py/,/^        PY$/p' "${REPO}/tasks/motif_landscape.wdl" | sed '1d;$d' | sed 's/^        //' > "${WORK}/merge_motifs.py"
printf 'mod_code\tmotif\toffset\n' > "${WORK}/fm_offsets.tsv"
printf 'a\tGATC\t0\n'            >> "${WORK}/fm_offsets.tsv"   # G: not an A
printf 'a\tGAAGNNNNNNTCC\t2\n'   >> "${WORK}/fm_offsets.tsv"   # A: fine
printf 'm\tCCWGG\t1\n'           >> "${WORK}/fm_offsets.tsv"   # C: fine for 5mC
printf 'a\tGAAG\t1\n'            >> "${WORK}/fm_offsets.tsv"
printf 'a\tGAAG\t2\n'            >> "${WORK}/fm_offsets.tsv"   # same motif, a second modified base
printf 'a\tTTTT\t9\n'            >> "${WORK}/fm_offsets.tsv"   # beyond the motif
python3 "${WORK}/merge_motifs.py" "${WORK}/fm_offsets.tsv" - "${WORK}/fm_list.tsv" 2> "${WORK}/fm_warn.txt"
offset_of() { awk -F'\t' -v m="$1" '$1==m{print $3}' "${WORK}/fm_list.tsv"; }
check "offset on a non-A for 6mA is rejected"          "NA"     "$(offset_of GATC)"
check "...with a warning naming the motif"             "1"      "$(grep -c 'not a plausible .a. base in motif GATC' "${WORK}/fm_warn.txt" | tr -d ' ')"
check "offset beyond the motif is rejected"            "NA"     "$(offset_of TTTT)"
check "valid offset on a degenerate motif is kept"     "2"      "$(offset_of GAAGNNNNNNTCC)"
check "valid offset on a C for 5mC is kept"            "1"      "$(offset_of CCWGG)"
check "one motif's several modified bases are merged"  "1,2"    "$(offset_of GAAG)"

# --------------------------------------------------------------------------
echo "annotate_motif_membership"
# One planted GATC at 0-based position 10-13; a site sitting on the A (start=11)
# must be tagged with the motif, a site elsewhere on the same all-A background
# must come back NA rather than a false hit.
AM_FIX="${REPO}/tests/fixtures/annotate_motifs"
miniwdl run "${REPO}/tasks/annotate_motifs.wdl" \
    annotated_tsv="${AM_FIX}/annotated.tsv" \
    motif_list="${AM_FIX}/motif_list.tsv" \
    sample_name=test1 \
    reference_fasta="${AM_FIX}/reference.fa" \
    --dir "${WORK}/annotate_motifs" --verbose > "${WORK}/annotate_motifs.log" 2>&1 || {
        echo "  task failed; see ${WORK}/annotate_motifs.log"; sed -n '$p' "${WORK}/annotate_motifs.log"; exit 1; }
AM_OUT="$(find "${WORK}/annotate_motifs" -path '*/out/*' -name '*_methylation_annotated_with_motifs.tsv' | head -1)"
check "site inside the planted motif window is tagged" "GATC" \
    "$(awk -F'\t' 'NR==2{print $15}' "${AM_OUT}")"
check "site outside any motif window comes back NA" "NA" \
    "$(awk -F'\t' 'NR==3{print $15}' "${AM_OUT}")"
check "original columns pass through untouched" "TEST_00001	geneA	genic" \
    "$(awk -F'\t' 'NR==2{print $9"\t"$10"\t"$14}' "${AM_OUT}")"

# --------------------------------------------------------------------------
echo "motif_landscape (tier 1 + tier 2, against ground-truth planted signal)"
# iso1.bedmethyl.bed plants 6mA at every genomic GATC copy but makes a third
# of those copies unmethylated (phase-variation-like); iso2 plants the same
# motif uniformly high everywhere. Expected numbers were hand-verified
# against the planted values before being fixed here as regression checks.
miniwdl run "${REPO}/tasks/motif_landscape.wdl" --task motif_landscape \
    bedmethyl="${MOTIF_FIX}/iso1.bedmethyl.bed" \
    motif_list="${MOTIF_FIX}/motif_list.tsv" \
    sample_name=iso1 \
    reference_fasta="${MOTIF_FIX}/reference.fa" \
    --dir "${WORK}/ml1" > "${WORK}/ml1.log" 2>&1 || {
        echo "  task failed; see ${WORK}/ml1.log"; exit 1; }
ML1="$(find "${WORK}/ml1" -path '*/out/*' -name '*_motif_landscape.tsv' | head -1)"
check "tier1: heterogeneous isolate enrichment" "65.25" "$(awk -F'\t' 'NR==2{print $6}' "${ML1}")"
check "tier1: background rate near planted 3%"   "3.00"  "$(awk -F'\t' 'NR==2{print $7}' "${ML1}")"
check "tier2: heterogeneous isolate CV is high"  "0.665" "$(awk -F'\t' 'NR==2{print $10}' "${ML1}")"
check "tier2: recovers exact count of planted low copies" "153" "$(awk -F'\t' 'NR==2{print $12}' "${ML1}")"

miniwdl run "${REPO}/tasks/motif_landscape.wdl" --task motif_landscape \
    bedmethyl="${MOTIF_FIX}/iso2.bedmethyl.bed" \
    motif_list="${MOTIF_FIX}/motif_list.tsv" \
    sample_name=iso2 \
    reference_fasta="${MOTIF_FIX}/reference.fa" \
    --dir "${WORK}/ml2" > "${WORK}/ml2.log" 2>&1 || {
        echo "  task failed; see ${WORK}/ml2.log"; exit 1; }
ML2="$(find "${WORK}/ml2" -path '*/out/*' -name '*_motif_landscape.tsv' | head -1)"
check "tier1: uniform isolate enrichment"        "97.00" "$(awk -F'\t' 'NR==2{print $6}' "${ML2}")"
check "tier2: uniform isolate CV near zero (housekeeping null)" "0.006" "$(awk -F'\t' 'NR==2{print $10}' "${ML2}")"
check "tier2: uniform isolate has no low-methylation copies"    "0"     "$(awk -F'\t' 'NR==2{print $12}' "${ML2}")"
check "scoring column: no offset in the list means window"      "window" "$(awk -F'\t' 'NR==2{print $14}' "${ML1}")"

# The same isolates scored on the modified base alone. GATC's window holds only
# its two methylated bases, so the numbers must not move.
miniwdl run "${REPO}/tasks/motif_landscape.wdl" --task motif_landscape \
    bedmethyl="${MOTIF_FIX}/iso1.bedmethyl.bed" \
    motif_list="${MOTIF_FIX}/motif_list_offset.tsv" \
    sample_name=iso1 \
    reference_fasta="${MOTIF_FIX}/reference.fa" \
    --dir "${WORK}/ml1off" > "${WORK}/ml1off.log" 2>&1 || {
        echo "  task failed; see ${WORK}/ml1off.log"; exit 1; }
ML1OFF="$(find "${WORK}/ml1off" -path '*/out/*' -name '*_motif_landscape.tsv' | head -1)"
check "offset scoring: scoring column says offset"         "offset" "$(awk -F'\t' 'NR==2{print $14}' "${ML1OFF}")"
check "offset scoring: GATC (both bases methylated) unchanged" "65.25" "$(awk -F'\t' 'NR==2{print $6}' "${ML1OFF}")"
check "offset scoring: heterogeneity unchanged"            "153"   "$(awk -F'\t' 'NR==2{print $12}' "${ML1OFF}")"

# --------------------------------------------------------------------------
echo "motif_landscape: in-motif rate must not depend on genome composition"
# Identical planted methylation in a 38% and a 66% GC genome (see
# make_composition_fixtures.py): a bipartite Type I motif, 6mA at ~95% on its
# modified bases. Scoring every A in the window dilutes the rate with the
# unmethylated A's of the N spacer, more so in the A-rich genome; scoring the
# modified base does not. Window scoring is asserted too, as the documented
# fallback, so a change to it cannot go unnoticed.
COMP="${WORK}/composition"
python3 "${MOTIF_FIX}/make_composition_fixtures.py" "${COMP}"
run_landscape() {   # run_landscape NAME GENOME MODE  -> sets ${WORK}/NAME/.. ; prints the landscape TSV
    miniwdl run "${REPO}/tasks/motif_landscape.wdl" --task motif_landscape \
        bedmethyl="${COMP}/$2.bedmethyl.bed" motif_list="${COMP}/motifs_$3.tsv" \
        sample_name="$1" reference_fasta="${COMP}/$2.fa" \
        --dir "${WORK}/$1" > "${WORK}/$1.log" 2>&1 || {
            echo "  task failed; see ${WORK}/$1.log"; exit 1; }
    find "${WORK}/$1" -path '*/out/*' -name '*_motif_landscape.tsv' | head -1
}
in_motif() { awk -F'\t' -v m="$2" '$2==m {print $6}' "$1"; }
within() { python3 -c 'import sys; v,lo,hi=map(float,sys.argv[1:4]); print("yes" if lo<=v<=hi else "no")' "$@"; }
TYPE1="GAAGNNNNNNTCC"
CL_OFF="$(run_landscape comp_low_off lowgc offset)";  CH_OFF="$(run_landscape comp_high_off highgc offset)"
CL_WIN="$(run_landscape comp_low_win lowgc window)";  CH_WIN="$(run_landscape comp_high_win highgc window)"
check "offset: low-GC genome recovers the planted ~95%"  "yes" "$(within "$(in_motif "${CL_OFF}" ${TYPE1})" 92 98)"
check "offset: high-GC genome recovers the planted ~95%" "yes" "$(within "$(in_motif "${CH_OFF}" ${TYPE1})" 92 98)"
check "offset: GATC (palindromic, both strands) ~95%"    "yes" "$(within "$(in_motif "${CL_OFF}" GATC)" 92 98)"
check "offset: background is the planted ~2% noise"      "yes" "$(within "$(awk -F'\t' -v m="${TYPE1}" '$2==m{print $7}' "${CL_OFF}")" 1.5 2.5)"
check "window fallback: low-GC genome is diluted"        "yes" "$(within "$(in_motif "${CL_WIN}" ${TYPE1})" 20 50)"
check "window fallback: reads higher in the high-GC genome" "yes" \
      "$(python3 -c 'import sys; print("yes" if float(sys.argv[2])-float(sys.argv[1])>5 else "no")' \
         "$(in_motif "${CL_WIN}" ${TYPE1})" "$(in_motif "${CH_WIN}" ${TYPE1})")"
check "window fallback: GATC unaffected"                 "yes" "$(within "$(in_motif "${CL_WIN}" GATC)" 92 98)"
check "background excludes the other motifs' sites (window)" "yes" "$(within "$(awk -F'\t' -v m="${TYPE1}" '$2==m{print $7}' "${CH_WIN}")" 1.5 2.5)"

# --------------------------------------------------------------------------
echo "motif_landscape_summary (tier 3, run directly -- see note below)"
# Run via the extracted script rather than through miniwdl/docker: chaining
# one miniwdl run's file outputs into a second run's inputs hits a sandbox-
# specific virtiofs mount restriction in this environment that does not
# reflect anything about the task itself (confirmed by successfully running
# motif_landscape standalone above, against plain fixture files, in the same
# environment). The checked-in landscape fixtures are themselves the
# validated output of the miniwdl run above, so this still exercises real,
# previously-miniwdl-verified numbers through the actual summarise.py logic.
sed -n '/^        cat > summarise.py/,/^        PY$/p' "${REPO}/tasks/motif_landscape_summary.wdl" | sed '1d;$d' | sed 's/^        //' > "${WORK}/summarise.py"
python3 "${WORK}/summarise.py" \
    "${MOTIF_FIX}/iso1_landscape.tsv,${MOTIF_FIX}/iso2_landscape.tsv" \
    "${MOTIF_FIX}/ortholog_long.tsv" \
    "mex,opr" \
    "${WORK}/by_motif.tsv" "${WORK}/by_gene.tsv"
check "motif-level cross-isolate mean" "81.12" "$(awk -F'\t' 'NR==2{print $5}' "${WORK}/by_motif.tsv")"
check "motif-level cross-isolate CV"   "0.196" "$(awk -F'\t' 'NR==2{print $8}' "${WORK}/by_motif.tsv")"
check "gene-level: highlighted gene flagged" "yes" \
    "$(awk -F'\t' '$1=="group_A"{print $8}' "${WORK}/by_gene.tsv")"
check "gene-level: non-AMR gene not flagged" "" \
    "$(awk -F'\t' '$1=="group_B"{print $8}' "${WORK}/by_gene.tsv")"

python3 "${WORK}/summarise.py" \
    "${MOTIF_FIX}/iso1_landscape.tsv,${MOTIF_FIX}/iso2_landscape.tsv" \
    "${MOTIF_FIX}/ortholog_long_conflict.tsv" \
    "mex,opr" \
    /dev/null "${WORK}/by_gene_conflict.tsv"
check "highlighted gene sorts first even with lower CV" "group_A" \
    "$(awk -F'\t' 'NR==2{print $1}' "${WORK}/by_gene_conflict.tsv")"

# CV is scale-invariant, so two genes with the same "1 of 2 isolates nonzero"
# shape tie exactly on CV regardless of how large that one nonzero value is.
# group_X (density 10.0) and group_Y (density 2.0) both land on CV=1.000;
# group_Y is listed first in the fixture, so a CV-only sort would put it
# first too -- the tiebreak on mean density must put group_X first instead.
python3 "${WORK}/summarise.py" \
    "${MOTIF_FIX}/iso1_landscape.tsv,${MOTIF_FIX}/iso2_landscape.tsv" \
    "${MOTIF_FIX}/ortholog_long_cv_tie.tsv" \
    "" \
    /dev/null "${WORK}/by_gene_cv_tie.tsv"
check "CV tie breaks on mean density, not file order" "group_X" \
    "$(awk -F'\t' 'NR==2{print $1}' "${WORK}/by_gene_cv_tie.tsv")"

# Percentages scored two ways are on different scales, so a motif scored by
# offset in one isolate and by window in another must say so. Landscape tables
# from before the scoring column existed were all window-scored.
check "summary: tables without a scoring column read as window" "window" \
    "$(awk -F'\t' 'NR==2{print $9}' "${WORK}/by_motif.tsv")"
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print $0,"offset","scoring"; next} {print $0,"1","offset"}' \
    "${MOTIF_FIX}/iso2_landscape.tsv" > "${WORK}/iso2_offset_landscape.tsv"
python3 "${WORK}/summarise.py" \
    "${MOTIF_FIX}/iso1_landscape.tsv,${WORK}/iso2_offset_landscape.tsv" - "" \
    "${WORK}/by_motif_mixed.tsv" /dev/null
check "summary: offset in one isolate, window in another is mixed" "mixed" \
    "$(awk -F'\t' 'NR==2{print $9}' "${WORK}/by_motif_mixed.tsv")"

# An isolate with no candidate motifs has a header-only landscape table. It is
# still one of the panel's isolates.
head -n1 "${WORK}/iso2_offset_landscape.tsv" > "${WORK}/iso3_empty_landscape.tsv"
python3 "${WORK}/summarise.py" \
    "${MOTIF_FIX}/iso1_landscape.tsv,${MOTIF_FIX}/iso2_landscape.tsv,${WORK}/iso3_empty_landscape.tsv" - "" \
    "${WORK}/by_motif_empty.tsv" /dev/null
check "summary: isolate with no motifs counts toward the total" "2/3" \
    "$(awk -F'\t' 'NR==2{print $3"/"$4}' "${WORK}/by_motif_empty.tsv")"

# --------------------------------------------------------------------------
echo "dna_methylation_calling (whole workflow, one isolate with no methylated sites)"
# Three synthetic isolates, see make_zero_site_panel.py: isoA and isoB carry 6mA
# on GATC, isoZ carries none. The zero-site isolate must appear in every output
# with explicit zeros, NA only for the gene it does not carry.
ZP="${WORK}/zero_panel"
python3 "${FIX}/make_zero_site_panel.py" "${ZP}"
miniwdl run "${REPO}/workflows/dna_methylation_calling/dna_methylation_calling.wdl" \
    -i "${ZP}/inputs.json" --dir "${WORK}/zero_wf/." > "${WORK}/zero_wf.log" 2>&1 || {
        echo "  workflow failed; see ${WORK}/zero_wf.log"; tail -n 5 "${WORK}/zero_wf.log"; exit 1; }
zp_out() { find "${WORK}/zero_wf/out/$1" -name "$2" | head -1; }
zp_col() {   # zp_col FILE ROW_KEY COLUMN_NAME [KEY_COLUMN_NUMBER]
    awk -F'\t' -v k="$2" -v c="$3" -v kc="${4:-1}" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $kc==k{print $(h[c]); exit}' "$1"
}
ZSUM="$(zp_out summary_tsv 'methylation_summary.tsv')"
ZMAT="$(zp_out ortholog_matrix 'methylation_by_ortholog_matrix.tsv')"
ZMOT="$(zp_out motif_summary 'landscape_summary_by_motif.tsv')"
ZLONG="$(zp_out methylation_long 'methylation_calls_long.tsv')"
check "all three isolates are in the summary" "3" "$(awk 'NR>1' "${ZSUM}" | wc -l | tr -d ' ')"
check "isoZ: no 6mA sites"                    "0" "$(zp_col "${ZSUM}" isoZ n_sites_6mA)"
check "isoZ: positions were evaluated"        "yes" \
    "$([ "$(zp_col "${ZSUM}" isoZ positions_covered)" -gt 10000 ] && echo yes || echo no)"
check "isoZ: no motifs found"                 "0" "$(zp_col "${ZSUM}" isoZ n_motifs)"
check "isoA: planted GATC sites are called"   "yes" \
    "$([ "$(zp_col "${ZSUM}" isoA n_sites_6mA)" -gt 100 ] && echo yes || echo no)"
check "isoZ annotated table is header-only"   "1" \
    "$(wc -l < "$(zp_out annotated_tables 'isoZ_methylation_annotated.tsv')" | tr -d ' ')"
check "isoZ table with motifs is header-only" "1" \
    "$(wc -l < "$(zp_out annotated_tables_with_motifs 'isoZ_methylation_annotated_with_motifs.tsv')" | tr -d ' ')"
check "long table holds only the methylated isolates" "isoA,isoB" \
    "$(awk -F'\t' 'NR>1{print $1}' "${ZLONG}" | sort -u | paste -sd, -)"
check "matrix: gene isoZ carries is 0"        "0"  "$(zp_col "${ZMAT}" group_02 isoZ)"
check "matrix: gene isoZ lacks is NA"         "NA" "$(zp_col "${ZMAT}" group_01 isoZ)"
check "motif summary: GATC tested in 2 of 3"  "2/3" \
    "$(awk -F'\t' '$1=="GATC" && $2=="a"{print $3"/"$4}' "${ZMOT}")"

# --------------------------------------------------------------------------
echo "align_modbam length filter"
# The filter that would have caught the false "different isolate" alarm this
# session actually hit: a raw modBAM's short-fragment tail (~50-90bp junk,
# empirically) is mechanically incapable of a confident minimap2 placement,
# so leaving it in the denominator made percent_mapped measure read-length
# composition, not whether the modbam and assembly correspond. Extracted
# directly from the task rather than copied, so it can't drift from what
# actually runs. Fixture covers the boundary: 499bp dropped, exactly 500bp
# (the default) kept, plus a trivially short and a comfortably long read.
ALIGN_FIX="${REPO}/tests/fixtures/align_modbam"
sed -n '/^        awk -v minlen=~{min_read_length}/,/^        .*'"'"' reads.fastq/p' "${REPO}/tasks/align_modbam.wdl" \
    | sed '1s/.*/awk -v minlen=500 \x27/; $s/.*/\x27/' > "${WORK}/lenfilter.sh"
bash "${WORK}/lenfilter.sh" < "${ALIGN_FIX}/minireads.fastq" > "${WORK}/filtered.fastq"

check "boundary: exactly-500bp read is kept" "1" \
    "$(grep -c '^@exactly500$' "${WORK}/filtered.fastq")"
check "boundary: 499bp read is dropped" "0" \
    "$(grep -c '^@short2$' "${WORK}/filtered.fastq")"
check "trivially short read is dropped" "0" \
    "$(grep -c '^@short1$' "${WORK}/filtered.fastq")"
check "long read is kept" "1" \
    "$(grep -c '^@long1$' "${WORK}/filtered.fastq")"
check "output FASTQ structure is not corrupted (2 records = 8 lines)" "8" \
    "$(wc -l < "${WORK}/filtered.fastq" | tr -d ' ')"

# --------------------------------------------------------------------------
echo "modkit_pileup: unrecognised modification codes are reported, not silently dropped"
# Extracted from the task, as above. A bedMethyl carrying a code this pipeline
# does not interpret (here h, 5hmC) must be listed in mod_codes_seen and warned
# about, since it is otherwise absent from every count and reads as "no such
# modification" rather than "not looked at".
mkdir -p "${WORK}/modcodes"
printf 'chr1\t1\t2\ta\t5\t+\t1\t2\t0,0,0\t30\t95.0\t28\t0\t0\t0\t0\t0\t0\n'     >  "${WORK}/modcodes/t.bedmethyl.bed"
printf 'chr1\t3\t4\tm\t5\t+\t3\t4\t0,0,0\t30\t10.0\t3\t0\t0\t0\t0\t0\t0\n'      >> "${WORK}/modcodes/t.bedmethyl.bed"
printf 'chr1\t5\t6\th\t5\t+\t5\t6\t0,0,0\t30\t40.0\t12\t0\t0\t0\t0\t0\t0\n'     >> "${WORK}/modcodes/t.bedmethyl.bed"
printf 'chr1\t7\t8\th\t5\t+\t7\t8\t0,0,0\t30\t41.0\t12\t0\t0\t0\t0\t0\t0\n'     >> "${WORK}/modcodes/t.bedmethyl.bed"
printf 'chr1\t9\t10\t21839\t5\t+\t9\t10\t0,0,0\t30\t60.0\t18\t0\t0\t0\t0\t0\t0\n' >> "${WORK}/modcodes/t.bedmethyl.bed"
# The block runs from the counting awk through the warning awk, with an if/fi in between.
sed -n '/^        awk -F.\\t. .{n\[\$4\]++}/,/^            }. mod_code_counts.tsv/p' "${REPO}/tasks/modkit.wdl" \
    | sed 's/~{sample_name}/t/g' > "${WORK}/modcodes/block.sh"
check "the extracted block is not empty" "yes" "$([ -s "${WORK}/modcodes/block.sh" ] && echo yes || echo no)"
( cd "${WORK}/modcodes" && bash -euo pipefail block.sh 2> warn.txt )
check "every code emitted is listed, sorted"      "21839,a,h,m" "$(cat "${WORK}/modcodes/MOD_CODES")"
check "an uninterpreted code is warned about"     "1" "$(grep -c 'code "h" (2 rows)' "${WORK}/modcodes/warn.txt" | tr -d ' ')"
check "interpreted codes are not warned about"    "0" "$(grep -c -E 'code "(a|m|21839)"' "${WORK}/modcodes/warn.txt" | tr -d ' ')"

# --------------------------------------------------------------------------
echo "validate_annotation"
# Each isolate's assembly and annotation arrive as five positionally matched
# arrays. A mismatch the later stages cannot see is the whole reason for this
# task: a GFF from another isolate with generic contig names and identically
# numbered genes (the default of several annotators) still intersects the pileup
# and labels every site with the wrong isolate's genes. Fixtures built by
# tests/fixtures/validate_annotation/make_fixtures.py.
VA="${REPO}/tests/fixtures/validate_annotation"
VAWDL="${REPO}/tasks/validate_annotation.wdl"
va_run() {   # va_run NAME ASSEMBLY GFF3 FNA FAA   -> 0 if the check passed
    local name="$1"; shift
    miniwdl run "${VAWDL}" assembly="$1" gff3="$2" fna="$3" faa="$4" sample_name="${name}" \
        --dir "${WORK}/${name}" > "${WORK}/${name}.log" 2>&1
}
va_out() {   # va_out NAME FIELD
    python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["validate_annotation."+sys.argv[2]])' \
        "$(find "${WORK}/$1" -maxdepth 2 -name outputs.json | head -1)" "$2"
}
va_refuses() {   # va_refuses LABEL NAME TEXT ASSEMBLY GFF3 FNA FAA
    local label="$1" name="$2" text="$3"; shift 3
    if va_run "${name}" "$@"; then
        check "${label}" "fail" "succeeded"
    else
        check "${label}" "yes" "$(grep -rqF -- "${text}" "${WORK}/${name}" "${WORK}/${name}.log" && echo yes || echo no)"
    fi
}

va_run va_ok "${VA}/isoA.fa" "${VA}/isoA.gff3" "${VA}/isoA.fna" "${VA}/isoA.faa" \
    || { echo "  clean set was refused; see ${WORK}/va_ok.log"; exit 1; }
EXP() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1]+"/expected.json"))["isoA"][sys.argv[2]])' "${VA}" "$1"; }
check "clean set: contigs"              "$(EXP n_contigs)"   "$(va_out va_ok n_contigs)"
check "clean set: genome size"          "$(EXP genome_size)" "$(va_out va_ok genome_size)"
check "clean set: GC%"                  "$(EXP gc_percent)"  "$(va_out va_ok gc_percent)"
check "clean set: CDS (not the sORF or tRNA)" "$(EXP n_cds)" "$(va_out va_ok n_cds)"
check "clean set: sample name passes through" "va_ok"        "$(va_out va_ok checked_name)"

# The assembly may be gzipped (align_modbam accepts that), and a correctly
# matched set with generic names must pass.
gzip -c "${VA}/isoA.fa" > "${WORK}/isoA.fa.gz"
va_run va_gz "${WORK}/isoA.fa.gz" "${VA}/isoA.gff3" "${VA}/isoA.fna" "${VA}/isoA.faa" \
    && check "gzipped assembly is accepted" "ok" "ok" || check "gzipped assembly is accepted" "ok" "refused"
va_run va_generic "${VA}/genericA.fa" "${VA}/genericA.gff3" "${VA}/genericA.fna" "${VA}/genericA.faa" \
    && check "a correctly matched generic-name set passes" "ok" "ok" || check "a correctly matched generic-name set passes" "ok" "refused"

va_refuses "annotator renamed the contigs"           va_renamed  "probably renamed the contigs" \
    "${VA}/isoA.fa" "${VA}/renamed.gff3" "${VA}/renamed.fna" "${VA}/isoA.faa"
va_refuses "annotation set of another isolate"       va_other    "are not the same sequences" \
    "${VA}/isoA.fa" "${VA}/isoB.gff3" "${VA}/isoB.fna" "${VA}/isoB.faa"
va_refuses "GFF names a contig the assembly lacks"   va_partial  "names contigs that are not in the assembly" \
    "${VA}/isoA.fa" "${VA}/partial.gff3" "${VA}/isoA.fna" "${VA}/isoA.faa"
va_refuses "GFF length disagrees with the assembly"  va_region   "declares contig lengths that differ" \
    "${VA}/isoA.fa" "${VA}/badregion.gff3" "${VA}/isoA.fna" "${VA}/isoA.faa"
# The silent case: identical contig names AND identical gene numbering, so only
# the contig lengths tell the isolates apart.
va_refuses "generic names, annotation set swapped"   va_gen_all  "are not the same sequences" \
    "${VA}/genericA.fa" "${VA}/genericB.gff3" "${VA}/genericB.fna" "${VA}/genericB.faa"
va_refuses "generic names, only the GFF swapped"     va_gen_gff  "declares contig lengths that differ" \
    "${VA}/genericA.fa" "${VA}/genericB.gff3" "${VA}/genericA.fna" "${VA}/genericA.faa"
va_refuses "protein FASTA of another isolate"        va_faa      "protein FASTA is probably from a different isolate" \
    "${VA}/isoA.fa" "${VA}/isoA.gff3" "${VA}/isoA.fna" "${VA}/isoB.faa"

# --------------------------------------------------------------------------
echo "pyseer_annotate_results"
# Fixture exercises: a variant with a comma inside its annotation text (must
# survive real CSV parsing, not comma-splitting), a variant present in the
# annotation table with an empty gene-name field (must come back as "",
# distinct from "no match"), a variant absent from the annotation table
# entirely (must come back labelled "no match", not dropped), a p-value small
# enough to require scientific notation rather than rounding to 0.000000, and
# a non-numeric notes/qc_flags value that must pass through unchanged.
PYSEER_FIX="${REPO}/tests/fixtures/pyseer_gwas"
miniwdl run "${REPO}/tasks/pyseer.wdl" --task pyseer_annotate_results \
    pyseer_results="${PYSEER_FIX}/pyseer_gene_results.tsv" \
    annotation_table="${PYSEER_FIX}/gene_presence_absence.csv" \
    id_column="Gene" \
    name_column="Non-unique Gene name" \
    annotation_column="Annotation" \
    basename=test \
    docker="python:3.11-slim" \
    --dir "${WORK}/annotate_pyseer" --verbose > "${WORK}/annotate_pyseer.log" 2>&1 || {
        echo "  task failed; see ${WORK}/annotate_pyseer.log"; sed -n '$p' "${WORK}/annotate_pyseer.log"; exit 1; }

ANNOTATED="$(find "${WORK}/annotate_pyseer" -name 'test_annotated.tsv' | head -1)"
READABLE="$(find "${WORK}/annotate_pyseer" -name 'test_readable.tsv' | head -1)"

check "annotated: pyseer's own columns untouched" \
    "variant	gene_name	annotation	af	filter-pvalue	lrt-pvalue	beta	beta-std-err	variant_h2	notes" \
    "$(head -1 "${ANNOTATED}")"
check "annotated: comma-in-annotation survives real CSV parsing" \
    "efflux pump, RND family" \
    "$(awk -F'\t' '$1=="group_0001" {print $3}' "${ANNOTATED}")"
check "annotated: matched-but-empty gene name is '', not 'no match'" \
    "" \
    "$(awk -F'\t' '$1=="group_0002" {print $2}' "${ANNOTATED}")"
check "annotated: variant absent from annotation table is labelled" \
    "no match	no match" \
    "$(awk -F'\t' '$1=="group_0003" {print $2"\t"$3}' "${ANNOTATED}")"

check "readable: renamed header" \
    "gene_family_id	gene_name	annotation	allele_frequency	prefilter_pvalue	lrt_pvalue	effect_size	effect_size_stderr	variance_explained	qc_flags" \
    "$(head -1 "${READABLE}")"
check "readable: p-value below 1e-4 stays scientific, not 0.000000" \
    "1.200e-15" \
    "$(awk -F'\t' '$1=="group_0001" {print $6}' "${READABLE}")"
check "readable: p-value above 1e-4 is fixed-decimal" \
    "0.050000" \
    "$(awk -F'\t' '$1=="group_0002" {print $6}' "${READABLE}")"
check "readable: af is fixed at 6 decimal places" \
    "0.500000" \
    "$(awk -F'\t' '$1=="group_0001" {print $4}' "${READABLE}")"
check "readable: notes passes through as qc_flags unchanged" \
    "bad-chisq" \
    "$(awk -F'\t' '$1=="group_0002" {print $10}' "${READABLE}")"

# --------------------------------------------------------------------------
echo "pyseer_annotate_results (no annotation_table)"
# Standalone path: skip the join cleanly, still produce the renamed/
# reformatted readable file, and do not produce an annotated file at all.
miniwdl run "${REPO}/tasks/pyseer.wdl" --task pyseer_annotate_results \
    --none annotation_table \
    pyseer_results="${PYSEER_FIX}/pyseer_gene_results.tsv" \
    basename=test_noannot \
    docker="python:3.11-slim" \
    --dir "${WORK}/noannot" --verbose > "${WORK}/noannot.log" 2>&1 || {
        echo "  task failed; see ${WORK}/noannot.log"; sed -n '$p' "${WORK}/noannot.log"; exit 1; }

check "no annotation_table: annotated output is not produced" \
    "0" \
    "$(find "${WORK}/noannot" -name 'test_noannot_annotated.tsv' | wc -l | tr -d ' ')"
NOANNOT_READABLE="$(find "${WORK}/noannot" -name 'test_noannot_readable.tsv' | head -1)"
check "no annotation_table: readable header has no gene_name/annotation columns" \
    "gene_family_id	allele_frequency	prefilter_pvalue	lrt_pvalue	effect_size	effect_size_stderr	variance_explained	qc_flags" \
    "$(head -1 "${NOANNOT_READABLE}")"

# --------------------------------------------------------------------------
echo "pyseer_gwas (end-to-end smoke test, real pyseer)"
# Runs the actual workflow against a tiny synthetic 8-sample panel through the
# real pyseer image, exercising kinship, association, lineage effects,
# per-covariate scanning, and the annotation join together. This is the check
# that catches wiring bugs a unit test on a single task cannot: it was this
# exact test that caught pyseer's --lineage silently requiring a distance
# matrix (not just lineage_clusters) - the workflow ran clean up to this
# point and failed only inside the container, with no WDL-level type error to
# flag it. Not asserting on pyseer's own statistics (those are its job, not
# ours) - only on the shape of what came back.
miniwdl run "${REPO}/workflows/pyseer_gwas/pyseer_gwas.wdl" \
    -i "${REPO}/tests/pyseer_gwas_smoke_inputs.json" \
    --dir "${WORK}/smoke" --verbose > "${WORK}/smoke.log" 2>&1 || {
        echo "  workflow failed; see ${WORK}/smoke.log"; sed -n '$p' "${WORK}/smoke.log"; exit 1; }

SMOKE_GENE_RESULTS="$(find "${WORK}/smoke" -path '*call-pyseer_association*' -name 'pyseer_gene_results.tsv' | head -1)"
SMOKE_LINEAGE="$(find "${WORK}/smoke" -path '*call-pyseer_lineage_effects*' -name 'lineage_effects.txt' | head -1)"
SMOKE_READABLE="$(find "${WORK}/smoke" -path '*call-annotate_all*' -name 'pyseer_gene_results_readable.tsv' | head -1)"
SMOKE_COVSCAN_ANNOTATED="$(find "${WORK}/smoke" -path '*call-annotate_covariate_scan*' -name 'pyseer_covariate_scan_combined_annotated.tsv' | head -1)"

check "gene_results: invariant core gene filtered by max_af" \
    "0" \
    "$(awk -F'\t' '$1=="group_0004"' "${SMOKE_GENE_RESULTS}" | wc -l | tr -d ' ')"
check "lineage_effects: one row per BAPS cluster (2)" \
    "2" \
    "$(($(wc -l < "${SMOKE_LINEAGE}" | tr -d ' ') - 1))"
check "covariate_scan_results: one file per combination (RST, BAPS, RST+OspC)" \
    "3" \
    "$(find "${WORK}/smoke" -path '*call-pyseer_association*out/covariate_scan_results*' -name '*.tsv' | wc -l | tr -d ' ')"
check "covariate_scan_results: multi-column combination ran as one joint pyseer call" \
    "1" \
    "$(find "${WORK}/smoke" -path '*call-pyseer_association*out/covariate_scan_results*' -name 'RST+OspC.tsv' | wc -l | tr -d ' ')"
check "readable: variant absent from smoke_annotation.csv is 'no match'" \
    "no match" \
    "$(awk -F'\t' '$1=="group_0005" {print $2}' "${SMOKE_READABLE}")"
check "covariate_scan_combined_annotated: gene_name/annotation joined without disturbing the covariates column" \
    "variant	gene_name	annotation	covariates	af	filter-pvalue	lrt-pvalue	beta	beta-std-err	variant_h2	notes" \
    "$(head -1 "${SMOKE_COVSCAN_ANNOTATED}")"

# --------------------------------------------------------------------------
echo "rna_seq_counts: sample -> assembly matching (real sample names)"
# psarna_sample_ids.txt is the real 81-sample demux sheet. The reference names
# are a stand-in: each isolate's letter replicate stripped, with PSA_26a/b/c and
# PSA_13-2 kept as isolates in their own right, which is the awkward part of the
# real naming (one letter is a replicate in PSA_1b, but part of the isolate name
# in PSA_26a_b). What matters is that these resolve WITHOUT any explicit map.
RNA="${REPO}/tests/fixtures/rna_seq_counts"

# Writes a task-inputs JSON for match_samples_to_references from two name files.
match_inputs() {   # samples_file refs_file out.json [extra key=json ...]
    python3 - "$@" <<'PY'
import json, sys
s = [l.strip() for l in open(sys.argv[1]) if l.strip()]
r = [l.strip() for l in open(sys.argv[2]) if l.strip()]
d = {"sample_ids": s, "reference_ids": r,
     "sample_array_lengths": [len(s), len(s)], "reference_array_lengths": [len(r), len(r)]}
for kv in sys.argv[4:]:
    k, v = kv.split("=", 1); d[k] = json.loads(v)
json.dump(d, open(sys.argv[3], "w"))
PY
}

# Header-only gene_presence_absence.csv for a list of isolate names: the matcher
# only checks the header, so this is all the up-front validation needs.
make_gpa() {   # refs_file out.csv
    python3 - "$1" "$2" <<'PY'
import sys
r = [l.strip() for l in open(sys.argv[1]) if l.strip()]
open(sys.argv[2], "w").write(",".join(["Gene", "Non-unique Gene name", "Annotation"] + r) + "\n")
PY
}

make_gpa "${RNA}/psarna_reference_ids.txt" "${WORK}/gpa_real.csv"
match_inputs "${RNA}/psarna_sample_ids.txt" "${RNA}/psarna_reference_ids.txt" "${WORK}/match_real.json" \
    "ortholog_table=\"${WORK}/gpa_real.csv\""
miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
    -i "${WORK}/match_real.json" --dir "${WORK}/match_real" > "${WORK}/match_real.log" 2>&1 || {
        echo "  task failed; see ${WORK}/match_real.log"; tail -n 5 "${WORK}/match_real.log"; exit 1; }
MAP="$(find "${WORK}/match_real" -name mapping.tsv | head -1)"
mapped() { awk -F'\t' -v s="$1" '$1==s{print $2}' "${MAP}"; }

check "all 81 real samples resolved"         "81"       "$(awk 'NR>1' "${MAP}" | wc -l | tr -d ' ')"
check "27 distinct assemblies used"          "27"       "$(awk -F'\t' 'NR>1{print $2}' "${MAP}" | sort -u | wc -l | tr -d ' ')"
check "PSA_1b -> PSA_1"                      "PSA_1"    "$(mapped PSA_1b)"
check "PSA_13-2a -> PSA_13-2 (hyphen kept)"  "PSA_13-2" "$(mapped PSA_13-2a)"
check "PSA_26a_b -> PSA_26a (two letters)"   "PSA_26a"  "$(mapped PSA_26a_b)"
check "PSA_11a -> PSA_11, never PSA_1"       "PSA_11"   "$(mapped PSA_11a)"

# The failure that would otherwise be silent: an isolate number read as a
# replicate. With PSA_11 absent, PSA_11a must FAIL, not fall back to PSA_1.
grep -v '^PSA_11$' "${RNA}/psarna_reference_ids.txt" > "${WORK}/refs_no11.txt"
make_gpa "${WORK}/refs_no11.txt" "${WORK}/gpa_no11.csv"
match_inputs "${RNA}/psarna_sample_ids.txt" "${WORK}/refs_no11.txt" "${WORK}/match_no11.json" \
    "ortholog_table=\"${WORK}/gpa_no11.csv\""
if miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
       -i "${WORK}/match_no11.json" --dir "${WORK}/match_no11" > "${WORK}/match_no11.log" 2>&1; then
    check "missing assembly fails the run" "fail" "succeeded"
else
    check "missing assembly fails the run" "fail" "fail"
fi
ERRTXT="$(find "${WORK}/match_no11" -name stderr.txt -exec cat {} + 2>/dev/null)"
check "error names the unmatched sample"     "1" "$(echo "${ERRTXT}" | grep -c 'PSA_11a')"

# Both PSA_1 and PSA_1b exist: exact wins, but it is flagged, since it is the
# one place a replicate could be misfiled.
printf 'PSA_1b\nPSA_1c\n' > "${WORK}/s_amb.txt"; printf 'PSA_1\nPSA_1b\n' > "${WORK}/r_amb.txt"
make_gpa "${WORK}/r_amb.txt" "${WORK}/gpa_amb.csv"
match_inputs "${WORK}/s_amb.txt" "${WORK}/r_amb.txt" "${WORK}/match_amb.json" \
    "ortholog_table=\"${WORK}/gpa_amb.csv\""
miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
    -i "${WORK}/match_amb.json" --dir "${WORK}/match_amb" > "${WORK}/match_amb.log" 2>&1 || {
        echo "  task failed; see ${WORK}/match_amb.log"; exit 1; }
AMB="$(find "${WORK}/match_amb" -name mapping.tsv | head -1)"
check "exact name wins over a strip"         "PSA_1b"   "$(awk -F'\t' '$1=="PSA_1b"{print $2}' "${AMB}")"
check "...and the ambiguity is recorded"     "also_strips_to:PSA_1" "$(awk -F'\t' '$1=="PSA_1b"{print $5}' "${AMB}")"


# ---- other replicate conventions. The real run uses letters, but the matcher
# must not be specific to it: numbers, keywords and separators, in any mix.
cat > "${WORK}/s_var.txt" <<'EOF'
Iso_1
Iso_2
Iso-3
Iso.4
Iso_rep5
Isorep6
Iso_replicate7
Iso_replicateA
IsoreplicateB
Iso_R1
Iso-r2
Iso_bio3
Iso_tech2
Iso_a
Iso-B
Iso.c
EOF
printf 'Iso\n' > "${WORK}/r_var.txt"
match_inputs "${WORK}/s_var.txt" "${WORK}/r_var.txt" "${WORK}/match_var.json"
miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
    -i "${WORK}/match_var.json" --dir "${WORK}/match_var" > "${WORK}/match_var.log" 2>&1 || {
        echo "  task failed; see ${WORK}/match_var.log"; tail -n 8 "${WORK}/match_var.log"; exit 1; }
VAR="$(find "${WORK}/match_var" -name mapping.tsv | head -1)"
check "16 replicate spellings all resolve to Iso"  "16 Iso" \
      "$(awk -F'\t' 'NR>1 && $2=="Iso"{n++} END{print n" Iso"}' "${VAR}")"

# ...and what must NOT be read as a replicate: bare digits (an isolate number),
# a bare letter after a letter (else Ecoli would be 'Ecol' + 'i'), two letters,
# and a sample that simply is not this isolate.
printf 'Iso12\nIsob\nIsoAB\nIsoX_9_9\n' > "${WORK}/s_neg.txt"
match_inputs "${WORK}/s_neg.txt" "${WORK}/r_var.txt" "${WORK}/match_neg.json"
if miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
       -i "${WORK}/match_neg.json" --dir "${WORK}/match_neg" > "${WORK}/match_neg.log" 2>&1; then
    check "bare digit / bare letter / two letters are not replicates" "fail" "succeeded"
else
    NEGERR="$(find "${WORK}/match_neg" -name stderr.txt -exec cat {} + 2>/dev/null)"
    check "bare digit / bare letter / two letters are not replicates" "4 of 4" \
          "$(echo "${NEGERR}" | grep -o '[0-9] of [0-9] samples' | sed 's/ samples//')"
fi

# ---- ortholog table checks: each must stop the run before any alignment.
expect_fail() {   # label needle inputs.json name
    if miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
           -i "$3" --dir "${WORK}/$4" > "${WORK}/$4.log" 2>&1; then
        check "$1" "fail" "succeeded"
    else
        check "$1" "1" "$(find "${WORK}/$4" -name stderr.txt -exec cat {} + 2>/dev/null | grep -c -- "$2")"
    fi
}
printf 'IsoA_a\nIsoB_1\n' > "${WORK}/s_two.txt"; printf 'IsoA\nIsoB\n' > "${WORK}/r_two.txt"

# Several isolates and no table is fine here: the workflow builds one with Panaroo.
match_inputs "${WORK}/s_two.txt" "${WORK}/r_two.txt" "${WORK}/o_none.json"
miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
    -i "${WORK}/o_none.json" --dir "${WORK}/o_none" > "${WORK}/o_none.log" 2>&1 \
    && check "several isolates, no table: matcher accepts (workflow builds it)" "ok" "ok" \
    || check "several isolates, no table: matcher accepts (workflow builds it)" "ok" "failed"

printf 'IsoA\n' > "${WORK}/r_onlyA.txt"; make_gpa "${WORK}/r_onlyA.txt" "${WORK}/gpa_onlyA.csv"
match_inputs "${WORK}/s_two.txt" "${WORK}/r_two.txt" "${WORK}/o_miss.json" "ortholog_table=\"${WORK}/gpa_onlyA.csv\""
expect_fail "isolate missing from ortholog table fails"    "IsoB" "${WORK}/o_miss.json" o_miss

printf 'Gene\tIsoA\tIsoB\ngroup_x\tIsoA_00001\tIsoB_00001\n' > "${WORK}/gpa.Rtab"
match_inputs "${WORK}/s_two.txt" "${WORK}/r_two.txt" "${WORK}/o_rtab.json" "ortholog_table=\"${WORK}/gpa.Rtab\""
expect_fail "the .Rtab is rejected with a pointer to the .csv" "gene_presence_absence.csv" "${WORK}/o_rtab.json" o_rtab

# One shared reference needs no table (nothing to join).
printf 'IsoA_a\nIsoA_b\n' > "${WORK}/s_one.txt"; printf 'IsoA\n' > "${WORK}/r_one.txt"
match_inputs "${WORK}/s_one.txt" "${WORK}/r_one.txt" "${WORK}/o_one.json"
miniwdl run "${REPO}/tasks/sample_matching.wdl" --task match_samples_to_references \
    -i "${WORK}/o_one.json" --dir "${WORK}/o_one" > "${WORK}/o_one.log" 2>&1 \
    && check "single reference runs without a table" "ok" "ok" \
    || check "single reference runs without a table" "ok" "failed"

# --------------------------------------------------------------------------
echo "rna_seq_counts (whole workflow, real bwa/picard/subread, planted ground truth)"
# Two synthetic isolates, three samples (letter and numeric replicates), with
# exact known fragment counts per gene - see make_fixtures.py. Duplicate marking
# runs, but counting keeps duplicate-flagged reads (the default): identical
# fragments arise by chance in a short gene and are not PCR copies, so exact
# recovery of the planted counts is what pins that default.
python3 - "${RNA}" "${WORK}/wf_in.json" <<'PY'
import json, sys
F = sys.argv[1]
json.dump({
  "rna_seq_counts.read1_trimmed": [F + "/%s_R1.fastq.gz" % s for s in ("IsoA_a", "IsoA_b", "IsoB_1")],
  "rna_seq_counts.read2_trimmed": [F + "/%s_R2.fastq.gz" % s for s in ("IsoA_a", "IsoA_b", "IsoB_1")],
  "rna_seq_counts.sample_ids": ["IsoA_a", "IsoA_b", "IsoB_1"],
  "rna_seq_counts.reference_fastas": [F + "/IsoA.fasta", F + "/IsoB.fasta"],
  "rna_seq_counts.reference_ids": ["IsoA", "IsoB"],
  "rna_seq_counts.reference_annotations": [F + "/IsoA.gff3", F + "/IsoB.gff3"],
  "rna_seq_counts.ortholog_table": F + "/gene_presence_absence.csv",
}, open(sys.argv[2], "w"))
PY
miniwdl run "${REPO}/workflows/rna_seq_counts/rna_seq_counts.wdl" -i "${WORK}/wf_in.json" \
    --dir "${WORK}/rna_wf" > "${WORK}/rna_wf.log" 2>&1 || {
        echo "  workflow failed; see ${WORK}/rna_wf.log"; grep ' ERROR ' "${WORK}/rna_wf.log" | tail -n 5 | cut -c1-240; exit 1; }
RUN="$(ls -d "${WORK}"/rna_wf/*_rna_seq_counts | tail -1)"

# Every gene of every sample against the planted truth, in one comparison.
BAD="$(python3 - "${RNA}/expected_counts.json" "${RUN}/out/count_matrices" <<'PY'
import csv, glob, json, sys
expected = json.load(open(sys.argv[1]))
got = {}
for path in glob.glob(sys.argv[2] + "/*/*.counts.tsv"):
    rd = csv.reader(open(path), delimiter="\t"); hdr = next(rd)
    for row in rd:
        for s, c in zip(hdr[6:], row[6:]):
            got.setdefault(s, {})[row[0]] = int(c)
bad = [(s, g, e, got.get(s, {}).get(g)) for s, gc in expected.items() for g, e in gc.items()
       if got.get(s, {}).get(g) != e]
print(len(bad), bad[:3])
PY
)"
check "every planted count reproduced exactly" "0 []" "${BAD}"

WIDE="$(find "${RUN}/out/counts_matrix" -name '*_by_ortholog_matrix.tsv' | head -1)"
ogetg() { awk -F'\t' -v g="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==g{print $(h[c])}' "${WIDE}"; }
check "shared gene lines up across isolates"  "200 180" "$(ogetg group_core1 IsoA_a) $(ogetg group_core1 IsoB_1)"
check "paralogues summed into one group"       "40"      "$(ogetg group_para IsoA_a)"
check "gene absent from an isolate is NA"      "NA"      "$(ogetg group_onlyA IsoB_1)"
check "present but unexpressed is 0, not NA"   "0"       "$(ogetg group_silent IsoB_1)"
check "same gene absent elsewhere is NA"       "NA"      "$(ogetg group_silent IsoA_a)"
check "quoted comma survives in annotation"    "hypothetical protein, core1 family" "$(ogetg group_core1 annotation)"
check "long table: 3 samples' features"        "17"      "$(awk 'NR>1' "${RUN}/out/counts_long/counts_long.tsv" | wc -l | tr -d ' ')"
check "reads aligned to their own assembly"    "100.00 100.00 100.00" \
      "$(python3 -c "import json,sys; print(' '.join(json.load(open('${RUN}/outputs.json'))['rna_seq_counts.pct_mapped']))")"

# An ortholog table built from different GFFs than the ones counted against would
# give an all-NA matrix with no error. It must be refused.
sed 's/IsoA_0/WRONG_0/g' "${RNA}/gene_presence_absence.csv" > "${WORK}/gpa_wrongtags.csv"
if miniwdl run "${REPO}/tasks/featurecounts.wdl" --task merge_count_matrices \
       matrices="$(find "${RUN}/out/count_matrices/0" -name '*.counts.tsv' | head -1)" \
       matrices="$(find "${RUN}/out/count_matrices/1" -name '*.counts.tsv' | head -1)" \
       reference_ids=IsoA reference_ids=IsoB ortholog_table="${WORK}/gpa_wrongtags.csv" \
       --dir "${WORK}/merge_bad" > "${WORK}/merge_bad.log" 2>&1; then
    check "ortholog table from other GFFs is rejected" "fail" "succeeded"
else
    check "ortholog table from other GFFs is rejected" "1" \
          "$(find "${WORK}/merge_bad" -name stderr.txt -exec cat {} + 2>/dev/null | grep -c "none of IsoA")"
fi

# ---- No ortholog_table supplied: the workflow builds one with Panaroo from the
# assemblies' GFFs. Same reads, so the same planted counts must come out the far side.
python3 - "${RNA}" "${WORK}/wf_built.json" <<'PY'
import json, sys
F = sys.argv[1]
json.dump({
  "rna_seq_counts.read1_trimmed": [F + "/%s_R1.fastq.gz" % s for s in ("IsoA_a", "IsoA_b", "IsoB_1")],
  "rna_seq_counts.read2_trimmed": [F + "/%s_R2.fastq.gz" % s for s in ("IsoA_a", "IsoA_b", "IsoB_1")],
  "rna_seq_counts.sample_ids": ["IsoA_a", "IsoA_b", "IsoB_1"],
  "rna_seq_counts.reference_fastas": [F + "/IsoA.fasta", F + "/IsoB.fasta"],
  "rna_seq_counts.reference_ids": ["IsoA", "IsoB"],
  "rna_seq_counts.reference_annotations": [F + "/IsoA.gff3", F + "/IsoB.gff3"],
}, open(sys.argv[2], "w"))
PY
miniwdl run "${REPO}/workflows/rna_seq_counts/rna_seq_counts.wdl" -i "${WORK}/wf_built.json" \
    --dir "${WORK}/rna_built" > "${WORK}/rna_built.log" 2>&1 || {
        echo "  workflow failed; see ${WORK}/rna_built.log"; grep ' ERROR ' "${WORK}/rna_built.log" | tail -n 5 | cut -c1-240; exit 1; }
BRUN="$(ls -d "${WORK}"/rna_built/*_rna_seq_counts | tail -1)"
BGPA="$(find "${BRUN}/out/ortholog_table_used" -name '*.csv' | head -1)"
BMAT="$(find "${BRUN}/out/counts_matrix" -name '*_by_ortholog_matrix.tsv' | head -1)"

# Panaroo names groups itself, so find a gene's row through its locus tag.
group_of() { python3 - "${BGPA}" "$1" "$2" <<'PY'
import csv, sys
for r in csv.DictReader(open(sys.argv[1])):
    if sys.argv[3] in (r.get(sys.argv[2]) or "").split(";"): print(r["Gene"]); break
PY
}
bget() { awk -F'\t' -v g="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==g{print $(h[c])}' "${BMAT}"; }

check "built table: isolate columns are the reference ids" "IsoA IsoB" \
      "$(head -1 "${BGPA}" | tr ',' '\n' | grep -x -E 'IsoA|IsoB' | tr '\n' ' ' | sed 's/ $//')"
G1="$(group_of IsoA IsoA_00001)"
check "built table: shared gene has one row across isolates" "200 150 180" \
      "$(bget "${G1}" IsoA_a) $(bget "${G1}" IsoA_b) $(bget "${G1}" IsoB_1)"
GA="$(group_of IsoA IsoA_00004)"
check "built table (sensitive): isolate-specific gene is kept"  "40 NA" "$(bget "${GA}" IsoA_a) $(bget "${GA}" IsoB_1)"
GS="$(group_of IsoB IsoB_00005)"
check "built table: unexpressed gene is 0 in its isolate, NA elsewhere" "0 NA" "$(bget "${GS}" IsoB_1) $(bget "${GS}" IsoA_a)"
check "built table (sensitive): nothing left unclustered" "0" "$(grep -c '^unclustered' "${BMAT}" || true)"

# A strict table (from methylation, say) drops genes seen in one genome. Emulate one
# by keeping only the shared genes, and check that no isolate-specific expression is
# lost: each dropped feature comes back as its own row instead.
head -4 "${RNA}/gene_presence_absence.csv" > "${WORK}/gpa_strict.csv"
miniwdl run "${REPO}/tasks/featurecounts.wdl" --task merge_count_matrices \
    matrices="$(find "${RUN}/out/count_matrices/0" -name '*.counts.tsv' | head -1)" \
    matrices="$(find "${RUN}/out/count_matrices/1" -name '*.counts.tsv' | head -1)" \
    reference_ids=IsoA reference_ids=IsoB ortholog_table="${WORK}/gpa_strict.csv" \
    --dir "${WORK}/merge_strict" > "${WORK}/merge_strict.log" 2>&1 || {
        echo "  task failed; see ${WORK}/merge_strict.log"; exit 1; }
SMAT="$(find "${WORK}/merge_strict" -name 'counts_by_ortholog_matrix.tsv' | head -1)"
sget() { awk -F'\t' -v g="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1==g{print $(h[c])}' "${SMAT}"; }
check "strict table: 3 groups + 5 unclustered rows, none lost" "8" "$(awk 'NR>1' "${SMAT}" | wc -l | tr -d ' ')"
check "strict table: dropped gene keeps its counts"  "40 NA" "$(sget unclustered:IsoA:IsoA_00004 IsoA_a) $(sget unclustered:IsoA:IsoA_00004 IsoB_1)"
check "strict table: dropped gene from the other isolate" "60 NA" "$(sget unclustered:IsoB:IsoB_00004 IsoB_1) $(sget unclustered:IsoB:IsoB_00004 IsoA_a)"

# featureCounts >= 2.0.2: -p alone counts each MATE, doubling every fragment.
# The original workflow passed only -p. Prove the doubling on the same BAMs, so
# the default cannot quietly regress to it.
BAMA="$(find "${RUN}/out/markdup_bams/0" -name '*.bam' | head -1)"
miniwdl run "${REPO}/tasks/featurecounts.wdl" --task featurecounts \
    input_bams="${BAMA}" sample_ids=IsoA_a annotation="${RNA}/IsoA.gff3" \
    reference_name=matesonly ignore_duplicates=false count_read_pairs=false \
    --dir "${WORK}/fc_mates" > "${WORK}/fc_mates.log" 2>&1 || {
        echo "  task failed; see ${WORK}/fc_mates.log"; exit 1; }
MATES="$(find "${WORK}/fc_mates" -name 'matesonly.counts.tsv' | head -1)"
check "-p without --countReadPairs doubles counts (why it defaults on)" "400" \
      "$(awk -F'\t' '$1=="IsoA_00001"{print $7}' "${MATES}")"

# A Bakta GFF3 ends with the whole assembly as a ##FASTA block. Stripping it with an
# early-exiting awk killed the upstream reader with SIGPIPE, which pipefail turned into
# a silent task failure - but only once the block outgrew the pipe buffer, so the tiny
# fixture GFFs never showed it. Pad one to genome size (~7 MB) and require both the
# counting task and the contig check to cope.
python3 - "${RNA}/IsoA.gff3" "${WORK}/IsoA_big.gff3" <<'PY'
import random, sys
random.seed(7)
with open(sys.argv[1]) as src, open(sys.argv[2], "w") as out:
    out.write(src.read())
    for _ in range(90000):
        out.write("".join(random.choice("ACGT") for _ in range(80)) + "\n")
PY
miniwdl run "${REPO}/tasks/featurecounts.wdl" --task featurecounts \
    input_bams="${BAMA}" sample_ids=IsoA_a annotation="${WORK}/IsoA_big.gff3" \
    reference_name=biggff ignore_duplicates=false \
    --dir "${WORK}/fc_biggff" > "${WORK}/fc_biggff.log" 2>&1 || {
        echo "  task failed; see ${WORK}/fc_biggff.log"; exit 1; }
BIGGFF="$(find "${WORK}/fc_biggff" -name 'biggff.counts.tsv' | head -1)"
check "counting works with a genome-sized ##FASTA block in the GFF" "200" \
      "$(awk -F'\t' '$1=="IsoA_00001"{print $7}' "${BIGGFF}")"
miniwdl run "${REPO}/tasks/bwa.wdl" --task bwa_index \
    reference_fasta="${RNA}/IsoA.fasta" reference_name=IsoA annotation="${WORK}/IsoA_big.gff3" \
    --dir "${WORK}/idx_biggff" > "${WORK}/idx_biggff.log" 2>&1 \
    && check "contig check works with a genome-sized ##FASTA block" "ok" "ok" \
    || check "contig check works with a genome-sized ##FASTA block" "ok" "failed"

# A GFF from a different assembly must be rejected at the index step, before
# any alignment is billed; otherwise every count is 0 with no error.
if miniwdl run "${REPO}/tasks/bwa.wdl" --task bwa_index \
       reference_fasta="${RNA}/IsoA.fasta" reference_name=IsoA annotation="${RNA}/IsoB.gff3" \
       --dir "${WORK}/idx_bad" > "${WORK}/idx_bad.log" 2>&1; then
    check "GFF/FASTA contig mismatch is rejected" "fail" "succeeded"
else
    check "GFF/FASTA contig mismatch is rejected" "fail" "fail"
fi

# --------------------------------------------------------------------------
echo "classify_kraken2_batched (whole workflow, real kraken2, planted classifications)"
# Four samples (paired, paired, single-end, empty) against a database of two genera
# and a host, given as BAMs and as FASTQ. samples_per_batch=2 forces two batches, so
# input order across batches is exercised. See make_fixtures.py for the planted counts.
K2="${REPO}/tests/fixtures/kraken2_batched"
IMG=quay.io/broadinstitute/viral-classify:2.5.21.0
export DOCKER_DEFAULT_PLATFORM=linux/amd64   # the kraken2 image is amd64-only

run_k2() {   # tag, then key=value inputs (the reads are the caller's)
    local tag="$1"; shift
    miniwdl run "${REPO}/workflows/classify_kraken2_batched/classify_kraken2_batched.wdl" \
        kraken2_db_tgz="${K2}/tiny_db.tar.gz" samples_per_batch=2 cpu=4 mem_gb=4 concurrent_samples=2 \
        "$@" --dir "${WORK}/${tag}" > "${WORK}/${tag}.log" 2>&1 || {
            echo "  workflow failed; see ${WORK}/${tag}.log"; grep ' ERROR ' "${WORK}/${tag}.log" | tail -n 5 | cut -c1-240; exit 1; }
    K2RUN="$(ls -d "${WORK}/${tag}"/*_classify_kraken2_batched | tail -1)"
}
run_k2_bams() { local tag="$1"; shift
    run_k2 "${tag}" reads_bams="${K2}/sampleA.bam" reads_bams="${K2}/sampleB.bam" \
        reads_bams="${K2}/sampleC.bam" reads_bams="${K2}/sampleD.bam" "$@"
}
col() {   # sample column-name -> value, from the summary table
    awk -F'\t' -v s="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i} $1==s{print $k}' "${K2RUN}/out/summary_tsv/kraken2_summary.tsv"
}
obam() {   # sample -> a readable copy of its output BAM (outputs are symlinks, which a container cannot follow)
    mkdir -p "${WORK}/k2bams"
    cp -L "$(find "${K2RUN}/out/bams" -name "$1.bam" | head -1)" "${WORK}/k2bams/$1.bam"
    echo "${WORK}/k2bams/$1.bam"
}
records() {   # bam -> record count
    docker run --rm -v "$(dirname "$1"):/d" --entrypoint samtools "${IMG}" view -c "/d/$(basename "$1")" | tr -d ' '
}
nreads() {   # bam -> distinct read names
    docker run --rm -v "$(dirname "$1"):/d" --entrypoint bash "${IMG}" \
        -c "samtools view /d/$(basename "$1") | cut -f1 | sort -u | wc -l" | tr -d ' '
}

# --- BAM input, no taxa: every read is kept and only classified
run_k2_bams k2_classify
check "rows in input order"               "sampleA sampleB sampleC sampleD" "$(awk 'NR>1{printf "%s%s",(NR>2?" ":""),$1}' "${K2RUN}/out/summary_tsv/kraken2_summary.tsv")"
check "sampleA total pairs"               "125" "$(col sampleA total_reads)"
check "sampleA unclassified (random reads)" "25" "$(col sampleA unclassified_reads)"
check "sampleA top species is SpeciesA1"  "11"  "$(col sampleA top_species_taxid)"
check "sampleC single-end total"          "40"  "$(col sampleC total_reads)"
check "sampleD empty BAM total"           "0"   "$(col sampleD total_reads)"
check "kept_reads is NA without taxa"     "NA"  "$(col sampleA kept_reads)"
check "one output BAM per sample"         "4"   "$(find "${K2RUN}/out/bams" -name '*.bam' | wc -l | tr -d ' ')"
check "no taxa: sampleA BAM has every read" "250" "$(records "$(obam sampleA)")"
check "no taxa: sampleC BAM has every read" "40"  "$(records "$(obam sampleC)")"
SUMMARY_BAM_A="$(awk -F'\t' '$1=="sampleA"' "${K2RUN}/out/summary_tsv/kraken2_summary.tsv")"

# --- BAM input, keep the GenusA clade (10): A1 + A2 reads only, found through the genus's descendants
run_k2_bams k2_keep filter_taxids=10
check "keep genus A: sampleA kept"        "60"  "$(col sampleA kept_reads)"
check "keep genus A: sampleB kept"        "0"   "$(col sampleB kept_reads)"
check "keep genus A: sampleC kept"        "35"  "$(col sampleC kept_reads)"
check "keep genus A: sampleA BAM reads"   "60"  "$(nreads "$(obam sampleA)")"
check "keep genus A: paired BAM keeps both mates" "120" "$(records "$(obam sampleA)")"
check "keep genus A: empty BAM is empty"  "0"   "$(records "$(obam sampleD)")"

# The manifest attaches outputs to Terra rows: entity header, one row per sample, BAM path, stats.
MAN="${K2RUN}/out/manifest_tsv/kraken2_manifest.tsv"
check "manifest header starts with the entity column" "entity:sample_id	classify_kraken2_bam	classify_kraken2_report	classify_kraken2_total_reads" "$(head -1 "${MAN}" | cut -f1-4)"
check "manifest has a row per sample"       "4"   "$(awk 'NR>1' "${MAN}" | wc -l | tr -d ' ')"
check "manifest BAM path is the sample's BAM" "sampleA.bam" "$(awk -F'\t' '$1=="sampleA"{n=split($2,p,"/"); print p[n]}' "${MAN}")"
check "manifest carries kept_reads"         "60"  "$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="classify_kraken2_kept_reads") k=i} $1=="sampleA"{print $k}' "${MAN}")"
check "manifest carries removed_reads"      "65"  "$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="classify_kraken2_removed_reads") k=i} $1=="sampleA"{print $k}' "${MAN}")"

run_k2_bams k2_names filter_taxon_names=GenusA filter_taxon_names=NoSuchTaxon
check "names: GenusA resolves like taxid 10" "60" "$(col sampleA kept_reads)"

run_k2_bams k2_table terra_table_name=isolate
check "manifest entity column follows terra_table_name" "entity:isolate_id" "$(head -1 "${K2RUN}/out/manifest_tsv/kraken2_manifest.tsv" | cut -f1)"

run_k2_bams k2_keepunc filter_taxids=10 keep_unclassified=true
check "keep + unclassified: sampleA kept" "85"  "$(col sampleA kept_reads)"

run_k2_bams k2_remove filter_taxids=9606 remove_matching=true
check "remove host: sampleA kept"         "115" "$(col sampleA kept_reads)"
check "remove host: sampleB kept"         "55"  "$(col sampleB kept_reads)"

# --- Paired FASTQ (sampleB's mates carry /1 and /2 suffixes), no taxa
PE=(reads_fastq_r1="${K2}/sampleA_R1.fastq.gz" reads_fastq_r1="${K2}/sampleB_R1.fastq.gz"
    reads_fastq_r2="${K2}/sampleA_R2.fastq.gz" reads_fastq_r2="${K2}/sampleB_R2.fastq.gz")
run_k2 k2_fq "${PE[@]}"
check "fastq: names derived from filenames" "sampleA sampleB" "$(awk 'NR>1{printf "%s%s",(NR>2?" ":""),$1}' "${K2RUN}/out/summary_tsv/kraken2_summary.tsv")"
check "fastq: same counts as the BAM run"  "${SUMMARY_BAM_A}" "$(awk -F'\t' '$1=="sampleA"' "${K2RUN}/out/summary_tsv/kraken2_summary.tsv")"
check "fastq: sampleB total pairs"         "70"  "$(col sampleB total_reads)"
check "fastq: no taxa, sampleA BAM has every read" "250" "$(records "$(obam sampleA)")"

run_k2 k2_fq_keep "${PE[@]}" filter_taxids=10
check "fastq: keep genus A, sampleA kept"   "60"  "$(col sampleA kept_reads)"
check "fastq: keep genus A, sampleA BAM"    "120" "$(records "$(obam sampleA)")"
check "fastq: keep genus A, sampleA names"  "60"  "$(nreads "$(obam sampleA)")"
check "fastq: keep genus A, sampleB (/1 /2 names) kept" "0" "$(records "$(obam sampleB)")"
run_k2 k2_fq_rm "${PE[@]}" filter_taxids=9606 remove_matching=true
check "fastq: remove host, sampleB BAM"     "110" "$(records "$(obam sampleB)")"

# --- Single-end FASTQ
run_k2 k2_se reads_fastq_r1="${K2}/sampleC.fastq.gz" filter_taxids=10
check "se fastq: total"                     "40"  "$(col sampleC total_reads)"
check "se fastq: keep genus A"              "35"  "$(records "$(obam sampleC)")"

# --- Output files must be named statically. A cloud backend copies outputs off the VM
# from paths it can work out before the task runs; paths read back from a file the
# task writes are never copied, and miniwdl (which reads the local directory afterwards)
# cannot tell the difference.
check "no File output is read from a task-written list" "0" \
      "$(grep -cE 'Array\[File\].*=.*read_lines' "${REPO}/tasks/kraken2.wdl" | tr -d ' ')"

# --- Contradictory inputs are rejected before any database is touched
if miniwdl run "${REPO}/workflows/classify_kraken2_batched/classify_kraken2_batched.wdl" \
       kraken2_db_tgz="${K2}/tiny_db.tar.gz" reads_bams="${K2}/sampleA.bam" reads_fastq_r1="${K2}/sampleC.fastq.gz" \
       --dir "${WORK}/k2_bad" > "${WORK}/k2_bad.log" 2>&1; then
    check "bams and fastq together are rejected" "fail" "succeeded"
else
    check "bams and fastq together are rejected" "fail" "fail"
fi

# --------------------------------------------------------------------------
echo "call_ospA_type"
# Fixtures are 4 kb windows around ospA from LISTT's two PubMLST test genomes
# (IST1, IST4), plus synthetic genes built by tests/fixtures/listt/make_fixtures.py:
# one under its IST's identity threshold, one whose closest variant is in an IST
# above 17, one that LISTT itself crashes on (variant 68 has no row in its
# serotypes.csv), and a contig with no ospA.
LT="${REPO}/tests/fixtures/listt"
OSPA="${REPO}/workflows/call_ospA_type/call_ospA_type.wdl"

run_ospa() {   # run_ospa NAME key=value ...   (prints nothing; results read with ospa_out)
    local name="$1"; shift
    miniwdl run "${OSPA}" "$@" --dir "${WORK}/${name}" > "${WORK}/${name}.log" 2>&1 || {
        echo "  workflow failed ($name); see ${WORK}/${name}.log"; sed -n '$p' "${WORK}/${name}.log"; exit 1; }
}
ospa_out() {   # ospa_out NAME FIELD
    python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["call_ospA_type."+sys.argv[2]])' \
        "$(find "${WORK}/$1" -maxdepth 2 -name outputs.json | head -1)" "$2"
}

# --- Assembly and reads agree
run_ospa ospa_ok sample_name=ist1_b31 assembly_fasta="${LT}/ist1_b31.fasta" \
    read1="${LT}/ist1_b31_R1.fastq.gz" read2="${LT}/ist1_b31_R2.fastq.gz"
check "agree: call"                  "IST1"                       "$(ospa_out ospa_ok ospA_call)"
check "agree: flag"                  "OK"                         "$(ospa_out ospa_ok ospA_flag)"
check "agree: species"               "B. burgdorferi"             "$(ospa_out ospa_ok ospA_species)"
check "agree: identity per mode"     "assembly=100.00;reads=100.00"    "$(ospa_out ospa_ok ospA_identity)"
check "agree: LISTT version"         "LISTT 1.2.0 (b9c6569)"      "$(ospa_out ospa_ok ospA_listt_version)"
OKTSV="$(ospa_out ospa_ok ospA_results_tsv)"
check "agree: results rows (assembly, reads, final)" "3" "$(awk 'NR>1' "${OKTSV}" | wc -l | tr -d ' ')"
check "agree: modes in order"        "assembly,reads,final" "$(awk -F'\t' 'NR>1{printf "%s%s", (NR>2?",":""), $2}' "${OKTSV}")"
check "agree: both proteins kept"    "2" "$(grep -c '>' "$(ospa_out ospa_ok ospA_protein_fasta)" | tr -d ' ')"
check "agree: reads locus QC recorded" "yes" \
      "$(awk -F'\t' '$2=="reads" && $15 ~ /aligned_reads=[0-9]+;median_depth=/ {print "yes"}' "${OKTSV}")"

# --- Sample names with an underscore and a dot would be truncated by LISTT's own parsing
run_ospa ospa_name sample_name=B31_S1.v2 assembly_fasta="${LT}/ist1_b31.fasta"
check "awkward sample name survives" "IST1" "$(ospa_out ospa_name ospA_call)"

# --- Assembly only: one mode supports the call
run_ospa ospa_sm sample_name=pbi assembly_fasta="${LT}/ist4_pbi.fasta"
check "assembly only: call"          "IST4"            "$(ospa_out ospa_sm ospA_call)"
check "assembly only: flag"          "SM"              "$(ospa_out ospa_sm ospA_flag)"
check "assembly only: species"       "B. bavariensis"  "$(ospa_out ospa_sm ospA_species)"

# --- Assembly says IST4, reads say IST1
run_ospa ospa_ds sample_name=mixed assembly_fasta="${LT}/ist4_pbi.fasta" \
    read1="${LT}/ist1_b31_R1.fastq.gz" read2="${LT}/ist1_b31_R2.fastq.gz"
check "disagree: call"               "Ambig"           "$(ospa_out ospa_ds ospA_call)"
check "disagree: flag"               "DS"              "$(ospa_out ospa_ds ospA_flag)"
check "disagree: both species shown" "B. bavariensis|B. burgdorferi" "$(ospa_out ospa_ds ospA_species)"

# --- Reads with no ospA, assembly fine: the assembly carries the call, flagged SM
run_ospa ospa_rqf sample_name=rqf assembly_fasta="${LT}/ist1_b31.fasta" \
    read1="${LT}/no_ospa_R1.fastq.gz" read2="${LT}/no_ospa_R2.fastq.gz"
check "reads fail, assembly ok: call" "IST1"           "$(ospa_out ospa_rqf ospA_call)"
check "reads fail, assembly ok: flag" "SM"             "$(ospa_out ospa_rqf ospA_flag)"
check "reads fail: reason recorded"   "yes" \
      "$(ospa_out ospa_rqf ospA_details | grep -q 'reads=QF reason=no_ospa_alignment' && echo yes || echo no)"

# --- No ospA anywhere
run_ospa ospa_qf sample_name=none assembly_fasta="${LT}/no_ospa.fasta" \
    read1="${LT}/no_ospa_R1.fastq.gz" read2="${LT}/no_ospa_R2.fastq.gz"
check "no ospA: call"                "Unknown"         "$(ospa_out ospa_qf ospA_call)"
check "no ospA: flag"                "QF"              "$(ospa_out ospa_qf ospA_flag)"
check "no ospA: species"             "NA"              "$(ospa_out ospa_qf ospA_species)"

# --- Under the IST's identity threshold: closest IST reported, not called.
# LISTT alone would call this IST1.
run_ospa ospa_below sample_name=novel assembly_fasta="${LT}/below_threshold.fasta"
check "below threshold: call"        "Unknown"         "$(ospa_out ospa_below ospA_call)"
check "below threshold: flag"        "UK"              "$(ospa_out ospa_below ospA_flag)"
check "below threshold: closest IST kept" "yes" \
      "$(ospa_out ospa_below ospA_details | grep -q 'assembly=BELOW closest=IST1 ' && echo yes || echo no)"
check "below threshold: runner-up kept"   "yes" \
      "$(ospa_out ospa_below ospA_details | grep -q 'runner_up=IST' && echo yes || echo no)"

# --- Closest variant is in an IST above max_trusted_ist
run_ospa ospa_prov sample_name=prov assembly_fasta="${LT}/provisional.fasta"
check "IST above cut-off: call"      "Unknown"         "$(ospa_out ospa_prov ospA_call)"
check "IST above cut-off: flag"      "UK"              "$(ospa_out ospa_prov ospA_flag)"
check "IST above cut-off: closest shown" "yes" \
      "$(ospa_out ospa_prov ospA_details | grep -q 'assembly=PROVISIONAL closest=IST18 variant=99 id=100.00' && echo yes || echo no)"
# Raising the cut-off turns the same input into a call
run_ospa ospa_prov25 sample_name=prov assembly_fasta="${LT}/provisional.fasta" max_trusted_ist=25
check "cut-off raised to 25: call"   "IST18"           "$(ospa_out ospa_prov25 ospA_call)"
check "cut-off raised to 25: flag"   "SM"              "$(ospa_out ospa_prov25 ospA_flag)"

# --- LISTT crashes on variant 68 (no row in its serotypes.csv); the result is still reported
run_ospa ospa_v68 sample_name=v68 assembly_fasta="${LT}/variant68.fasta"
check "variant 68: call"             "Unknown"         "$(ospa_out ospa_v68 ospA_call)"
check "variant 68: flag"             "UK"              "$(ospa_out ospa_v68 ospA_flag)"
check "variant 68: LISTT crash recorded" "yes" \
      "$(ospa_out ospa_v68 ospA_details | grep -q 'variant_not_in_listt_table listt_exit=1(KeyError' && echo yes || echo no)"

# --- A lone read1 is rejected before anything runs, not silently ignored
if miniwdl run "${OSPA}" sample_name=lone assembly_fasta="${LT}/ist1_b31.fasta" \
       read1="${LT}/ist1_b31_R1.fastq.gz" --dir "${WORK}/ospa_lone" > "${WORK}/ospa_lone.log" 2>&1; then
    check "read1 without read2 is rejected" "fail" "succeeded"
else
    check "read1 without read2 is rejected" "fail" "fail"
fi

# --------------------------------------------------------------------------
echo "filter_reads"
# Eight planted reads (tests/fixtures/filter_reads/make_fixtures.py), as an unaligned
# modBAM with a dorado-style qs tag, the same without it, and FASTQ:
#   short_hq 300 bp Q20 | ok_a 1000 Q15 | ok_b 2000 Q12 | lowq 1500 Q6 | long_hq 6000 Q15
#   boundary 500 Q11    | mixed 2000, half Q30 and half Q2 (mean error rate Q5; its Q scores average 16)
#   short_lq 200 Q5
FR="${REPO}/tests/fixtures/filter_reads"
FRWDL="${REPO}/workflows/filter_reads/filter_reads.wdl"
FRIMG="aarvani1/read-filter:1.0.0"
# The tasks pin this tag; build it here if it has not been pulled or built yet
docker image inspect "${FRIMG}" >/dev/null 2>&1 \
    || docker build --platform linux/amd64 -t "${FRIMG}" "${REPO}/docker/read-filter" >/dev/null

run_fr() {   # run_fr NAME key=value ...
    local name="$1"; shift
    miniwdl run "${FRWDL}" "$@" --dir "${WORK}/${name}" > "${WORK}/${name}.log" 2>&1 || {
        echo "  workflow failed ($name); see ${WORK}/${name}.log"; sed -n '$p' "${WORK}/${name}.log"; exit 1; }
}
fr_fails() {   # fr_fails NAME key=value ...   (expects a failure; message goes to ${WORK}/NAME.log)
    local name="$1"; shift
    if miniwdl run "${FRWDL}" "$@" --dir "${WORK}/${name}" > "${WORK}/${name}.log" 2>&1; then return 1; else return 0; fi
}
fr_out() {   # fr_out NAME FIELD
    python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["filter_reads."+sys.argv[2]])' \
        "$(find "${WORK}/$1" -maxdepth 2 -name outputs.json | head -1)" "$2"
}
fr_sam() {   # fr_sam FILE samtools-args...   (runs samtools in the workflow's image)
    local f; f="$(python3 -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$1")"; shift   # outputs are symlinks into the task directory
    docker run --rm --platform linux/amd64 -v "$(dirname "${f}"):/w" "${FRIMG}" samtools "$@" "/w/$(basename "${f}")"
}
fr_bam_names() { fr_sam "$1" view | cut -f1 | sort | paste -sd, -; }
fr_fq_names()  { gzip -dc "$1" | awk 'NR%4==1 {sub(/^@/, "", $1); print $1}' | sort | paste -sd, -; }

# --- BAM, mean quality from the qs tag. 300/6000 bp fail length, lowq and mixed fail quality;
# boundary is exactly 500 bp and is kept.
run_fr fr_bam sample_name=t reads_bam="${FR}/reads.bam" min_length=500 max_length=5000 min_mean_q=10
FRB="$(fr_out fr_bam filtered_reads)"
check "bam: reads kept"                 "boundary,ok_a,ok_b"  "$(fr_bam_names "${FRB}")"
check "bam: quality source"             "qs_tag"              "$(fr_out fr_bam filter_qscore_source)"
check "bam: reads in / out"             "8/3"                 "$(fr_out fr_bam filter_reads_in)/$(fr_out fr_bam filter_reads_out)"
check "bam: bases in / out"             "13500/3500"          "$(fr_out fr_bam filter_bases_in)/$(fr_out fr_bam filter_bases_out)"
check "bam: percent reads retained"     "37.5"                "$(fr_out fr_bam filter_pct_reads_retained)"
check "bam: N50 in / out"               "2000/2000"           "$(fr_out fr_bam filter_n50_in)/$(fr_out fr_bam filter_n50_out)"
check "bam: MM/ML/qs tags survive"      "3"                   "$(fr_sam "${FRB}" view | grep -c 'MM:Z:C+m?,0,3,1;.*ML:B:C,200,180,150.*qs:f:')"
check "bam: header kept (RG, PG)"       "1/1"                 "$(fr_sam "${FRB}" view -H | grep -c '^@RG')/$(fr_sam "${FRB}" view -H | grep -c '^@PG.*dorado')"
STATS="$(fr_out fr_bam filter_stats_tsv)"
check "bam: stats table has input and filtered rows" "input,filtered" \
      "$(awk -F'\t' 'NR>1 {printf "%s%s", (NR>2?",":""), $2}' "${STATS}")"

# --- The same filter on a BAM with no qs tag: auto falls back to computing quality from the
# quality string, and keeps exactly the same reads
run_fr fr_bam_noqs sample_name=t reads_bam="${FR}/reads_noqs.bam" min_length=500 max_length=5000 min_mean_q=10
check "no qs tag: reads kept match"     "boundary,ok_a,ok_b"  "$(fr_bam_names "$(fr_out fr_bam_noqs filtered_reads)")"
check "no qs tag: quality source"       "computed"            "$(fr_out fr_bam_noqs filter_qscore_source)"
check "no qs tag: MM tags survive"      "3"                   "$(fr_sam "$(fr_out fr_bam_noqs filtered_reads)" view | grep -c 'MM:Z:')"
# forcing qs_tag when records lack it must fail, not silently keep nothing
if fr_fails fr_bam_forced sample_name=t reads_bam="${FR}/reads_noqs.bam" min_mean_q=10 qscore_source=qs_tag; then
    check "qs_tag forced without qs tags fails" "yes" "$(grep -rqF 'have no qs tag' "${WORK}/fr_bam_forced" && echo yes || echo no)"
else
    check "qs_tag forced without qs tags fails" "fail" "succeeded"
fi

# --- Length alone needs no quality: source reported as none
run_fr fr_bam_len sample_name=t reads_bam="${FR}/reads.bam" min_length=1000
check "length only: reads kept"         "long_hq,lowq,mixed,ok_a,ok_b" "$(fr_bam_names "$(fr_out fr_bam_len filtered_reads)")"
check "length only: quality source"     "none"                "$(fr_out fr_bam_len filter_qscore_source)"

# --- FASTQ gives the same answer as the BAM
run_fr fr_fq sample_name=t reads_fastq="${FR}/reads.fastq.gz" min_length=500 max_length=5000 min_mean_q=10
check "fastq: reads kept"               "boundary,ok_a,ok_b"  "$(fr_fq_names "$(fr_out fr_fq filtered_reads)")"
check "fastq: reads in / out"           "8/3"                 "$(fr_out fr_fq filter_reads_in)/$(fr_out fr_fq filter_reads_out)"
check "fastq: output is gzipped"        "yes"                 "$(gzip -t "$(fr_out fr_fq filtered_reads)" && echo yes || echo no)"

# --- Cropping (FASTQ). 100 off the start and 50 off the end, then a 400 bp minimum measured
# after the crop: boundary (500 -> 350), short_hq (300 -> 150) and short_lq (200 -> 50) go.
# The mean-quality filter then removes lowq and mixed.
run_fr fr_crop sample_name=t reads_fastq="${FR}/reads.fastq.gz" head_crop=100 tail_crop=50 min_length=400 min_mean_q=10
check "crop: reads kept"                "long_hq,ok_a,ok_b"   "$(fr_fq_names "$(fr_out fr_crop filtered_reads)")"
check "crop: bases out (850+1850+5850)" "8550"                "$(fr_out fr_crop filter_bases_out)"
# Quality is judged on the whole read before cropping: removing mixed's bad half does not rescue it
run_fr fr_crop_q sample_name=t reads_fastq="${FR}/reads.fastq.gz" tail_crop=1000 min_mean_q=10
check "crop does not rescue a low-quality read" "long_hq,ok_b" "$(fr_fq_names "$(fr_out fr_crop_q filtered_reads)")"

# --- Refusals: each fails before any read is touched, with its reason in the log
fr_refuses() {   # fr_refuses LABEL NAME EXPECTED_TEXT key=value ...
    local label="$1" name="$2" text="$3"; shift 3
    if fr_fails "${name}" "$@"; then
        check "${label}" "yes" "$(grep -rqF -- "${text}" "${WORK}/${name}" "${WORK}/${name}.log" && echo yes || echo no)"
    else
        check "${label}" "fail" "succeeded"
    fi
}
fr_refuses "no filter set is refused"            fr_no_filter  "nothing to do"       sample_name=t reads_bam="${FR}/reads.bam"
fr_refuses "crop on a BAM is refused"            fr_bam_crop   "MM/ML tags are positional" sample_name=t reads_bam="${FR}/reads.bam" min_length=500 head_crop=10
fr_refuses "both read inputs is refused"         fr_both       "not both"            sample_name=t reads_bam="${FR}/reads.bam" reads_fastq="${FR}/reads.fastq.gz" min_length=500
fr_refuses "neither read input is refused"       fr_neither    "supply reads_bam or reads_fastq" sample_name=t min_length=500
fr_refuses "min_length above max_length"         fr_minmax     "greater than max_length" sample_name=t reads_bam="${FR}/reads.bam" min_length=5000 max_length=500
fr_refuses "unsafe sample name is refused"       fr_badname    "sample_name"         'sample_name=a b' reads_bam="${FR}/reads.bam" min_length=500
fr_refuses "an aligned BAM is refused"           fr_aligned    "so it is aligned"    sample_name=t reads_bam="${FR}/aligned.bam" min_length=500

# --- A filter that leaves too little fails instead of passing an empty file on
fr_refuses "nothing survives: BAM fails"         fr_empty_bam  "fewer than min_reads_out" sample_name=t reads_bam="${FR}/reads.bam" min_length=100000
fr_refuses "nothing survives: FASTQ fails"       fr_empty_fq   "fewer than min_reads_out" sample_name=t reads_fastq="${FR}/reads.fastq.gz" min_length=100000
fr_refuses "min_reads_out above the survivors"   fr_few        "fewer than min_reads_out" sample_name=t reads_bam="${FR}/reads.bam" min_length=500 max_length=5000 min_mean_q=10 min_reads_out=5
fr_refuses "min_bases_out above the survivors"   fr_few_bases  "fewer than min_bases_out" sample_name=t reads_bam="${FR}/reads.bam" min_length=500 max_length=5000 min_mean_q=10 min_bases_out=99999

# --------------------------------------------------------------------------
echo
echo "${PASS} passed, ${FAIL} failed"
[ "${FAIL}" -eq 0 ]
