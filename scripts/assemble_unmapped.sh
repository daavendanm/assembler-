#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<EOF
Usage: $(basename "$0") -1 UNMAPPED_1.fastq.gz -2 UNMAPPED_2.fastq.gz -o OUTPUT_DIR [-s UNMAPPED_SINGLE.fastq.gz] [-t THREADS] [-m MEM_GB] [-c MIN_CONTIG] [-r REFERENCE.fasta] [-q QUERY.fasta] [-k KRAKEN2_DB] [-C]
   or: $(basename "$0") -b SAMPLE.sorted.bam -o OUTPUT_DIR [options]

Assemble the reads that did NOT map to the reference.

This is the companion to scripts/map_call_consensus.sh and closes that
pipeline's central blind spot. 'bcftools consensus' substitutes called
variants onto the reference backbone; it cannot introduce sequence that is
absent from that backbone. So any engineered insertion -- an expression
cassette, a selection marker, a heterologous gene, vector backbone -- is
missing from the consensus FASTA no matter how deeply it was sequenced.
Those reads are not lost, though: they are exactly the reads that failed
to map, which map_call_consensus.sh writes to
  PREFIX.unmapped_{1,2,single}.fastq.gz
Assembling them recovers the inserted sequence itself.

What comes out is a mixture, and the point of the report is to tell the
parts apart. Expect, in rough order of likelihood:
  * the engineered construct (often at high depth, especially if the
    integration is multi-copy)
  * vector/plasmid backbone carried along with it
  * sequence real in the sample but absent from the reference (a
    mitochondrial genome the reference record omits, strain-specific
    regions, plasmids)
  * contamination
Use -r to flag contigs that do have a reference match (so are NOT novel),
-q to test your own expected construct sequences against the contigs, and
-k to screen for contamination. All three are optional and local.

Note this assembly is NOT a genome: it is a set of fragments assembled
from a deliberately biased read subset, with no claim to completeness.
For the modified genome in context, with its integration junctions, use
scripts/denovo_assembly.sh on the full read set. Use this script to
identify and extract the inserted sequence, and to confirm it is present.

Required:
  -o  Output directory
  and EITHER
  -1  Unmapped forward reads (PREFIX.unmapped_1.fastq.gz)
  -2  Unmapped reverse reads (PREFIX.unmapped_2.fastq.gz)
  OR
  -b  Sorted BAM; unmapped reads are extracted from it with samtools.
      Needs 'samtools', which lives in environment_mapping.yml, not the
      de novo environment -- prefer -1/-2 if you already ran
      map_call_consensus.sh.

Optional:
  -s  Unmapped singletons (PREFIX.unmapped_single.fastq.gz). Worth
      including: a read whose mate mapped is often precisely a read
      spanning an integration junction.
  -t  Threads (default: 4)
  -m  SPAdes memory limit in GB (default: 16)
  -c  Minimum contig length to keep, bp (default: 200). SPAdes emits many
      very short contigs from a sparse read set; they are noise here.
  -r  Reference FASTA the reads were mapped against. Contigs are BLASTed
      against it so the report can mark which are already represented in
      the reference and which are genuinely new. Needs 'blastn'.
  -q  FASTA of sequences you expect to find (cassettes, markers, homology
      arms, vector). Each is BLASTed against the contigs and the report
      says how much of each was recovered, at what identity. Needs
      'blastn' and 'makeblastdb'. Nothing here leaves your machine.
  -k  Kraken2 database directory, to classify the contigs. Use a database
      that contains your organism's domain -- the Standard database has no
      fungi, so screening yeast contigs against it reports them as
      unclassified, which is not evidence of contamination.
  -C  Run SPAdes with --careful (mismatch correction). Slower; reasonable
      for the small assemblies this script usually produces.

Requires 'spades.py'. 'samtools' only with -b, 'blastn'/'makeblastdb' only
with -r or -q, 'kraken2' only with -k.
EOF
    exit 1
}

THREADS=4
MEM_GB=16
MIN_CONTIG=200
REFERENCE=""
QUERY=""
KRAKEN_DB=""
BAM=""
SINGLE=""
CAREFUL=0

while getopts "1:2:s:b:o:t:m:c:r:q:k:Ch" opt; do
    case "$opt" in
        1) R1="$OPTARG" ;;
        2) R2="$OPTARG" ;;
        s) SINGLE="$OPTARG" ;;
        b) BAM="$OPTARG" ;;
        o) OUTDIR="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        m) MEM_GB="$OPTARG" ;;
        c) MIN_CONTIG="$OPTARG" ;;
        r) REFERENCE="$OPTARG" ;;
        q) QUERY="$OPTARG" ;;
        k) KRAKEN_DB="$OPTARG" ;;
        C) CAREFUL=1 ;;
        h) usage ;;
        *) usage ;;
    esac
done

[[ -n "${OUTDIR:-}" ]] || usage
if [[ -n "$BAM" ]]; then
    [[ -z "${R1:-}${R2:-}" ]] || { echo "Error: give either -b or -1/-2, not both" >&2; exit 1; }
else
    [[ -n "${R1:-}" && -n "${R2:-}" ]] || usage
fi

command -v spades.py >/dev/null 2>&1 || { echo "Error: spades.py not found in PATH" >&2; exit 1; }
if [[ -n "$BAM" ]]; then
    command -v samtools >/dev/null 2>&1 || { echo "Error: -b given but samtools not found in PATH (it is in environment_mapping.yml)" >&2; exit 1; }
fi
if [[ -n "$REFERENCE" || -n "$QUERY" ]]; then
    command -v blastn >/dev/null 2>&1 || { echo "Error: -r/-q given but blastn not found in PATH" >&2; exit 1; }
fi
if [[ -n "$QUERY" ]]; then
    command -v makeblastdb >/dev/null 2>&1 || { echo "Error: -q given but makeblastdb not found in PATH" >&2; exit 1; }
fi
[[ -z "$KRAKEN_DB" ]] || command -v kraken2 >/dev/null 2>&1 || { echo "Error: -k given but kraken2 not found in PATH" >&2; exit 1; }

for f in ${BAM:+"$BAM"} ${R1:+"$R1"} ${R2:+"$R2"} ${SINGLE:+"$SINGLE"} ${REFERENCE:+"$REFERENCE"} ${QUERY:+"$QUERY"}; do
    [[ -f "$f" ]] || { echo "Error: file not found: $f" >&2; exit 1; }
done
if [[ -n "$KRAKEN_DB" && ! -d "$KRAKEN_DB" ]]; then
    echo "Error: Kraken2 database directory not found: $KRAKEN_DB" >&2
    exit 1
fi

mkdir -p "$OUTDIR"

TOTAL_STEPS=5
[[ -z "$REFERENCE" && -z "$QUERY" && -z "$KRAKEN_DB" ]] || TOTAL_STEPS=6

if [[ -n "$BAM" ]]; then
    echo "[1/$TOTAL_STEPS] Extracting unmapped reads from BAM..." >&2
    R1="$OUTDIR/unmapped_1.fastq.gz"
    R2="$OUTDIR/unmapped_2.fastq.gz"
    SINGLE="$OUTDIR/unmapped_single.fastq.gz"
    samtools collate -u -O -@ "$THREADS" "$BAM" "$OUTDIR/collatetmp" \
        | samtools fastq -f 4 -@ "$THREADS" \
            -1 "$R1" -2 "$R2" -s "$SINGLE" -0 /dev/null -
else
    echo "[1/$TOTAL_STEPS] Using unmapped reads as supplied." >&2
fi

count_reads() {
    [[ -s "$1" ]] || { echo 0; return; }
    if [[ "$1" == *.gz ]]; then zcat "$1" | awk 'END { print int(NR/4) }'
    else awk 'END { print int(NR/4) }' "$1"; fi
}
N_R1=$(count_reads "$R1")
N_R2=$(count_reads "$R2")
N_S=0
[[ -z "$SINGLE" ]] || N_S=$(count_reads "$SINGLE")
echo "  Unmapped reads: R1=$N_R1 R2=$N_R2 singletons=$N_S" >&2

if [[ "$N_R1" -eq 0 && "$N_S" -eq 0 ]]; then
    echo "Error: no unmapped reads to assemble. If every read mapped, there is" >&2
    echo "       no reference-absent sequence to recover -- which for an edited" >&2
    echo "       strain means the edit is already present in the reference, or" >&2
    echo "       the wrong BAM/FASTQ was given." >&2
    exit 1
fi

echo "[2/$TOTAL_STEPS] Assembling unmapped reads with SPAdes..." >&2
# Deliberately NOT --isolate: that mode assumes high, even coverage across a
# single isolate genome. An unmapped-read subset is the opposite -- a few
# high-depth islands (the construct) amid sparse noise -- and --isolate's
# aggressive coverage-based filtering discards the sparse evidence.
SPADES_ARGS=(-1 "$R1" -2 "$R2" -o "$OUTDIR/assembly" -t "$THREADS" -m "$MEM_GB")
[[ "$N_S" -eq 0 ]] || SPADES_ARGS+=(-s "$SINGLE")
[[ "$CAREFUL" -eq 0 ]] || SPADES_ARGS+=(--careful)
spades.py "${SPADES_ARGS[@]}"

RAW_FASTA="$OUTDIR/assembly/contigs.fasta"
[[ -s "$RAW_FASTA" ]] || { echo "Error: no contigs at $RAW_FASTA; check $OUTDIR/assembly" >&2; exit 1; }

echo "[3/$TOTAL_STEPS] Filtering contigs shorter than ${MIN_CONTIG} bp..." >&2
CONTIGS="$OUTDIR/unmapped_contigs.fasta"
awk -v min="$MIN_CONTIG" '
    /^>/ { if (name != "" && length(seq) >= min) print name "\n" seq; name = $0; seq = ""; next }
    { seq = seq $0 }
    END { if (name != "" && length(seq) >= min) print name "\n" seq }' "$RAW_FASTA" > "$CONTIGS"
N_CONTIGS=$(grep -c '^>' "$CONTIGS" || true)
echo "  Contigs kept: $N_CONTIGS" >&2

if [[ "$N_CONTIGS" -eq 0 ]]; then
    echo "Warning: no contig reached ${MIN_CONTIG} bp. The unmapped reads were too" >&2
    echo "         sparse or too diverse to assemble. Lower -c, or treat the" >&2
    echo "         unmapped fraction as noise rather than inserted sequence." >&2
fi

echo "[4/$TOTAL_STEPS] Per-contig length, GC and depth..." >&2
# SPAdes headers carry 'cov_N' (k-mer coverage). A contig at much higher
# depth than the rest is the usual signature of a multi-copy integration.
CONTIG_TABLE="$OUTDIR/unmapped_contigs_length_gc_depth.tsv"
awk 'function out() { printf "%s\t%d\t%.2f\t%s\n", name, len, len ? 100 * gc / len : 0, d }
    BEGIN { print "contig\tlength\tGC_pct\tdepth" }
    /^>/ {
        if (name != "") out()
        name = substr($1, 2); d = "NA"; len = 0; gc = 0
        if (match($0, /cov_[0-9.]+/)) d = substr($0, RSTART + 4, RLENGTH - 4)
        next
    }
    { len += length($0); gc += gsub(/[GgCc]/, "") }
    END { if (name != "") out() }' "$CONTIGS" > "$CONTIG_TABLE"

NOVEL_TABLE=""
QUERY_TABLE=""
if [[ "$TOTAL_STEPS" -eq 6 ]]; then
    echo "[5/$TOTAL_STEPS] Characterising contigs${REFERENCE:+ (vs reference)}${QUERY:+ (vs expected sequences)}${KRAKEN_DB:+ (Kraken2)}..." >&2

    if [[ -n "$REFERENCE" && "$N_CONTIGS" -gt 0 ]]; then
        # A contig with a strong reference hit is NOT reference-absent
        # sequence: usually a repeat or a region the mapper's MAPQ filter
        # rejected. Novel contigs are the ones with no hit.
        NOVEL_TABLE="$OUTDIR/unmapped_contigs_vs_reference.tsv"
        blastn -query "$CONTIGS" -subject "$REFERENCE" -max_target_seqs 5 \
            -outfmt '6 qseqid sseqid pident length qlen' 2>/dev/null \
            | sort -k1,1 -k4,4nr | awk -F'\t' '!seen[$1]++' > "$OUTDIR/.ref_best_hit.tmp" || true
        {
            printf 'contig\tlength\tdepth\treference_hit\tpident\taln_len\tpct_of_contig\tverdict\n'
            tail -n +2 "$CONTIG_TABLE" | while IFS=$'\t' read -r c l gcv dep; do
                hit=$(awk -F'\t' -v c="$c" '$1 == c { print $2 "\t" $3 "\t" $4; exit }' "$OUTDIR/.ref_best_hit.tmp")
                if [[ -z "$hit" ]]; then
                    printf '%s\t%s\t%s\t-\t-\t0\t0.0\tNOVEL (no reference match)\n' "$c" "$l" "$dep"
                else
                    IFS=$'\t' read -r sid pid alen <<< "$hit"
                    pct=$(awk -v a="$alen" -v l="$l" 'BEGIN { printf "%.1f", l ? 100 * a / l : 0 }')
                    verdict=$(awk -v p="$pct" 'BEGIN { print (p >= 50) ? "in reference" : "partial match" }')
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$c" "$l" "$dep" "$sid" "$pid" "$alen" "$pct" "$verdict"
                fi
            done
        } > "$NOVEL_TABLE"
        rm -f "$OUTDIR/.ref_best_hit.tmp"
    fi

    if [[ -n "$QUERY" && "$N_CONTIGS" -gt 0 ]]; then
        QUERY_TABLE="$OUTDIR/expected_sequences_recovered.tsv"
        makeblastdb -in "$CONTIGS" -dbtype nucl -out "$OUTDIR/.contigdb" >/dev/null
        blastn -query "$QUERY" -db "$OUTDIR/.contigdb" \
            -outfmt '6 qseqid qlen sseqid pident length sstart send bitscore' 2>/dev/null \
            > "$OUTDIR/.query_hits.tmp" || true
        {
            printf 'expected_seq\tquery_len\tbest_contig\tpident\taln_len\tpct_recovered\tverdict\n'
            awk -F'\t' '{ if ($8 > best[$1]) { best[$1] = $8; line[$1] = $0 } ; qlen[$1] = $2 }
                END { for (q in line) print line[q] }' "$OUTDIR/.query_hits.tmp" \
            | while IFS=$'\t' read -r q ql sid pid alen ss se bs; do
                pct=$(awk -v a="$alen" -v l="$ql" 'BEGIN { printf "%.1f", l ? 100 * a / l : 0 }')
                verdict=$(awk -v p="$pct" -v i="$pid" 'BEGIN {
                    if (p >= 95 && i >= 99) print "RECOVERED (full length, high identity)"
                    else if (p >= 95) print "recovered, identity below 99% -- check for mutations"
                    else if (p >= 50) print "PARTIAL -- fragmented or incompletely assembled"
                    else print "POOR -- only a fragment found" }')
                printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$q" "$ql" "$sid" "$pid" "$alen" "$pct" "$verdict"
            done
            # Queries with no hit at all
            grep '^>' "$QUERY" | sed 's/^>//' | awk '{ print $1 }' | while read -r q; do
                awk -F'\t' -v q="$q" 'BEGIN { f = 1 } $1 == q { f = 0; exit } END { exit f }' "$OUTDIR/.query_hits.tmp" \
                    || printf '%s\t-\t-\t-\t0\t0.0\tNOT FOUND in the unmapped-read assembly\n' "$q"
            done
        } > "$QUERY_TABLE"
        rm -f "$OUTDIR/.query_hits.tmp" "$OUTDIR/.contigdb".*
    fi

    if [[ -n "$KRAKEN_DB" && "$N_CONTIGS" -gt 0 ]]; then
        kraken2 --db "$KRAKEN_DB" --threads "$THREADS" \
            --report "$OUTDIR/kraken2_unmapped_contigs.report" \
            --output "$OUTDIR/kraken2_unmapped_contigs.tsv" "$CONTIGS"
    fi
fi

echo "[$TOTAL_STEPS/$TOTAL_STEPS] Writing summary..." >&2
SUMMARY="$OUTDIR/unmapped_assembly_summary.tsv"
{
    printf 'contigs_fasta\t%s\n' "$CONTIGS"
    printf 'unmapped_reads_r1\t%d\n' "$N_R1"
    printf 'unmapped_reads_singletons\t%d\n' "$N_S"
    printf 'spades_mode\t%s\n' "$([[ "$CAREFUL" -eq 1 ]] && echo 'default + --careful' || echo default)"
    printf 'min_contig_bp\t%s\n' "$MIN_CONTIG"
    awk -F'\t' 'NR > 1 { n++; t += $2; if ($2 > max) max = $2 }
        END {
            printf "contigs_kept\t%d\n", n
            printf "total_length_bp\t%d\n", t
            printf "largest_contig_bp\t%d\n", max
        }' "$CONTIG_TABLE"
    if [[ -n "$NOVEL_TABLE" && -s "$NOVEL_TABLE" ]]; then
        printf 'contigs_novel_vs_reference\t%d\n' "$(awk -F'\t' 'NR > 1 && $8 ~ /^NOVEL/' "$NOVEL_TABLE" | wc -l)"
        printf 'novel_contig_table\t%s\n' "$NOVEL_TABLE"
    else
        printf 'reference_comparison\tNOT RUN (no -r reference)\n'
    fi
    if [[ -n "$QUERY_TABLE" && -s "$QUERY_TABLE" ]]; then
        printf 'expected_seqs_recovered\t%d/%d\n' \
            "$(awk -F'\t' 'NR > 1 && $7 ~ /^RECOVERED/' "$QUERY_TABLE" | wc -l)" \
            "$(grep -c '^>' "$QUERY")"
        printf 'expected_seq_table\t%s\n' "$QUERY_TABLE"
    else
        printf 'expected_sequence_check\tNOT RUN (no -q FASTA)\n'
    fi
    if [[ -n "$KRAKEN_DB" ]]; then
        printf 'kraken2_top_species\t%s\n' \
            "$(awk -F'\t' '$4 == "S" { gsub(/^ +/, "", $6); printf "%s%% %s\n", $1 + 0, $6 }' \
                "$OUTDIR/kraken2_unmapped_contigs.report" 2>/dev/null \
                | sort -rn | head -n 5 | paste -sd ';' - )"
    else
        printf 'contamination_screen\tNOT RUN (no -k Kraken2 database)\n'
    fi
} > "$SUMMARY"

echo "" >&2
echo "Done. Contigs from unmapped reads: $CONTIGS" >&2
echo "  Per-contig table:   $CONTIG_TABLE" >&2
[[ -z "$NOVEL_TABLE" ]] || echo "  vs reference:       $NOVEL_TABLE" >&2
[[ -z "$QUERY_TABLE" ]] || echo "  Expected sequences: $QUERY_TABLE" >&2
[[ -z "$KRAKEN_DB" ]] || echo "  Kraken2 report:     $OUTDIR/kraken2_unmapped_contigs.report" >&2
echo "  Summary:            $SUMMARY" >&2
echo >&2
sed 's/^/    /' "$SUMMARY" >&2
