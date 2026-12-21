# Runbook — krimo39 / krimo70 (*Komagataella phaffii* GS115 production strains)

Assembly of two genome-edited *K. phaffii* strains, run from the operator's own
machine. Goal: **the engineered modifications must survive into the final
sequence.** Read "Why the consensus is not the answer" before trusting any output.

---

## 0. Which command line

These are bash scripts driving bioconda tools. Bioconda publishes **Linux builds
only** — there are no Windows builds of bwa, samtools, SPAdes or BUSCO.

| Shell | Usable? |
|---|---|
| **WSL2 (Ubuntu) bash** | **Yes — use this on Windows** |
| Native Linux / macOS bash | Yes |
| PowerShell / CMD | No — bash scripts, Linux-only tools |
| Git Bash / MSYS2 | No — bash runs, but the tools have no Windows builds |

Resource floor for a 9.2 Mb genome at ~100×: **≥ 16 GB RAM, ≥ 50 GB free disk,
4+ cores.** SPAdes on yeast needs noticeably more memory than on a bacterium.
In WSL2, cap memory in `%UserProfile%\.wslconfig` and lower `-t` / `-M` if
`samtools sort` reports "couldn't allocate memory".

### Environments

Two environments, because solving the mapping and assembly tool sets together
lets conda fall back to a broken bcftools 1.9.

```bash
mamba env create -f environment_mapping.yml      # bwa, samtools, bcftools, fastp, kraken2
mamba env create -f environment_denovo_yeast.yml # SPAdes, QUAST, BUSCO, seqtk  (NOT unicycler)
mamba install -n denovo-yeast -c conda-forge biopython   # for indel_report.py
```

Use `environment_denovo_yeast.yml`, **not** `environment_denovo.yml` — see §4.

| Script | Environment |
|---|---|
| `map_call_consensus.sh` | `mapping` |
| `denovo_assembly.sh` | `denovo-yeast` |
| `indel_report.py` | `denovo-yeast` (needs biopython) |
| `fastani_*.sh`, `mashtree_tree.sh` | `denovo-yeast` + those tools |

---

## 1. What changes because this is a yeast, not a Bacillus

The scripts were written for *Bacillus paralicheniformis*. Three defaults are
wrong for *K. phaffii* and **two of them are silent failures**.

| Setting | Script default | Use for *K. phaffii* | How |
|---|---|---|---|
| Genome size | — | `9216378` | `-g 9216378` |
| BUSCO lineage | `bacillales_odb10` | a *saccharomycetes* set | `-l <name>` (§4) |
| Assembler | Unicycler if installed | **SPAdes** | omit unicycler from the env (§4) |
| Ploidy | `--ploidy 1` | correct as-is — GS115 is haploid | no change |
| QUAST mode | prokaryotic gene finding | `--eukaryote` | optional patch (§4) |
| Kraken2 DB | any | **must contain fungi** | `-k`/`-K` a PlusPF/PlusPFP DB |

**Kraken2 is the easiest one to get wrong.** The Standard database holds
archaea, bacteria, viral, human and UniVec — *no fungi*. Screening a yeast
against it returns a huge "unclassified" fraction that looks like catastrophic
contamination and is nothing of the kind. Use **PlusPF** or **PlusPFP**
(protozoa + fungi), or skip the screen and let the summary record it as NOT RUN.

---

## 2. Reference genome

The parent is **GS115**, so map against GS115 — not CBS7435. GS115 is a
mutagenised derivative of CBS7435 and differs from it at ~69 sites; using
CBS7435 would inject those 69 background differences into every variant list
before a single engineered edit is counted.

```bash
# RefSeq GS115, 4 chromosomes, 9,216,378 bp
datasets download genome accession GCF_000027005.1 --include genome
unzip ncbi_dataset.zip
cat ncbi_dataset/data/GCF_000027005.1/*.fna > ref/Kphaffii_GS115.fasta
grep -c '^>' ref/Kphaffii_GS115.fasta     # expect 4 (+1 if mitochondrion included)
```

Check the record count. If the mitochondrial genome (~35 kb) is absent, every
mitochondrial read becomes an "unmapped" read and inflates the unmapped
fraction — note it rather than chasing it as contamination.

**If an in-house assembly of the unedited parent of these two strains exists,
use that instead.** Against GS115 the edits compete with every accumulated
difference of the production lineage; against the true parent the edits are
very nearly the only differences, which is the whole game here.

---

## 3. Extract and verify the data

Untrusted archive — extract into its own empty directory.

```bash
mkdir -p raw && tar -xvf krimo_samples.tar -C raw
find raw -name '*.fastq.gz' -o -name '*.fq.gz' | sort
md5sum -c raw/**/MD5.txt 2>/dev/null || echo "no checksum file shipped"

# Confirm each sample's R1/R2 and read count before anything else
for s in krimo39 krimo70; do
  for r in 1 2; do
    f=$(find raw -name "*${s}*_${r}.f*q.gz" | head -1)
    echo "$s R$r: $f  reads=$(( $(zcat "$f" | wc -l) / 4 ))"
  done
done
```

R1 and R2 read counts must match exactly. Run each sample separately end to end;
never pool them.

---

## 4. The two script changes you need

### a) Force SPAdes instead of Unicycler

`denovo_assembly.sh` picks the assembler by what is on `PATH`:

```bash
if command -v unicycler ...; then ASSEMBLER="unicycler"
elif command -v spades.py ...; then ASSEMBLER="spades"
```

Unicycler describes itself as *"an assembly pipeline for bacterial genomes"*. It
assumes a small number of circular replicons and will fight a 4-chromosome
eukaryotic genome. There is no flag to override the choice, so the fix is to
keep unicycler out of the environment and let the script fall back to SPAdes:

```yaml
# environment_denovo_yeast.yml
name: denovo-yeast
channels: [conda-forge, bioconda]
dependencies:
  - seqtk
  - fastp
  - spades          # no unicycler: see RUNBOOK §4
  - quast
  - setuptools
  - busco>=5
  - kraken2
  - biopython
```

(The alternative is a real `-A spades|unicycler` flag on the script — ask if you
want that patch instead of the environment workaround.)

**Verified.** This fallback was tested against the real script with Unicycler
removed from `PATH`: the script reported `[3/5] Running spades...` and wrote
`assembly/contigs.fasta`. The workaround does what it claims.

### b) BUSCO lineage name depends on your BUSCO version

BUSCO 5 ships `*_odb10` sets; BUSCO 6.1 defaults to `odb12.2`. Do not guess:

```bash
conda activate denovo-yeast
busco --version
busco --list-datasets | grep -i saccharomyc
```

Use whatever that prints (`saccharomycetes_odb10`, `saccharomycetes_odb12`, …)
as `-l`. Passing a name your BUSCO does not have fails the QC step, and the
script's `bacillales_odb10` default is wrong regardless.

**BUSCO needs internet access** at run time: it fetches the lineage from
`busco-data.ezlab.org` / `busco-data2.ezlab.org` on first use. If your machine
is behind a restrictive proxy, pre-download the lineage and pass
`--offline --download_path <dir>` (the script does not forward those flags, so
either patch it or run BUSCO separately). Note that BUSCO failing this way is
the *last* step of `denovo_assembly.sh` — the assembly, contig table and QUAST
report are already written and valid at that point, so do not re-run the whole
script to recover from it.

---

## 5. Step 1 — reference-based mapping

```bash
conda activate mapping

for s in krimo39 krimo70; do
  bash scripts/map_call_consensus.sh \
    -r ref/Kphaffii_GS115.fasta \
    -1 raw/${s}_1.fastq.gz \
    -2 raw/${s}_2.fastq.gz \
    -o results/${s}/${s}_vs_GS115 \
    -t 4 -M 512M \
    -q 20 -d 10 -k 1 -m 20 -b 20 -D 2000
done
```

Parameter notes for this project:

- `-k 1` — mask only zero-coverage bases. **Do not raise this.** A deleted locus
  shows up as a zero-coverage block, and that block is your knockout evidence.
- `-m 20` excludes multi-mapping reads. A multi-copy integrated cassette has
  repeated sequence; expect its own coverage to be ragged under this filter.
- `-D 2000` is fine unless a cassette is present at very high copy number.
- `-t`/`-M`: sort uses roughly `t × M`. On a 16 GB WSL2 box, `-t 4 -M 512M`
  is safe.

What matters in the output:

| File | Why |
|---|---|
| `*.unmapped_{1,2,single}.fastq.gz` | **The engineered sequence lives here.** Input to §7. |
| `*.low_coverage.bed` | Zero-coverage blocks = candidate deletions/knockouts |
| `*.depth.tsv` | Copy number of integrated cassettes, by depth ratio |
| `*.coverage_summary.tsv` | Breadth, masked bases, unmapped read count |
| `*.filtered.vcf.gz` | Small variants only (SNPs, short indels) |
| `*.consensus.fasta` | **See the warning below** |

### Why the consensus is **not** the answer

`bcftools consensus` substitutes called variants onto the reference backbone. It
**cannot introduce sequence absent from that backbone.** A heterologous
expression cassette — promoter, gene of interest, selection marker — does not
exist anywhere in GS115, so it cannot appear in `*.consensus.fasta`. The
consensus is "GS115 with SNPs applied", not your production strain.

This is not hypothetical: the *B. paralicheniformis* methods document in this
repo records exactly this failure, where a biosynthetic gene cluster could not
be recovered because the mapping reference lacked it. The remedy noted there —
reassembly of the unmapped reads — is §7 below.

**Do not submit, annotate or report `*.consensus.fasta` as the genome of an
edited strain.**

---

## 6. Step 2 — account for the structural changes

`indel_report.py` exists for precisely this gap. Run it on the BAM from §5.

```bash
conda activate denovo-yeast

for s in krimo39 krimo70; do
  python scripts/indel_report.py report \
    -a results/${s}/${s}_vs_GS115.sorted.bam \
    -r ref/Kphaffii_GS115.fasta \
    -o results/${s}/${s}_structural \
    --min-sv-size 50 \
    --min-clip 30 \
    --min-support 3 \
    --min-depth 10
done
```

**`--min-clip 30`, not the default 100.** The default was tuned for long reads.
A 150 bp Illumina read cannot carry a 100 bp soft-clip and still align
usefully, so the default hides nearly every insertion junction. At 30 bp you
see the clip clusters that mark where a cassette joins the genome.

Read the report for:
- **large deletions** → excised regions, marker removal, knockouts
- **insertion junctions / soft-clip clusters** → integration sites
- **uncovered reference blocks** → cross-check against `*.low_coverage.bed`

Soft-clip clusters at a locus are the signature of inserted sequence that bwa
could not place. Their coordinates are your integration sites.

---

## 7. Step 3 — recover the engineered sequence from the unmapped reads

This step is not in the repo and is the one that actually preserves the
modification. Assemble the reads that did not match GS115:

```bash
conda activate denovo-yeast

for s in krimo39 krimo70; do
  spades.py --isolate \
    -1 results/${s}/${s}_vs_GS115.unmapped_1.fastq.gz \
    -2 results/${s}/${s}_vs_GS115.unmapped_2.fastq.gz \
    -s results/${s}/${s}_vs_GS115.unmapped_single.fastq.gz \
    -o results/${s}/unmapped_asm -t 4 -m 16
done
```

Contigs here are, in order of likelihood: your integrated construct, vector
backbone, mitochondrial sequence if the reference lacked it, and contamination.
Resolve which is which in §9.

---

## 8. Step 4 — whole-genome de novo assembly

The authoritative sequence for an edited strain. Only this places the edits in
genomic context with their junctions.

```bash
conda activate denovo-yeast

for s in krimo39 krimo70; do
  bash scripts/denovo_assembly.sh \
    -1 raw/${s}_1.fastq.gz \
    -2 raw/${s}_2.fastq.gz \
    -g 9216378 \
    -o results/${s}/denovo \
    -x 100 \
    -t 4 \
    -l <saccharomycetes set from §4b> \
    -r ref/Kphaffii_GS115.fasta
done
```

- `-g 9216378` only scales the downsampling fraction; it does not need to match
  your strain's true (slightly larger) genome.
- `-x 100` is ample for SPAdes. Keep the default seed so R1/R2 stay paired.
- `-r` gives QUAST a reference comparison. **Expect the cassette to appear as
  "unaligned" against GS115 — that is the edit, not an error.**
- Add `-k <PlusPF_db>` only with a fungi-containing database (§1).

Confirm from the log that it reports `spades`, not `unicycler`. Then check
`assembly_qc_summary.tsv`: total length near 9.2–9.5 Mb, GC ≈ 41%, and BUSCO
completeness high. Low BUSCO here means a real assembly problem; low BUSCO with
`bacillales_odb10` means you used the wrong lineage.

`contigs_length_gc_depth.tsv` is the copy-number readout: a contig at several
times median depth is a multi-copy integration.

---

## 9. Step 5 — confirm the modifications are preserved (your machine, your sequences)

Your cassette sequences and coordinates stay local; these commands never send
them anywhere.

```bash
conda activate denovo-yeast
mamba install -n denovo-yeast -c bioconda blast minimap2

for s in krimo39 krimo70; do
  makeblastdb -in results/${s}/denovo/assembly/contigs.fasta -dbtype nucl \
              -out results/${s}/contigdb

  # Each designed element must be found full-length at ~100% identity
  blastn -query my_edits/expected_constructs.fasta \
         -db results/${s}/contigdb \
         -outfmt '6 qseqid sseqid pident length qlen qstart qend sstart send evalue' \
         -perc_identity 95 \
    | sort -k1,1 -k4,4nr > results/${s}/edits_in_denovo.tsv

  # Same against the unmapped-read assembly (§7)
  makeblastdb -in results/${s}/unmapped_asm/contigs.fasta -dbtype nucl \
              -out results/${s}/unmappeddb
  blastn -query my_edits/expected_constructs.fasta -db results/${s}/unmappeddb \
         -outfmt '6 qseqid sseqid pident length qlen sstart send' \
    > results/${s}/edits_in_unmapped.tsv
done
```

Acceptance criteria per designed element:

1. `length` ≈ `qlen` and `pident` ≈ 100 — present and intact, not a fragment.
2. Found on a contig that also carries flanking genomic sequence — proves the
   integration junction assembled, not a free-floating plasmid read.
3. Intended deletions: **absent** from the de novo contigs *and* present as a
   zero-coverage block in `*.low_coverage.bed` at the expected coordinates.
4. Integration site from §6's soft-clip clusters matches the designed locus.

For intended deletions, confirm the junction directly:

```bash
samtools faidx ref/Kphaffii_GS115.fasta <chr>:<start-500>-<end+500> \
  > /tmp/expected_junction_region.fa
minimap2 -x asm5 results/${s}/denovo/assembly/contigs.fasta \
  /tmp/expected_junction_region.fa | less
```

A partial or absent BLAST hit for an element you know was inserted means the
assembly lost it — raise coverage (`-x 200`), or check whether the element is
repetitive enough that short reads cannot span it. Report that as a limitation;
do not report the consensus as if it contained the edit.

---

## 10. Order of operations

```
extract + verify (§3)
        ↓
map_call_consensus.sh  (§5, env: mapping)
        ↓
   ┌────┴─────────────────────┐
indel_report.py (§6)    unmapped-read assembly (§7)
        │                     │
        └────┬────────────────┘
denovo_assembly.sh (§8, env: denovo-yeast)
        ↓
verify edits locally (§9)
```

Do not run the two samples concurrently on a 16 GB machine; SPAdes will exhaust
memory. Run krimo39 to completion, then krimo70.

## 11. What to report

- **Genome sequence:** the de novo assembly (§8), *not* the consensus.
- **Background variation vs. GS115:** `*.filtered.vcf.gz` (§5).
- **Structural changes:** `indel_report.py` output (§6).
- **Engineered elements:** the §9 table, with length and identity per element.
- **Limitations:** state whether the contamination screen ran with a
  fungi-containing database, and whether any designed element was recovered
  only partially.
