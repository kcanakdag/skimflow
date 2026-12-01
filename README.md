# skimflow

skimflow is a Nextflow pipeline for genome skims. You give it low-coverage Illumina reads, or long reads, and it assembles the mitogenome, annotates it, builds trees and tells you how good the data were. It was built for animal biodiversity work in the Bleidorn group at the University of Göttingen.

[PIPELINE.txt](PIPELINE.txt) walks through the workflow graph, tools and containers step by step.

## What you get

For each sample, skimflow:

- trims the reads with fastp and keeps its QC reports;
- estimates genome size and sequencing coverage with RESPECT;
- assembles the reads with MEGAHIT, or with Flye for long reads;
- assembles the mitogenome with GetOrganelle and annotates it with MitoZ and MITOS2;
- scores the assembly with BUSCO.

Across all samples, it:

- pools each mitochondrial gene into one FASTA file, so `COX1.fasta` holds the COX1 of every sample;
- builds mitochondrial trees from those genes with MAFFT, trimAl and IQ-TREE;
- builds a nuclear tree from the single-copy BUSCO genes, when the data are deep enough;
- writes one metrics table with a row per sample (`summary/skimflow_metrics.csv`);
- collects everything into a one-page MultiQC report.

The RESPECT estimate is a quality indicator in the report. A poor estimate does not stop the later steps.

## Quick start

### On your own machine

```bash
# 1. build the RESPECT container and fetch the test reads (once)
podman build -t local/respect:0.2 -f containers/respect/Containerfile containers/respect
./scripts/fetch_test_data.sh --manifest assets/test_manifest.tsv

# 2. get a free academic Gurobi WLS licence from https://www.gurobi.com/academia/
#    and save it as ~/gurobi.lic

# 3. run
nextflow run . -profile test,podman
```

Docker and Apptainer work the same way: `-profile test,docker` or `-profile test,apptainer`.

The `test` profile runs five annelid skims subsampled from ENA (`assets/test_manifest.tsv`). For a faster check with one sample, use `-profile smoke,podman`. It runs a subsampled fish skim (DRR148567), which `./scripts/fetch_test_data.sh` downloads when called with no arguments. The smoke profile also switches MitoZ to the Chordata clade and genetic code 2.

### On the GWDG cluster

Log in to GWDG first. SCC users use `glogin-p3`. NHR users use `glogin` for standard96, or `glogin-p2` for standard96s.

```bash
ssh u<youruser>@glogin-p3.hpc.gwdg.de
```

RESPECT needs your Gurobi licence. Save it as `~/gurobi.lic` and make it private:

```bash
chmod 600 ~/gurobi.lic
```

The pipeline mounts the licence into the RESPECT container at run time and never copies it into the image. If your licence is somewhere else, pass `--gurobi-lic /path/to/gurobi.lic`. Runs with `--skip-respect` need no licence, and neither do long-read runs.

The fastest start is a one-liner. It clones or updates the repo in your home directory, then starts the run. Use absolute paths for your FASTQ and CSV files so the cluster can find them.

One sample, no samplesheet:

```bash
curl -fsSL https://raw.githubusercontent.com/kcanakdag/skimflow/main/bootstrap_gwdg.sh \
    | bash -s -- --r1 /path/to/sample_R1.fastq.gz --r2 /path/to/sample_R2.fastq.gz
```

The sample name comes from the R1 file name, so `Pmisa_R1.fastq.gz` becomes `Pmisa`. Set it yourself with `--sample-id`. Leave out `--r2` for single-end reads.

Several samples, with a samplesheet:

```bash
curl -fsSL https://raw.githubusercontent.com/kcanakdag/skimflow/main/bootstrap_gwdg.sh \
    | bash -s -- --input my_samplesheet.csv
```

If you already have the repo, run the launcher from inside it:

```bash
cd ~/projects/skimflow
./scripts/run_gwdg.sh --r1 /path/to/sample_R1.fastq.gz --r2 /path/to/sample_R2.fastq.gz \
    --sample-id sample_name
```

For real data, add two flags. `--submit` runs the Nextflow head as a Slurm job, because the login node can kill a long-running head when it uses too much memory. `--prepull` downloads every container image once, inside a compute-node job, before the run starts.

NHR users add their partition, for example `--partition standard96`. SCC users have only one CPU partition, `scc-cpu`. It allows 49 nodes at once across all SCC accounts, so jobs can sit in `PENDING` for a while. If the Nextflow head runs out of time while it waits, submit the same command again with `-- -resume`. Finished tasks are cached and do not run again.

Settings you use every time, such as `GUROBI_LIC` or `KRAKEN2_DB`, can go in a `.env` file:

```bash
cp .env.example .env
$EDITOR .env
set -a; source .env; set +a
```

`./scripts/run_gwdg.sh --help` lists every option.

## Samplesheet

For one sample, `--r1` and `--r2` are enough. For several samples, write a CSV with one row per sample:

```
sample_id,fastq_1,fastq_2,species_id,expected_genome_size_bp
demo,test_data/demo_R1.fastq.gz,test_data/demo_R2.fastq.gz,Bostrychus_sinensis,1000000000
```

- `sample_id` names the output files. It may contain only letters, digits, `_` and `-`, and each one must be unique.
- Leave `fastq_2` empty for single-end reads.
- `species_id` is optional. It labels the gene FASTAs and the tree tips. When it is blank, the sample id is used.
- `expected_genome_size_bp` is optional. If you give it, the report shows it next to RESPECT's estimate so you can compare the two.
- `mito_seed` is an optional column. It points to a FASTA that GetOrganelle starts from instead of its default seeds. See [Mitogenome seeds](#mitogenome-seeds).
- A long-read row has a `long_reads` column, and optionally `lr_type`, instead of `fastq_1` and `fastq_2`.

Relative paths are read from the repo root, not from the folder the CSV is in. Absolute paths, `~/` paths and URLs are used as they are.

`assets/samplesheet_test.csv` is a working example.

## Flags

The GWDG launcher spells flags with dashes (`--sample-id`). Nextflow itself uses underscores (`--sample_id`). Anything after `--` in a `run_gwdg.sh` command goes straight to Nextflow, so use the underscore spelling there.

| GWDG launcher | Nextflow | Meaning |
| --- | --- | --- |
| `--r1 PATH` | `--r1 PATH` | R1 FASTQ for one short-read sample. |
| `--r2 PATH` | `--r2 PATH` | R2 FASTQ. Leave out for single-end reads. |
| `--input CSV` | `--input CSV` | Samplesheet for one or more samples. |
| `--sample-id NAME` | `--sample_id NAME` | Sample name for a direct `--r1` or `--long-reads` run. |
| `--species NAME` | `--species NAME` | Species label for a direct run. |
| `--expected-size BP` | `--expected_size BP` | Expected genome size, shown next to RESPECT's estimate. |
| `--mito-seed FASTA` | `--mito_seed FASTA` | GetOrganelle seed for direct runs and for rows without their own `mito_seed`. |
| `--mito-seed-library FASTA` | `--mito_seed_library FASTA` | One FASTA with seeds for many species. Each sample picks the records that match its name. |
| `--long-reads PATH` | `--long_reads PATH` | One long-read FASTQ. Skips RESPECT and GetOrganelle. |
| `--lr-type nanopore\|pacbio` | `--lr_type nanopore\|pacbio` | Long-read technology. Sets the Flye mode. |
| `--kraken2-db DIR` | `--kraken2_db DIR` | Turns on kraken2 decontamination of short reads. |
| `--mitos2-refdir DIR` | `--mitos2_refdir DIR` | Use MITOS2 reference data you already have. |
| `--skip-respect` | `--skip_respect true` | Skip RESPECT, so no Gurobi licence is needed. |
| `--gurobi-lic PATH` | `GUROBI_LIC=PATH` | Gurobi licence somewhere other than `~/gurobi.lic`. |

Flags that only the GWDG launcher has:

| Flag | Meaning |
| --- | --- |
| `--partition NAME` | Slurm partition. Default `scc-cpu`; NHR users set `standard96` or `standard96s`. |
| `--account ID` | Slurm account. Usually not needed. |
| `--filesystem NAME` | Workspace filesystem. Default `ceph-ssd`. |
| `--workspace-name NAME` | Workspace name. Default `genome-skim`. |
| `--workspace-days N` | How long the workspace lives at first. Default 30 days. |
| `--submit` | Run the Nextflow head as a Slurm job and exit. Its log is `$GWDG_WORKSPACE/head-<jobid>.out`. |
| `--prepull` | Download all container images in a compute-node job before the run. |

Nextflow parameters you are most likely to change:

| Flag | Meaning |
| --- | --- |
| `--outdir DIR` | Where results go. Default `results/` in the repo, or `$GWDG_WORKSPACE/results` on GWDG. |
| `--save_trimmed_reads` | Also keep fastp's trimmed FASTQs. Off by default because they are large. |
| `--respect_container IMAGE` | RESPECT image or `.sif` file. Default `local/respect:0.2`. |
| `--respect_strict true` | Fail when RESPECT gives no estimate. By default it warns and carries on. |
| `--respect_max_forks N` | RESPECT tasks at the same time. Default 2, because the academic licence refuses a third session. |
| `--respect_licence_retries N` | How often a task waits 5 minutes and retries after Gurobi refused it. Default 6. |
| `--busco_lineage NAME` | BUSCO lineage. Default `metazoa_odb10`; `lophotrochozoa_odb12` suits annelids. |
| `--busco_db DIR` | BUSCO download you already have. |
| `--organelle_type NAME` | GetOrganelle target. Default `animal_mt`. |
| `--organelle_db DIR` | GetOrganelle database you already have. |
| `--mito_self_seed false` | Do not search the sample's own assembly for a seed. On by default. |
| `--mito_seed_ref FAA` | Proteins used in that search. Default `assets/mito_pcg_annelida.faa`. |
| `--mito_seed_gencode N` | Genetic code for that search. Default 5; use 2 for vertebrates. |
| `--mito_keep_all_reads false` | Let GetOrganelle drop reads to reach its target coverage. By default it keeps all reads. |
| `--mitoz_clade NAME` | MitoZ clade. Default `Annelida-segmented-worms`. |
| `--mitoz_genetic_code N` | MitoZ genetic code. Default 5. |
| `--mitos2_genetic_code N` | MITOS2 genetic code. Default 5. |
| `--mitos2_refseqver NAME` | MITOS2 reference version. Default `refseq89m`. |
| `--mitos2_extra_args STR` | Extra flags for `runmitos`. Default `--noplots`. |
| `--mitogenome_topology auto\|linear\|circular` | Topology hint for MitoZ and MITOS2. Default `auto`. |
| `--flye_mode FLAG` | Flye mode, for example `--nano-raw` or `--pacbio-hifi`. |
| `--filtlong_min_length N` | Shortest long read Filtlong keeps. Default 1000. |
| `--filtlong_keep_percent N` | Share of long reads Filtlong keeps. Default 90. |
| `--megahit_preset NAME` | MEGAHIT preset. Default `meta-sensitive`. |
| `--skip_phylo` | Build no trees. |
| `--phylo_gene_trees false` | Build only the combined mitochondrial trees, not one per gene. |
| `--phylo_min_taxa_per_gene N` | Leave out genes found in fewer than N samples. Default 4. |
| `--skip_usco` | Skip the nuclear BUSCO tree. |
| `--usco_min_genes N` | Leave out samples with fewer than N complete single-copy BUSCO genes. Default 50. |
| `--usco_min_occupancy F` | Keep a BUSCO gene only if at least this share of samples has it. Default 0.5. |
| `--usco_gene_trees` | Also build one tree per BUSCO gene. Off by default. |
| `--markers_dir DIR` | Build only the nuclear tree, from the `markers/` folder of a finished run. |
| `--mafft_args STR` | MAFFT flags. Default `--auto`. |
| `--trimal_mode NAME` | trimAl method, such as `automated1` (default), `gappyout` or `strict`. |
| `--iqtree_bootstrap N` | IQ-TREE ultrafast bootstrap replicates. Default 1000. |
| `--iqtree_alrt N` | IQ-TREE SH-aLRT replicates. Default 1000. |
| `--iqtree_seed N` | IQ-TREE random seed. Default 12345. The thread count is fixed too, so a re-run gives the same trees. |

## Optional steps

### Long reads

A sample has either short reads or long reads, never both. Long reads go through Filtlong and Flye, and BUSCO scores the result. RESPECT and GetOrganelle work on Illumina k-mers, so long-read samples skip them.

```bash
nextflow run . -profile podman --long_reads reads.fastq.gz --lr_type nanopore
```

`--lr_type` is `nanopore` (the default) or `pacbio`. Nanopore reads use Flye's `--nano-hq` mode, which fits current chemistry. PacBio reads use `--pacbio-raw`. For older nanopore data, set `--flye_mode '--nano-raw'`; for HiFi reads, set `--flye_mode '--pacbio-hifi'`.

Short-read and long-read rows can share one samplesheet. Each row goes to the right assembler.

### Removing contamination with kraken2

This step is off unless you give a kraken2 database. kraken2 classifies the short reads against the database. The reads it cannot classify are kept as the clean set, and everything downstream uses them.

```bash
nextflow run . -profile podman --input my.csv --kraken2_db /path/to/k2_db
```

RESPECT then sees the cleaned reads, which can shift its k-mer counts slightly. For animal samples checked against a mostly microbial database the shift is small. kraken2 loads the whole database into memory, about 17 to 20 GB for the 16 GB index. GWDG nodes have enough.

**Getting a database on GWDG.** Workspaces expire, so keep the database in your permanent project storage under `~/.project/<projectid>/`. Download a prebuilt index once from a login node, which has internet access:

```bash
mkdir -p ~/.project/<projectid>/kraken2_db
cd ~/.project/<projectid>/kraken2_db
# take a current link from https://benlangmead.github.io/aws-indexes/k2
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_16gb_YYYYMMDD.tar.gz
tar -xzf k2_standard_16gb_*.tar.gz && rm k2_standard_16gb_*.tar.gz
```

The Standard 16 GB index is a good default. PlusPF and PlusPFP also cover fungi, protozoa and plasmids, but they are bigger and need more memory. When the folder holds `hash.k2d`, `opts.k2d` and `taxo.k2d`, pass `--kraken2-db ~/.project/<projectid>/kraken2_db`. You can also set `KRAKEN2_DB` in `.env` and stop repeating the flag.

### Mitogenome annotation for other groups

The annotation defaults fit annelids, the thesis taxa. MitoZ uses the `Annelida-segmented-worms` clade, both tools use genetic code 5, and MITOS2 uses `refseq89m`. MitoZ also knows `Chordata`, `Arthropoda`, `Echinodermata`, `Bryozoa`, `Mollusca`, `Nematoda`, `Nemertea-ribbon-worms` and `Porifera-sponges`.

For vertebrates, change the clade and the genetic code:

```bash
nextflow run . -profile podman --input my.csv \
    --mitoz_clade Chordata --mitoz_genetic_code 2 --mitos2_genetic_code 2
```

On GWDG, put the same flags after `--`:

```bash
./scripts/run_gwdg.sh --input my.csv -- \
    --mitoz_clade Chordata --mitoz_genetic_code 2 --mitos2_genetic_code 2
```

MITOS2 downloads its reference data on the first run. To reuse a copy, point `--mitos2_refdir` at a folder that contains `refseq89m/`.

### Trees

Tree building runs by default. Turn it off with `--skip_phylo`.

Each mitochondrial gene is aligned with MAFFT and trimmed with trimAl on its own. Whole mitogenomes are not aligned, because gene order differs between annelids and the control region cannot be aligned. The trimmed genes are then joined into one partitioned alignment, and IQ-TREE builds a maximum-likelihood tree from it. This runs twice: once on nucleotides, with the 13 protein-coding genes and 2 rRNAs, and once on the amino acids of the 13 protein-coding genes. IQ-TREE also builds a tree for each gene unless you set `--phylo_gene_trees false`.

A third tree uses nuclear genes. BUSCO already finds complete single-copy genes in each assembly, and skimflow takes their protein sequences from the BUSCO output. A sample needs at least 50 such genes to take part (`--usco_min_genes`), because with fewer it would add mostly gaps. A gene is kept if at least half of the remaining samples have it (`--usco_min_occupancy`), and at least four of them. These genes go through the same MAFFT, trimAl and IQ-TREE steps, and the tree lands in `phylogeny/usco/`. At about 1x coverage few samples reach 50 genes, so expect this tree from deeper data of roughly 3x or more. Turn it off with `--skip_usco`.

To add the nuclear tree to a run that has already finished, point `--markers_dir` at its `markers/` folder. Only the tree is built:

```bash
nextflow run . -profile gwdg --markers_dir old_run/results/markers \
    --input old_samplesheet.csv --outdir results_usco
```

A tree with fewer than four taxa is skipped and the run goes on. Small or shallow batches therefore still finish. The trees are unrooted, so root them on an outgroup when you read them in FigTree or iTOL.

## Mitogenome seeds

GetOrganelle starts from reads that map to a seed sequence and grows the assembly outward from them. Its default animal seeds are far from many invertebrates at the DNA level. For the pilargid worms in the test set they pick up no real mitochondrial reads at all. For *Synelmis*, none of 9,483 seed reads map to its own published mitogenome, although the skim has about 40x mitochondrial coverage. GetOrganelle then estimates coverage from nuclear reads, throws most reads away to match that estimate, and fails.

skimflow works around this in four ways.

1. **It keeps all reads.** GetOrganelle is told not to subsample, so a wrong coverage estimate cannot throw away the mitochondrial reads. Turn this off with `--mito_keep_all_reads false`.
2. **You can give a seed per sample.** Put a FASTA in the `mito_seed` column, or pass `--mito_seed` for all samples. The seed must come from the same genus or closer, because reads of one pilargid genus map at 0% to the mitogenome of another. A COX1 barcode of the specimen or a close relative is enough. The test sheet seeds the three pilargids with COX1 only (`assets/mito_seeds/`).
3. **You can give a seed library.** This is one FASTA with a record per species, for example COX1 for a whole family. A sample without its own seed uses the records named after its `species_id`. If none match, it tries its `sample_id`, and then every record of its genus. Matching ignores case and treats spaces and underscores alike, so `Syllis okadai` matches `>Syllis_okadai`. Gaps in aligned FASTAs are removed.
4. **Otherwise it finds a seed in the sample's own assembly.** This is on by default (`--mito_self_seed`). A step called `FIND_SEED` searches the sample's MEGAHIT contigs with the 13 mitochondrial proteins of eight annelids (`assets/mito_pcg_annelida.faa`). It drops hits with a stop codon, which are likely nuclear copies, and hits covering less than 30% of the protein. Mitochondrial contigs are much deeper than nuclear ones, and a contaminant's mitogenome is usually shallower than the sample's own. So the deepest clean contig anchors the seed. Other clean contigs join it if they reach at least a fifth of its depth (`--mito_seed_depth_frac`) and add a gene the seed lacks. This follows the seed extraction Mateo developed for the syllid skims. Samples that seed themselves wait for MEGAHIT before GetOrganelle starts.

If none of these gives a seed, GetOrganelle uses its defaults.

The report shows which seed each sample used, in the `Seed` column of the "Mitogenome assembly" table. The value is `default`, `custom:<file>`, `library:<records>` or `self:own_assembly`. The "Mitogenome seed search" table lists the contigs, depths and rejected hits for each self-seeded sample.

## Output

Results go to `--outdir`. That is `results/` in the repo, or `$GWDG_WORKSPACE/results` on GWDG.

```
results/
├── read_qc/                 fastp reports, plus trimmed reads with --save_trimmed_reads
├── decontam/<sample>/       kraken2 clean reads and report, with --kraken2_db
├── genome_size/<sample>/    RESPECT estimates and log
├── long_read_qc/<sample>/   Filtlong-filtered long reads
├── assembly/<sample>/       MEGAHIT or Flye contigs, assembly_stats.tsv and the assembler log
├── mitogenome/<sample>/     GetOrganelle mitogenome and log
├── mitogenome_annotation/   MitoZ and MITOS2 output, plus the shared MITOS2 reference data
├── genes/                   one FASTA per mitochondrial gene across samples, and occupancy.tsv
├── usco/                    nuclear BUSCO genes per sample and per gene
├── phylogeny/{nt,aa,usco}/  alignments, gene trees, combined alignment and species tree
├── markers/<sample>/        BUSCO results
├── summary/                 skimflow_metrics.csv
├── report/                  multiqc_report.html
├── pipeline_report.html     Nextflow resource report
├── pipeline_timeline.html   Nextflow timeline
└── pipeline_trace.txt       CPU, memory and time per task
```

### Mitogenome

`mitogenome/<sample>/<sample>.mito.fasta` is the assembled mitogenome, and it is what MitoZ and MITOS2 annotate. Every short-read sample also gets `<sample>.mito.log.txt`. If the FASTA is missing, read that log. Usually there were too few mitochondrial reads, or GetOrganelle could not settle on one assembly.

`mitogenome/getorganelle_db/` is GetOrganelle's downloaded database. It is shared by all samples.

The annotations are in `mitogenome_annotation/mitoz/<sample>/` and `mitogenome_annotation/mitos2/<sample>/`. MITOS2 writes `<sample>.mitos2.gff` and `<sample>.mitos2.bed`. Each tool also writes a log and a status file. `mitogenome_annotation/mitos2_refdata/` is the downloaded MITOS2 reference data.

### Genes

After MITOS2 annotates a sample, skimflow cuts out its 13 protein-coding genes and its two rRNAs, `16S` and `12S`. It pools each gene across samples into one file. Trees need this layout, and the genes stay useful when a mitogenome is too fragmented to use as a whole.

- `genes/nt/<GENE>.fasta` holds the DNA of one gene, with a record for each sample that has it. Records are named by species. When two samples share a species, the sample id is added to keep the names unique.
- `genes/aa/<GENE>.faa` holds the protein of each protein-coding gene.
- `genes/occupancy.tsv` is a table of genes by samples. Each cell is the gene's length in that sample, or 0 when it is missing. The report shows the same table as "Mito gene occupancy".
- `genes/per_sample/<sample>/` keeps each sample's genes before pooling.

A sample that MITOS2 could not annotate adds no genes, and the run goes on. With near-empty test data `occupancy.tsv` may hold only a header.

### Trees

`phylogeny/` has one folder per sequence type: `nt/` and `aa/` for mitochondrial genes, `usco/` for nuclear BUSCO genes. In each:

- `alignments/<GENE>.aln.fasta` is the MAFFT alignment. `<GENE>.mafft.log` names the strategy MAFFT picked, which you need for a methods section.
- `trimmed/<GENE>.trimmed.fasta` is the trimmed alignment. If trimAl failed on a gene, `<GENE>.trim_fallback.txt` says so and the untrimmed alignment is used.
- `gene_trees/<GENE>.treefile` is the tree for one gene. A gene with fewer than four taxa gets `<GENE>.skipped.txt` instead.
- `supermatrix.fasta` and `partitions.nex` are the combined alignment and its gene boundaries. `concat_stats.tsv` gives the number of taxa, genes and sites.
- `<type>_species.treefile` is the species tree from the combined alignment.
- `<type>.phylo_mqc.tsv` and `<type>_tree_mqc.html` feed the tree sections of the report.

### Metrics table

`summary/skimflow_metrics.csv` has one row per sample. It joins read counts and quality from fastp, RESPECT's genome size and coverage, assembly statistics, mitogenome length, annotation counts, the number of genes recovered and BUSCO scores. A step that was skipped or failed leaves its columns empty. The report shows part of this table as "skimflow per-sample metrics".

## Checking an installation

### Benchmark

`benchmarks/run_benchmark.sh` runs the pipeline on five public annelid skims whose mitogenomes are on GenBank. It prints PASS or FAIL for each check. Run it on a new machine, or after you change a tool version.

```bash
benchmarks/run_benchmark.sh --engine podman      # or docker, apptainer
# on GWDG, inside a Slurm job:
benchmarks/run_benchmark.sh --engine apptainer --profile gwdg --outdir "$(ws_find genome-skim)/benchmark"
```

The script:

1. downloads the test reads into `test_data/`, skipping files it already has;
2. runs the pipeline with no seeds, so every mitogenome comes from self-seeding;
3. compares each mitogenome with its GenBank record using blastn;
4. checks coverage, identity, gene count, number of pieces and length against `benchmarks/expected.tsv`, and the trees against `benchmarks/expected_splits.tsv`.

It exits with 0 only when every check passes. The report is `<outdir>/benchmark_checks.txt`, and the per-sample comparison is `<outdir>/validation.tsv`. The default outdir is `results_benchmark/`. Without a Gurobi licence RESPECT is skipped, which the checks do not need. The thresholds sit a little below the reference run. Small differences between machines pass, but a lost gene or a broken assembly fails.

### Coverage titration

`benchmarks/run_titration.sh` answers the question of how much sequencing is enough. It takes one deep sample and down-samples it with rasusa to a ladder of coverages, with several random seeds per level. It runs the pipeline at every level and collects the metrics rows into one `titration.csv`.

```bash
benchmarks/run_titration.sh \
    --r1 /path/to/highcov_R1.fastq.gz \
    --r2 /path/to/highcov_R2.fastq.gz \
    --genome-size <est_bp> \
    --coverages 0.05,0.1,0.25,0.5,1,2,5 --seeds 3 --engine podman \
    --organelle-db results/mitogenome/getorganelle_db \
    --busco-db results/markers/busco_downloads \
    -- -resume
```

Pass the two database folders and `-- -resume`, or every level downloads the databases again. `--genome-size` is the sample's RESPECT estimate or a published value. `titration.csv` records both the coverage you asked for and the coverage rasusa reached. A level deeper than the input gets a warning, and a level that fails is skipped. On GWDG, run it inside a Slurm job with `--engine apptainer --profile gwdg --outdir $(ws_find genome-skim)/titration`.

The thesis titration used the first million read pairs of the Bleidorn lab's *Proceraea misakiensis* skim (`Pmisa_R{1,2}.cleaned.fastq.gz`), taken with `head`, with `--genome-size 1200000000`. These reads are not public and not in the repo.

### Unit tests

The helper scripts in `bin/` have unit tests that need only the Python standard library:

```bash
python3 -m unittest discover -s tests -t .
```

## Tools

| Step | Tool |
| --- | --- |
| Read QC | fastp |
| Decontamination, optional | kraken2 |
| Genome size and coverage | RESPECT (Sarmashghi et al. 2021, PLOS Comput Biol), needs a Gurobi licence |
| Short-read assembly | MEGAHIT |
| Long-read QC and assembly | Filtlong, Flye |
| Mitogenome | GetOrganelle |
| Mitogenome annotation | MitoZ, MITOS2 |
| Gene extraction | scripts in `bin/` |
| Alignment and trimming | MAFFT, trimAl |
| Trees | IQ-TREE |
| Nuclear markers | BUSCO |
| Report | MultiQC |

Every step runs in a container under Podman, Docker or Apptainer. Conda is not needed.

### Changes from the original brief

- **MEGAHIT instead of SPAdes.** MEGAHIT needs much less memory and time on skims of genomes up to about 1 Gbp. That matters on shared cluster nodes.
- **No separate KMC step.** RESPECT counts k-mers itself with Jellyfish.
- **No FastQC.** fastp writes its own QC reports, and MultiQC collects them.
- **No BLAST+ marker search.** BUSCO covers nuclear genes, and MitoZ and MITOS2 cover mitochondrial genes.
- **fastp runs with its defaults.** It finds adapters itself and filters by quality and length at its own thresholds.

### Limitations

- BUSCO 6.0.0 runs against `metazoa_odb10` by default. Use `--busco_lineage lophotrochozoa_odb12` for annelids, and keep one lineage for every sample you compare.
- BUSCO's per-gene files are packed into `markers/<id>/<id>_busco/run_<lineage>/details.tar.gz`, because about 1,500 small files per sample would eat into cluster file-count quotas. The nuclear tree is built from this archive, so keep it if you want to rebuild the tree with `--markers_dir`.
- Nuclear rDNA (18S, 28S) is not extracted.
- Trees are unrooted.
- Without a close seed, GetOrganelle can miss the mitogenome of divergent taxa even at good coverage. See [Mitogenome seeds](#mitogenome-seeds). A seed from a published mitogenome of the same species makes that sample's assembly partly reference-guided.
- A gene found in fewer than four samples is left out of the combined tree, and the log says which.

## License

MIT. The `LICENSE` file has not been added yet.

## Citation

If skimflow helps your work, please cite the tools it runs and link this repository.
