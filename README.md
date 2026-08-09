# Phylogenetic Analysis Nextflow Pipeline

A Nextflow workflow for downloading nucleotide sequences from GenBank, aligning them, and building phylogenetic trees with RAxML and IQ-TREE.

> **BOLD support is currently disabled.** BOLD's v3 public API has been decommissioned; its replacement requires an api-key that isn't available (see [BOLD support status](#bold-support-status) below). `--source bold` and `--source both` fail immediately with a clear error. `--source genbank` (the default) is unaffected.

## Pipeline Overview

The workflow performs the following steps:
1. **Download** - Retrieves nucleotide sequences from GenBank via keyword search (`--source genbank`, the only currently supported source)
2. **Align** - Aligns sequences using MAFFT
3. **Trim** - Trims the alignment using trimAl
4. **Tree** - Builds phylogenetic trees using **RAxML** and **IQ-TREE** in parallel from the same trimmed alignment

## Requirements

### Software Dependencies

(see below for installation with Conda)

- Nextflow (>= 21.04)
- NCBI Entrez Direct utilities (`esearch`, `efetch`) — required for `--source genbank`
- MAFFT
- trimAl
- RAxML (`raxmlHPC`)
- IQ-TREE >= 3 (`iqtree3`)

### Installation

#### Clone the repo
```bash
~/Github
git clone https://github.com/romainstuder/phylo-pipeline.git
cd phylo-pipeline/
```

#### Option 1: Using Conda (Recommended)
```bash
brew install miniconda
```

```bash
conda env create -f environment.yml
conda activate phylo_pipeline
```

> If this is your first time using conda, run `conda init` once beforehand (then open a new terminal, or `source ~/.zshrc`/`source ~/.bashrc` as above) — otherwise `conda activate` fails with `CondaError: Run 'conda init' before 'conda activate'`, since `conda init` only takes effect in shells started (or reloaded) after it runs.

Or without the environment file:
```bash
conda create -n phylo -c bioconda -c conda-forge nextflow entrez-direct mafft trimal raxml "iqtree>=3"
conda activate phylo
```

#### Option 2: Manual Installation
Install each tool individually following their respective documentation, then run with `-profile standard` (default).

#### Option 3: Docker
```bash
nextflow run main.nf -profile docker
```
Requires a container image providing all of the above tools; update the `process.container` value in `nextflow.config` to point at one.

## Usage

### Basic Usage (GenBank, default keyword)
```bash
nextflow run main.nf
```

### Custom Keyword Search
```bash
nextflow run main.nf --keyword "COI[Gene] AND Trichoptera[Organism]" --max_seqs 10
```

### With Conda Profile
```bash
nextflow run main.nf -profile conda --keyword "16S ribosomal RNA[Title] AND Trichoptera[Organism]"
```

## Parameters

| Parameter                | Default                               | Description                                                                                             |
| ------------------------ | ------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `--source`               | `genbank`                             | Sequence source: only `genbank` is currently supported (`bold`/`both` error out)                        |
| `--keyword`              | `COI[Gene] AND Trichoptera[Organism]` | GenBank search term                                                                                     |
| `--bold_taxon`           | *(empty)*                             | Unused while BOLD support is disabled                                                                   |
| `--bold_marker`          | *(empty)*                             | Unused while BOLD support is disabled                                                                   |
| `--max_seqs`             | `50`                                  | Maximum number of sequences to download                                                                 |
| `--outdir`               | `results`                             | Output directory                                                                                        |
| `--run_beast`            | `false`                               | Set `true` to run the optional Bayesian (BEAST) branch after trimming                                   |
| `--beast_xml`            | *(empty)*                             | Path to a BEAUTi-generated BEAST XML referencing the trimmed alignment (required if `--run_beast true`) |
| `--beast_chains`         | `2`                                   | Number of independent MCMC chains, combined afterwards with LogCombiner                                 |
| `--beast_burnin`         | `5000000`                             | Generations discarded as burn-in by LogCombiner                                                         |
| `--jmodeltest_schemes`   | `3`                                   | Number of substitution schemes for jModelTest                                                           |
| `--jmodeltest_gamma_cat` | `6`                                   | Number of gamma rate categories for jModelTest                                                          |

## Output Structure

```
results/
├── sequences/
│   └── genbank_sequences.fasta   # Downloaded from GenBank
├── alignment/
│   └── aligned.fasta             # MAFFT alignment
├── trimmed/
│   └── trimmed.fasta             # Trimmed alignment
├── tree/
│   ├── RAxML_*                   # RAxML tree files (best tree, bootstraps, bipartitions, ...)
│   └── iqtree_*                  # IQ-TREE tree files (.treefile, .iqtree report, .log, ...)
├── beast/                        # Only present when --run_beast true
│   ├── jmodeltest/
│   │   └── jmodeltest_results.txt   # Model selection report (informs the --beast_xml model choice)
│   ├── runs/
│   │   └── chain<N>_*.log/.trees    # One log + trees file per independent MCMC chain
│   └── combined/
│       ├── combined.log/.trees      # LogCombiner output (post burn-in)
│       └── tracer_summary.txt       # Per-parameter ESS/summary stats (loganalyser, stand-in for Tracer)
├── report.html                   # Execution report
└── timeline.html                 # Pipeline timeline
```

## Examples

### Search for caddisfly COI barcodes (default)
```bash
nextflow run main.nf --keyword "COI[Gene] AND Trichoptera[Organism]" --max_seqs 30
```

### Search for 16S rRNA in caddisflies
```bash
nextflow run main.nf --keyword "16S ribosomal RNA[Title] AND Trichoptera[Organism]" --max_seqs 50
```

### Search for a specific genus
```bash
nextflow run main.nf --keyword "COI[Gene] AND Hydropsyche[Organism]" --max_seqs 20
```

### Bayesian gene tree with BEAST (optional)
Build a BEAST XML in BEAUTi from `results/trimmed/trimmed.fasta` (e.g. for a Hydropsychidae COI alignment, using the model reported by jModelTest), then run:
```bash
nextflow run main.nf --run_beast true --beast_xml hydropsychidae.xml --beast_chains 2 --beast_burnin 5000000
```
This runs jModelTest for model selection, `--beast_chains` independent BEAST MCMC chains on `--beast_xml`, combines them with LogCombiner (discarding `--beast_burnin` generations), and reports convergence statistics with `loganalyser` (see [Bayesian Gene Tree](#bayesian-gene-tree-beast---optional) below).

## Bayesian Gene Tree (BEAST) — optional

Set `--run_beast true` to add a Bayesian branch after trimAl, run alongside RAxML/IQ-TREE rather than instead of them:

1. **`JMODELTEST_MODEL`** — runs jModelTest on the trimmed alignment (`--jmodeltest_schemes` substitution schemes, `--jmodeltest_gamma_cat` gamma categories, AICc selection) and writes a model report to `results/beast/jmodeltest/jmodeltest_results.txt`. This is informational only — jModelTest doesn't produce a BEAST XML itself, so use its recommended model when building the XML below.
2. **`BEAST_TREE`** — runs `--beast_chains` independent BEAST MCMC chains against a BEAST XML you supply via `--beast_xml`. **BEAST needs a proper XML input** (taxa, alignment, substitution/clock/tree-prior models, MCMC settings) that in practice is built in BEAUTi, not generated by this pipeline — point `--beast_xml` at a BEAUTi-exported file that already references your trimmed alignment. Each chain's log/trees files are saved under `results/beast/runs/`, prefixed with the chain number.
3. **`LOGCOMBINER`** — merges the independent chains' logs and trees, discarding the first `--beast_burnin` generations of each as burn-in, into `results/beast/combined/combined.log`/`.trees`.
4. **`TRACER_CHECK`** — runs `loganalyser` (bundled with BEAST) on the combined log to report per-parameter ESS and summary statistics to `results/beast/combined/tracer_summary.txt`. Tracer itself is a GUI application, so this is a scriptable stand-in for the usual manual convergence check — inspect the ESS values yourself (aim for > 200, as is conventional) rather than treating the pipeline's success/failure as a convergence verdict.

Note this pipeline doesn't run TreeAnnotator — `combined.trees` is the post-burn-in tree sample, not a single summary tree; build a maximum clade credibility tree from it yourself if you need one.

## BOLD support status

BOLD's legacy v3 public API (`v3.boldsystems.org/index.php/API_Public/sequence`, used by `modules/local/download_bold/main.nf` and `MERGE_SEQUENCES`) has been decommissioned — it now silently redirects to the BOLD homepage instead of returning FASTA data, regardless of query parameters. BOLD's replacement platform (`portal.boldsystems.org`) uses a different multi-step JSON API:

1. `GET /api/query/parse?query=...` — parse a raw text query into structured terms
2. `GET /api/query/preprocessor?query=...` — validate/match terms, no api-key needed
3. `GET /api/summary?query=...` — get record counts per term, no api-key needed
4. `GET /api/query?query=...&extent=full` — generate a `query_id`, no api-key needed
5. `POST /api/documents/<query_id>/download` — **requires an `api-key` header** to retrieve actual records (including the `nuc` sequence field)

Steps 1–4 (search/discovery) work without authentication, but step 5 (fetching the actual sequence data) requires an API key from BOLD's Workbench (`bench.boldsystems.org`), which per BOLD's own documentation is only available to users who have uploaded ~10,000 records to BOLD, or by requesting one from `support@boldsystems.org` on a case-by-case basis.

Until an api-key is available, `--source bold` and `--source both` are blocked at the top of `main.nf` with a clear error message rather than being allowed to run and silently produce garbage output. `modules/local/download_bold/main.nf` and `modules/local/merge_sequences/main.nf` are left in place, unmodified, so BOLD support can be re-enabled by implementing the new API flow above once a key is obtained.

## Notes

- Ensure you have an internet connection for downloading sequences from GenBank
- RAxML and IQ-TREE run independently and in parallel on the same trimmed alignment — Nextflow schedules them concurrently since neither depends on the other's output
- RAxML runs `raxmlHPC -f a -m GTRGAMMA -x 12345 -# 100` (rapid bootstrapping, GTR+GAMMA model, 100 bootstrap replicates)
- IQ-TREE runs `iqtree3 -m MFP -bb 1000` (ModelFinder Plus for automatic model selection, 1000 ultrafast bootstrap replicates)
- The trimAl step uses the `automated1` heuristic for trimming
- The GenBank download truncates to `--max_seqs` by piping the UID list through `head` before fetching FASTA content, rather than relying on `efetch -stop` (which is not reliably honored by all edirect versions when piped from `esearch`)
- Adjust CPU and memory settings per process in `nextflow.config` as needed

## Troubleshooting

**No sequences found (GenBank):**
- Check your keyword syntax
- Try a more general search term (but see the field-tag advice below — more general isn't always better)
- Verify internet connection

**`--keyword` matches unrelated species or whole genomes (e.g. `MAFFT_ALIGN` runs forever on 10 sequences):**
- Bare free-text keywords (e.g. `"COI genes"`) search across the *entire* GenBank record description, not just the gene name — this can match totally unrelated organisms (bacteria, fungi, mammals) and non-barcode records (complete mitochondrial genomes up to 100+ kb), which are both biologically meaningless for this pipeline and extremely slow for MAFFT to align alongside short barcode fragments
- Always scope `--keyword` with NCBI field tags, e.g. `"COI[Gene] AND Trichoptera[Organism]"` — this is the pipeline's default and what the examples above use
- If a run is already stuck on a bad query, kill the `nextflow run` process (Ctrl-C or `kill`) and rerun with a properly tagged `--keyword`

**`DOWNLOAD_GENBANK` runs for a very long time without failing:**
- NCBI's E-utilities occasionally drop connections mid-response (`curl: (56) OpenSSL SSL_read: unexpected eof while reading`), which `edirect` retries automatically — this is transient and on NCBI's end, not the pipeline. If it happens on nearly every request, check whether your `curl` is unusually new/bleeding-edge (this has been observed with `curl` built against very recent OpenSSL 3.x releases); prioritizing your system `curl` on `PATH` ahead of a conda-installed one is a practical workaround
- The download process has a 15-minute wall-clock limit and retries up to 3 times (`nextflow.config`); if it still fails after retries, check `.nextflow.log` and the failed task's `.command.log` under `work/` for the underlying error

**`--source bold` or `--source both` fails immediately:**
- Expected — see [BOLD support status](#bold-support-status) above. Use `--source genbank`.

**Out of memory errors:**
- Reduce `--max_seqs` parameter
- Increase memory allocation in `nextflow.config`

**RAxML/IQ-TREE format issues:**
- Both tools accept FASTA input directly; no manual conversion step is required
- If using a different RAxML build, the binary name may differ (e.g. `raxmlHPC-PTHREADS-SSE3`) — update `modules/local/raxml_tree/main.nf` accordingly
- IQ-TREE 3 requires the `iqtree3` binary, not the older `iqtree`/`iqtree2` names

## License

This workflow is provided as-is for educational and research purposes.
