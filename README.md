# Phylogenetic Analysis Nextflow Pipeline

A Nextflow workflow for downloading nucleotide sequences from GenBank and/or BOLD, aligning them, and building phylogenetic trees with RAxML and IQ-TREE.

## Pipeline Overview

The workflow performs the following steps:
1. **Download** - Retrieves nucleotide sequences from GenBank (keyword search) and/or BOLD (taxon + marker search), depending on `--source`
2. **Merge** - If `--source both`, concatenates the GenBank and BOLD sequences into a single FASTA file
3. **Align** - Aligns sequences using MAFFT
4. **Trim** - Trims the alignment using trimAl
5. **Tree** - Builds phylogenetic trees using **RAxML** and **IQ-TREE** in parallel from the same trimmed alignment

## Requirements

### Software Dependencies
- Nextflow (>= 21.04)
- NCBI Entrez Direct utilities (`esearch`, `efetch`) — required for `--source genbank`
- `curl` and `awk` — required for `--source bold` (queries the BOLD v3 public API)
- MAFFT
- trimAl
- RAxML (`raxmlHPC`)
- IQ-TREE >= 3 (`iqtree3`)

### Installation

#### Option 1: Using Conda (Recommended)
```bash
brew install miniconda
```

```bash
conda env create -f environment.yml
conda activate phylo_pipeline
```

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

### Download from BOLD instead of GenBank
```bash
nextflow run main.nf --source bold --bold_taxon "Ephemeroptera" --bold_marker "COI-5P"
```

### Combine GenBank and BOLD sequences
```bash
nextflow run main.nf --source both \
  --keyword "COI[Gene] AND Ephemeroptera[Organism]" \
  --bold_taxon "Ephemeroptera" --bold_marker "COI-5P"
```

### With Conda Profile
```bash
nextflow run main.nf -profile conda --keyword "16S ribosomal RNA[Title] AND Ephemeroptera[Organism]"
```

## Parameters

| Parameter       | Default                                 | Description                                                                       |
| --------------- | --------------------------------------- | --------------------------------------------------------------------------------- |
| `--source`      | `genbank`                               | Sequence source: `genbank`, `bold`, or `both`                                     |
| `--keyword`     | `COI[Gene] AND Ephemeroptera[Organism]` | GenBank search term (used when `--source` is `genbank` or `both`)                 |
| `--bold_taxon`  | *(empty)*                               | BOLD taxon name, e.g. `Ephemeroptera` (required when `--source` is `bold`/`both`) |
| `--bold_marker` | *(empty)*                               | BOLD marker code, e.g. `COI-5P` (required when `--source` is `bold`/`both`)       |
| `--max_seqs`    | `50`                                    | Maximum number of sequences to download per source                                |
| `--outdir`      | `results`                               | Output directory                                                                  |

## Output Structure

```
results/
├── sequences/
│   ├── genbank_sequences.fasta   # Downloaded from GenBank (--source genbank/both)
│   ├── bold_sequences.fasta      # Downloaded from BOLD (--source bold/both)
│   └── sequences.fasta           # Merged GenBank + BOLD sequences (--source both only)
├── alignment/
│   └── aligned.fasta             # MAFFT alignment
├── trimmed/
│   └── trimmed.fasta             # Trimmed alignment
├── tree/
│   ├── RAxML_*                   # RAxML tree files (best tree, bootstraps, bipartitions, ...)
│   └── iqtree_*                  # IQ-TREE tree files (.treefile, .iqtree report, .log, ...)
├── report.html                   # Execution report
└── timeline.html                 # Pipeline timeline
```

## Examples

### Search for mayfly COI barcodes (default)
```bash
nextflow run main.nf --keyword "COI[Gene] AND Ephemeroptera[Organism]" --max_seqs 30
```

### Search for 16S rRNA in mayflies
```bash
nextflow run main.nf --keyword "16S ribosomal RNA[Title] AND Ephemeroptera[Organism]" --max_seqs 50
```

### Search for a specific genus
```bash
nextflow run main.nf --keyword "COI[Gene] AND Baetis[Organism]" --max_seqs 20
```

### Mayfly COI barcodes from BOLD
```bash
nextflow run main.nf --source bold --bold_taxon "Ephemeroptera" --bold_marker "COI-5P" --max_seqs 100
```

## Notes

- Ensure you have an internet connection for downloading sequences from GenBank and/or BOLD
- RAxML and IQ-TREE run independently and in parallel on the same trimmed alignment — Nextflow schedules them concurrently since neither depends on the other's output
- RAxML runs `raxmlHPC -f a -m GTRGAMMA -x 12345 -# 100` (rapid bootstrapping, GTR+GAMMA model, 100 bootstrap replicates)
- IQ-TREE runs `iqtree3 -m MFP -bb 1000` (ModelFinder Plus for automatic model selection, 1000 ultrafast bootstrap replicates)
- The trimAl step uses the `automated1` heuristic for trimming
- The BOLD download uses the BOLD v3 public API and truncates to `--max_seqs` sequences client-side with `awk`
- The GenBank download truncates to `--max_seqs` by piping the UID list through `head` before fetching FASTA content, rather than relying on `efetch -stop` (which is not reliably honored by all edirect versions when piped from `esearch`)
- Adjust CPU and memory settings per process in `nextflow.config` as needed

## Troubleshooting

**No sequences found (GenBank):**
- Check your keyword syntax
- Try a more general search term (but see the field-tag advice below — more general isn't always better)
- Verify internet connection

**`--keyword` matches unrelated species or whole genomes (e.g. `MAFFT_ALIGN` runs forever on 10 sequences):**
- Bare free-text keywords (e.g. `"COI genes"`) search across the *entire* GenBank record description, not just the gene name — this can match totally unrelated organisms (bacteria, fungi, mammals) and non-barcode records (complete mitochondrial genomes up to 100+ kb), which are both biologically meaningless for this pipeline and extremely slow for MAFFT to align alongside short barcode fragments
- Always scope `--keyword` with NCBI field tags, e.g. `"COI[Gene] AND Ephemeroptera[Organism]"` — this is the pipeline's default and what the examples above use
- If a run is already stuck on a bad query, kill the `nextflow run` process (Ctrl-C or `kill`) and rerun with a properly tagged `--keyword`

**`DOWNLOAD_GENBANK` / `DOWNLOAD_BOLD` runs for a very long time without failing:**
- NCBI's E-utilities occasionally drop connections mid-response (`curl: (56) OpenSSL SSL_read: unexpected eof while reading`), which `edirect` retries automatically — this is transient and on NCBI's end, not the pipeline. If it happens on nearly every request, check whether your `curl` is unusually new/bleeding-edge (this has been observed with `curl` built against very recent OpenSSL 3.x releases); prioritizing your system `curl` on `PATH` ahead of a conda-installed one is a practical workaround
- Both download processes have a 15-minute wall-clock limit and retry up to 3 times (`nextflow.config`); if a task still fails after retries, check `.nextflow.log` and the failed task's `.command.log` under `work/` for the underlying error

**No sequences found (BOLD):**
- Verify the taxon name and marker code are valid on BOLD (e.g. `COI-5P`, not `COI`)
- Try a broader taxon (e.g. a family instead of a genus)
- Verify internet connection and that the BOLD API is reachable

**`--source both` fails validation:**
- Both `--bold_taxon` and `--bold_marker` are required whenever `--source` is `bold` or `both`

**Out of memory errors:**
- Reduce `--max_seqs` parameter
- Increase memory allocation in `nextflow.config`

**RAxML/IQ-TREE format issues:**
- Both tools accept FASTA input directly; no manual conversion step is required
- If using a different RAxML build, the binary name may differ (e.g. `raxmlHPC-PTHREADS-SSE3`) — update `modules/local/raxml_tree/main.nf` accordingly
- IQ-TREE 3 requires the `iqtree3` binary, not the older `iqtree`/`iqtree2` names

## License

This workflow is provided as-is for educational and research purposes.
