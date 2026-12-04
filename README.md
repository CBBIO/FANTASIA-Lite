
# FANTASIA Lite 1.3

**FANTASIA Lite 1.3** is a standalone version of the full [FANTASIA pipeline](https://github.com/CBBIO/FANTASIA) for Gene Ontology (GO) annotation of protein sequences from local FASTA files.

FANTASIA Lite generates deep learning embeddings and performs nearest-neighbor annotation transfer, while intentionally removing the service stack used by the full project. The bundled lookup table covers five reference embedding spaces, and the built-in Lite embedder can generate matching query embeddings for all five model families exposed through the local CLI.

> [!WARNING]
> **FANTASIA Lite 1.3 requires the [GOA `2026-11` lookup bundle](#download-the-lookup-bundle). Do not use any bundle shipped with Lite 1.2 or earlier.** Mixing old and new vectors can silently change nearest neighbors and GO annotations. Replace all three lookup files together, regenerate query embeddings from earlier versions, and rebuild any FAISS indexes. See the [upgrade instructions](#upgrading-from-an-earlier-release).

The simplest way to run it is:

```bash
./scripts/minimal_pipeline.sh your_proteins.fa
```

For an Apptainer/Singularity deployment on an HPC system where compute nodes
have no Internet access, see [the offline HPC guide](docs/apptainer_hpc.md).

Before running annotation, create `data/lookup/` and install the
[GOA November 2026 lookup bundle](#download-the-lookup-bundle):

```bash
mkdir -p data/lookup
```

Unlike the full FANTASIA pipeline, **FANTASIA Lite does not require PostgreSQL, RabbitMQ, or a database-backed orchestration layer**. It runs locally from flat files:
- `lookup_table.npz` for reference embeddings
- `annotations.json` for GO annotations
- `accessions.json` for accession mapping

## Warning

The tradeoff is that Lite is simpler to deploy but can be slower if embedding and lookup are not tuned well. This repository now includes GPU-aware embedding and lookup controls intended to recover as much performance as possible without reintroducing external services.

## Scope and Purpose

Lite provides a local annotator that can be integrated into other pipelines. The default workflow uses ProtT5 embeddings, cosine lookup, and `k=1` transfer. You can also run multiple models, export embeddings from intermediate layers, or increase `k`.

This repository is ideal for users who want:
- Lightweight, local annotation of protein FASTA files
- No external database dependencies
- No PostgreSQL or RabbitMQ setup
- Simple setup and automated environment management
- High-quality functional annotation using experimental evidence from UniProt

For advanced features, large-scale annotation, or integration with external databases, see the full [FANTASIA repository](https://github.com/CBBIO/FANTASIA).

## What's New in 1.3

New embeddings use residue-only mean pooling. The matching GOA `2026-11` bundle contains final-layer reference embeddings for all five models. Intermediate layers are available for embedding export. Lookup uses the final layer.

## What's New in 1.2

Lite V1.2 adds an Apptainer workflow for offline HPC systems. It provides a CUDA image, a configurable site YAML, a node0-only asset preparation command, offline validation, and a Slurm launcher that mounts lookup data, model caches, inputs, outputs, scratch storage, and a persistent FAISS index cache explicitly. See [Apptainer on HPC systems](docs/apptainer_hpc.md).

## What's New In V1.1

Compared with the earlier Lite V0 branch, Lite V1.1includes several practical improvements:

- Faster end-to-end execution through batched embedding inference and a merged one-pass lookup flow
- Lookup and merge stages run through the managed virtual environment, avoiding dependency leaks from the host Python interpreter
- Reuse mode for rerunning lookup from an existing embeddings archive with `--reuse-embeddings`
- Optional TopGO export, now disabled by default unless `--topgo` is requested
- Clearer GPU tuning controls for embedding and lookup batch sizes
- Full-length embeddings by default, with truncation disabled unless explicitly requested
- Better reporting of skipped sequences and end-of-run coverage summaries
- End-to-end local embedding support for `esm2`, `prost_t5`, `prot_t5`, `ankh3`, and `esmc`
- ESM-C installation avoids `torchvision` and `torchtext`, preventing fragile torch/torchvision wheel mismatches
- Embedding-only workflows via `src/generate_embeddings.py`, separate from lookup
- Optional export of selected layers or all available layers from the Lite embedder
- Helper scripts for a default last-layer end-to-end run and an embedding-only layered export run
- Updated documentation that explains the separation between embedding support and lookup-bundle coverage

## Installation Requirements
- Python 3.12 for full model support. ESM-C uses `esm==3.2.3`, which currently supports Python `>=3.12,<3.13`; all-five-model runs therefore require Python 3.12.
- [GOA November 2026 lookup bundle](#download-the-lookup-bundle) (`lookup_table.npz`, `annotations.json`, `accessions.json`) in `data/lookup/`
- Internet connection for automatic dependency installation
- Sufficient disk space for outputs, embeddings, model downloads, and the managed virtual environment. CUDA environments and five-model runs can require several GB.
- Optional NVIDIA GPU with CUDA support. The default installer uses the current package index unless `--torch-index` or `TORCH_INDEX` is explicitly set.
- Git (for cloning the repository)
- `wget` or `curl` (for downloading the lookup bundle)


## Lookup Table Details


The **GOA `2026-11`** lookup bundle for **Lite 1.3** uses the UniProt GOA GCRP annotation snapshot dated 27 November 2026, UniProtKB `2026_04` sequences, and GO Basic dated 23 November 2026. Its vectors use residue-only mean pooling and contain the last layer for each model.

### Download the lookup bundle

Download the archive and its checksum for Lite 1.3. [GOA `2026-11` archive](https://zenodo.org/records/24842487/files/fantasia_lite_goa_2026_11.tgz?download=1) · [SHA-256 file](https://zenodo.org/records/24842487/files/fantasia_lite_goa_2026_11.tgz.sha256?download=1) · [Zenodo record and provenance](https://doi.org/10.5281/zenodo.24842487)

For reproducing runs made with the earlier Lite release, use its [archived Zenodo record](https://doi.org/10.5281/zenodo.21485626) with the corresponding older code.

If you already have the GOA November 2026 bundle, place its `lookup_table.npz`, `annotations.json`, and `accessions.json` together in `data/lookup/`. The [usage reference](docs/usage_reference.md#lookup-bundle) lists the expected file contents and model coverage.

### Upgrading from an earlier release

1. Move the previous `data/lookup/` directory aside and install all three GOA `2026-11` files together in a fresh directory. On HPC, point `storage.lookup.host` to the new directory.
2. Regenerate query embeddings made with Lite 1.2 or earlier. Use `--reuse-embeddings` only with final-layer embeddings generated with Lite 1.3 or an external embedder that matches its checkpoint, preprocessing, and pooling.
3. If you use FAISS, build new indexes from the GOA `2026-11` lookup. Use a fresh cache directory or pass `--rebuild-faiss-index` to regenerate indexes in your existing writable cache.

### Package Contents

The bundle contains 106,291 annotated reference sequences and 589,959 direct GO annotation rows:

1. **`lookup_table.npz`**
   - Precomputed protein embeddings for ESM-2, ProstT5, ProtT5, Ankh3-Large, and ESM3c
   - Last-layer float32 embeddings, with coverage that varies by model
   - Enables fast nearest-neighbor search during annotation
   - Format: NumPy .npz archive

2. **`annotations.json`**
   - GO annotations of the reference proteins
   - Experimentally supported GO terms by category:
     - **F**: Molecular Function
     - **P**: Biological Process
     - **C**: Cellular Component
   - Format: JSON mapping from proteins to their GO terms

3. **`accessions.json`**
   - Mapping of internal indices to UniProt accessions
   - Contains UniProt ID, metadata, and sequence length
   - Allows the pipeline to retrieve source identifiers
   - Format: JSON list/dict

### How to Interpret the Lookup Bundle and Outputs

- `lookup_table.npz` is the reference embedding space. It does not contain GO terms by itself. It stores the precomputed vectors that query embeddings are compared against.
- `annotations.json` is the annotation layer. After the nearest reference proteins are found, this file is used to expand those hits into GO terms, GO categories, descriptions, and evidence codes.
- `accessions.json` is the identifier layer. It maps the internal lookup-table positions back to UniProt accessions and metadata.
- Lookup is always performed against the full reference table for the selected model space. `--lookup-batch-size` controls how many query embeddings are processed together, not how many reference proteins are searched.
- In Lite, `k` is controlled by `--limit-per-entry`. With `k=1`, the pipeline keeps only the top reference hit per query. With larger `k`, it keeps more nearest neighbors before GO-term consolidation.
- `results.csv` is the consolidated final annotation table. It keeps the best supporting row for each `(query, GO term, category)` combination.
- `raw_results.csv` is optional and preserves the neighbor-level rows before GO-term consolidation. It is especially useful when `k > 1`.
- The default is last-layer lookup with cosine distance, ProtT5 embeddings, and `k=1`.
- Layer selection is intended for embedding-only workflows. The bundled lookup workflow uses the standard last-layer embeddings and does not switch lookup behavior based on `--layer-indices`.

### GO Evidence Codes

The reference retains direct annotations with these evidence codes:

- **EXP** — Inferred from Experiment
- **IDA** — Inferred from Direct Assay
- **IPI** — Inferred from Physical Interaction
- **IMP** — Inferred from Mutant Phenotype
- **IGI** — Inferred from Genetic Interaction
- **IEP** — Inferred from Expression Pattern
- **TAS** — Traceable Author Statement
- **IC** — Inferred by Curator

No database server or external dependencies are required.

## Quick Start

FANTASIA Lite runs as a standalone tool or as part of a larger annotation pipeline.

The easiest default path is:

```bash
./scripts/minimal_pipeline.sh your_proteins.fa
```

This script keeps the intended Lite defaults explicit:
- `prot_t5`
- cosine lookup
- `k=1`
- full precision (`float32`)
- automatic CPU/GPU selection

In Lite, `k` is controlled by `--limit-per-entry`.

Lite provides two main Python entry points:

### 1. Standard Pipeline (`fantasia_pipeline.py`)
For processing protein sequences and obtaining GO annotations:

Lite defaults to full precision (`float32`) for embedding and lookup.

```bash
# Basic usage - single model annotation
fantasia_pipeline your_proteins.fa

# Recommended general usage with a single model
fantasia_pipeline --serial-models --embed-models prot_t5 your_proteins.fa

# Recommended fast GPU usage without sequence truncation
fantasia_pipeline \
    --device cuda \
    --use-gpu-lookup \
    --serial-models \
    --embed-models prot_t5 \
    --sequence-queue-package 100 \
    --embed-batch-size 4 \
    --model-batch-sizes prot_t5=4 \
    --lookup-batch-size 1024 \
    your_proteins.fa

# Multiple models (slower but more comprehensive; keep --serial-models enabled)
python3.12 src/fantasia_pipeline.py \
    --serial-models \
    --embed-models "esm2 prost_t5 prot_t5 ankh3 esmc" \
    your_proteins.fa

# RTX 5090 / Blackwell CUDA example with conservative per-model batches
python3.12 src/fantasia_pipeline.py \
    --device cuda \
    --use-gpu-lookup \
    --serial-models \
    --embed-models "esm2 prost_t5 prot_t5 ankh3 esmc" \
    --model-batch-sizes esm2=1 prost_t5=1 prot_t5=4 ankh3=4 esmc=1 \
    your_proteins.fa

# Advanced configuration
fantasia_pipeline \
    --embed-models prot_t5 \
    --limit-per-entry 5 \
    --results-csv my_results.csv \
    your_proteins.fa
```

### Helper Scripts

Three ready-to-run helper scripts are included under `scripts/`:

These helper scripts use paths relative to the repository root. Run them from inside the cloned `FANTASIA-Lite` directory. If needed, you can override the Python interpreter with `PYTHON_BIN=/path/to/python`. Use a Python 3.12 interpreter for ESM-C or all-five-model runs.

- `scripts/minimal_pipeline.sh`
  This is the main entry point for end-to-end annotation with Lite:
  - ProtT5 only
  - cosine distance
  - `k=1`
  - automatic device detection
  - full precision
  - no truncation unless you explicitly request it in another command

  Example:

```bash
./scripts/minimal_pipeline.sh fasta_test/PRUB1_longiso.pep
```

- `scripts/default_last_layer.sh`
  Runs the standard end-to-end Lite workflow with the current recommended tuned settings for a 24 GB-class GPU:
  - ProtT5 only
  - last layer only
  - GPU lookup enabled
  - full-precision embeddings
  - TopGO disabled by default

  Example:

```bash
./scripts/default_last_layer.sh fasta_test/PRUB1_longiso.pep
```

- `scripts/embedding_only_with_layers.sh`
  Runs embedding generation only, with no lookup, and exports the default last-layer embeddings plus either:
  - all transformer layers when no extra layer arguments are given
  - selected layers when you pass them explicitly
  For ProtT5, layer numbering follows the model outputs directly: `0` is the earliest exported hidden-state representation, while `24` is the final encoder layer. The standard last-layer embedding is also always written separately as `Prot-T5_embeddings`.
  For Ankh3, the same ordering rule applies: `0` is the earliest exported hidden-state representation and `48` is the final exported layer. The standard last-layer embedding is also written separately as `Ankh3-Large_embeddings`.
  These layer options should be used in embedding-only mode, not as a replacement for the default lookup workflow.

  Examples:

```bash
# Export all available layers
./scripts/embedding_only_with_layers.sh fasta_test/PRUB1_longiso.pep outputs_layers.npz

# Export only selected layers
./scripts/embedding_only_with_layers.sh fasta_test/PRUB1_longiso.pep outputs_layers.npz 0 8 16 24
```

**Key Options:**
- `--embed-models`: Choose models (`esm2`, `prost_t5`, `prot_t5`, `ankh3`, `esmc`) - default: `prot_t5`. Aliases such as `ESM`, `Prost-T5`, `Prot-T5`, `Ankh3-Large`, and `ESM3c` are accepted.
- `--serial-models`: Process requested models one after another instead of as one combined model-group. For a single model, this usually makes no practical difference. For more than one model, it is the recommended and safer setting because it reduces GPU/CPU memory pressure and avoids loading multiple embedders at the same time.
- `--limit-per-entry N`: Return top N annotations per sequence (default: 1)
- `--raw-results-csv PATH`: Optional raw neighbor-level output before GO-term consolidation. If omitted, Lite writes only `results.csv` unless `--limit-per-entry > 1`, in which case a raw file is created automatically as `k.<N>.results.csv`
- `--topgo`: Optional. Generate TopGO files after lookup. TopGO export is disabled by default
- `--distance-metric {cosine,euclidean}`: Lookup metric, with `cosine` as the default
- `--use-gpu-lookup`: Force GPU nearest-neighbor lookup when CUDA is available
- `--lookup-batch-size N`: Number of query embeddings compared per lookup batch
- `--sequence-queue-package N`: Outer packaging size before embedding forward passes
- `--embed-batch-size N`: Default forward-pass batch size for embeddings
- `--model-batch-sizes MODEL=N ...`: Per-model embedding batch size overrides, for example `esm2=1 prost_t5=1 prot_t5=4 ankh3=4 esmc=1`
- `--length-filter N`: Optional truncation before embedding; `0` disables truncation and is the default

## Getting Started

Install Lite 1.3 by cloning the repository, placing the matching GOA `2026-11` lookup bundle in `data/lookup/`, and running the included example.

### Step 1: Clone the Repository
FANTASIA Lite annotates protein FASTA files by embedding each query, searching
a local reference table, and transferring experimentally supported Gene
Ontology (GO) terms from nearby reference proteins.

Lite runs from flat files without PostgreSQL or RabbitMQ. An NVIDIA GPU is
strongly recommended; CPU mode is available as a slower fallback. For
service-backed reference management and all five built-in embedders, use
[FANTASIA Full](https://github.com/CBBIO/FANTASIA).

## Run your first search

### 1. Clone Lite

```bash
git clone https://github.com/CBBIO/FANTASIA-Lite.git
cd FANTASIA-Lite
mkdir -p data/lookup
```

### 2. Install the reference bundle

For a fresh setup, place the [GOA `2026-11` archive and its checksum](#download-the-lookup-bundle) in the repository root. Verify the checksum, extract the archive, and check that all three files are in place. If you are upgrading, [move the old lookup directory aside first](#upgrading-from-an-earlier-release).

```bash
sha256sum -c fantasia_lite_goa_2026_11.tgz.sha256 && tar -xzf fantasia_lite_goa_2026_11.tgz
test -s data/lookup/lookup_table.npz
test -s data/lookup/annotations.json
test -s data/lookup/accessions.json
```

### 3. Run the bundled example

```bash
./scripts/minimal_pipeline.sh fasta_test/test.fa
```

The default minimal script uses `prot_t5`. If your system default `python3` is not Python 3.12 and you plan to run ESM-C or all five models later, use an explicit interpreter for those runs:

```bash
PYTHON_BIN=/path/to/python3.12 ./scripts/minimal_pipeline.sh fasta_test/test.fa
```

The first run creates `venv/`, installs dependencies, and downloads ProtT5.
Lite automatically uses CUDA when available.

### 4. Run your proteome

```bash
./scripts/minimal_pipeline.sh data/my_proteome.faa.gz
```

Plain and gzip-compressed FASTA files are accepted. Gzip input is decompressed
while reading.

## Default behavior

The helper script runs ProtT5 with cosine distance, `k=1`, float32 embeddings,
no sequence truncation, GPU lookup when CUDA is available, and TopGO disabled.
Each invocation creates `outputs_<timestamp>/`.

| To change | Option |
|---|---|
| retrieve five donors | `--limit-per-entry 5` |
| force GPU | `--device cuda --use-gpu-lookup` |
| force CPU fallback | `--device cpu --no-gpu-lookup` |
| use exact FAISS CPU lookup | `--lookup-backend faiss` |
| choose a persistent FAISS cache | `--faiss-cache-dir PATH` |
| use Ankh3-Large | `--serial-models --embed-models ankh3` |
| reuse compatible final-layer embeddings | `--reuse-embeddings --embeddings-npz FILE` |
| enable TopGO | `--topgo` |
| truncate explicitly | `--length-filter N` (`0` is uncapped) |

Show all options:

```bash
python3 src/fantasia_pipeline.py --help
```

### Exact FAISS CPU lookup and index cache

The default CPU lookup backend is NumPy. Select `--lookup-backend faiss` to use
FAISS flat indexes for exact CPU nearest-neighbour search. FAISS uses CPU lookup
even when embeddings are generated on CUDA; do not combine it with
`--use-gpu-lookup`.

Indexes are cached under `data/lookup/faiss/` by default, with one index per
reference model and distance metric. The cache is rebuilt automatically if the
lookup archive metadata, model shape, metric, or FAISS version changes. Use a
writable alternative when lookup data is read-only, and use
`--rebuild-faiss-index` to force regeneration:

```bash
python3 src/fantasia_pipeline.py \
  --lookup-backend faiss \
  --faiss-cache-dir /scratch/fantasia-faiss \
  --rebuild-faiss-index \
  data/my_proteome.faa.gz
```

Prebuild an index before a batch run without generating query embeddings:

```bash
python3 src/build_faiss_indexes.py \
  --lookup-npz data/lookup/lookup_table.npz \
  --cache-dir data/lookup/faiss \
  --models Prot-T5 \
  --distance-metric cosine
```

FAISS flat indexes store a full copy of the selected reference vectors. Budget
roughly the source embedding size again for each model/metric you prebuild.

## Results and provenance

```text
outputs_<timestamp>/
├── results.csv
├── query_embeddings.npz
├── failed_sequences.csv
├── fantasia_config.yaml
├── run_metadata.yaml
├── model_provenance.yaml
├── run.log
├── k.<N>.results.csv       # when k > 1
└── topgo/                  # only with --topgo
```

- `results.csv` contains final consolidated GO assignments. A protein can have
  multiple rows because it can receive multiple GO terms.
- `k.<N>.results.csv` is the donor-level table before GO consolidation. It
  preserves `hit_rank`, `neighbor_rank`, reference IDs, UniProt accessions,
  distances, and GO terms. `neighbor_rank` is the donor's neighbour position
  (1..k) per query and model; `hit_rank` ranks individual GO rows, so one donor
  spans several `hit_rank` values.
- `failed_sequences.csv` reports proteins that could not be embedded.
- `run_metadata.yaml` records the command, Git commit, parameters, device,
  coverage, and stage timings.
- `model_provenance.yaml` records model repositories, enforced Hugging Face
  revisions, lookup keys, device, Python, and package versions.

Lite pins both tokenizer and model downloads to these commits:

| Lite model | Repository | Enforced revision |
|---|---|---|
| ProtT5 | `Rostlab/prot_t5_xl_uniref50` | `973be27c52ee6474de9c945952a8008aeb2a1a73` |
| Ankh3-Large | `ElnaggarLab/ankh3-large` | `2be091622e8a393f0ef21735070084123c874b6e` |

Keep both YAML files with published results.

## Common commands

GPU run with tuned batches:

```bash
python3 src/fantasia_pipeline.py \
  --device cuda --use-gpu-lookup --serial-models \
  --embed-models prot_t5 --model-batch-sizes prot_t5=4 \
  --lookup-batch-size 1024 data/my_proteome.faa.gz
```

Retrieve five donors and retain the raw neighborhood:

```bash
python3 src/fantasia_pipeline.py \
  --embed-models prot_t5 --distance-metric cosine \
  --limit-per-entry 5 data/my_proteome.faa.gz
```

Reuse a query archive generated with Lite 1.3 and the final layer. Regenerate any query embeddings made with Lite 1.2 or earlier before using this command.

```bash
python3 src/fantasia_pipeline.py \
  --reuse-embeddings \
  --embeddings-npz outputs_<timestamp>/query_embeddings.npz \
  --limit-per-entry 5 data/my_proteome.faa.gz
```

## Historical performance results

These runs used an earlier Lite release and lookup bundle. The commands below run the full annotation pipeline.

```bash
./scripts/default_last_layer.sh fasta_test/PRUB1_longiso.pep
./scripts/minimal_pipeline.sh fasta_test/UP000001940_6239.fasta
./scripts/minimal_pipeline.sh fasta_test/MUSM_10090.fasta
```

This corresponds to:
- `prot_t5`
- cosine lookup
- `k=1`
- full precision (`float32`)
- full-length embeddings by default
- GPU lookup enabled
- tuned batch sizes for a 24 GB-class GPU (`prot_t5=4`)

### NVIDIA GeForce RTX 3090 Ti (24 GB VRAM)

| Dataset | Sequences | Model | Runtime | Rate (seq/s) | Coverage | Failed |
|---------|-----------|-------|---------|--------------|----------|--------|
| **PRUB1_longiso.pep** | 20,223 | ProtT5 | 22m 38.60s | 14.89 | 99.72% | 56 |
| **UP000001940_6239.fasta** | 19,831 | ProtT5 | 23m 33.86s | 14.03 | 99.75% | 49 |
| **MUSM_10090.fasta** | 21,852 | ProtT5 | 35m 43.23s | 10.20 | 99.31% | 150 |

### PRUB1 `k=1` vs `k=5` on GPU

The following comparison keeps the device, model family, and full-length setting aligned, and changes only the lookup depth:

| Dataset | k | Runtime | Rate (seq/s) | Coverage | Failed |
|---------|---|---------|--------------|----------|--------|
| **PRUB1_longiso.pep** | 1 | 22m 38.60s | 14.89 | 99.72% | 56 |
| **PRUB1_longiso.pep** | 5 | 23m 19.46s | 14.45 | 99.83% | 34 |

For the revalidated `k=5` PRUB1 run, the recorded stage split was approximately 22m 41.35s embedding, 37.58s lookup, and 0.53s post-processing. In practice, increasing `k` from 1 to 5 added only a modest overhead because embedding remains the dominant cost.

### Five-Sequence Validation Tests

Small validation runs on the first five sequences of `fasta_test/test.fa` checked CPU lookup, GPU lookup with `k=5`, and layered embedding export:

| Test | Device | Settings | Runtime | Notes |
|------|--------|----------|---------|-------|
| End-to-end lookup | CPU | ProtT5, cosine, `k=1` | 118.90s | Confirms Lite works without GPU |
| End-to-end lookup | GPU | ProtT5, cosine, `k=5` | 64.43s | Not directly comparable with the CPU row because the device changed |
| Embedding-only layered export | GPU | ProtT5 layers `0, 12, 24` | 12.97s | Wrote `Prot-T5_layer_0_embeddings`, `Prot-T5_layer_12_embeddings`, and `Prot-T5_layer_24_embeddings`, each with shape `(5, 1024)`; here `24` is the final encoder layer, not `0` |
| Embedding-only layered export | GPU | Ankh3 all layers | 70.58s | Wrote `Ankh3-Large_layer_0_embeddings` through `Ankh3-Large_layer_48_embeddings`; representative shapes confirmed for `layer_0`, `layer_24`, and `layer_48`, each `(5, 1536)` |

Notes:
- The skipped sequences were extreme long-protein CUDA OOM cases, not ordinary proteins.
- These benchmarks used merged lookup.
- For the revalidated C. elegans run, the recorded stage split was approximately 22m 42s embedding, 46.46s lookup, and 1.09s post-processing.
- For the revalidated mouse run, the recorded stage split was approximately 35m 05s embedding, 30.79s lookup, and 0.86s post-processing.

## Advanced Usage

### Environment Management
The pipeline automatically manages Python virtual environments:
```bash
# Virtual environment is created automatically in venv/
# To clean up and force rebuild:
rm -rf venv/
./scripts/minimal_pipeline.sh your_file.fa  # Will recreate venv automatically
```

### Batch Processing
For processing multiple files systematically:
```bash
# Process multiple specific files
python3 src/pipeline_timing_analyzer.py \
    --files file1.fa file2.fa file3.fa \
    --model prot_t5

# Process all files in a directory
python3 src/pipeline_timing_analyzer.py \
    --fasta-dir my_proteomes/ \
    --report-csv batch_results.csv
```

The timing analyzer reads `run_metadata.yaml` to report embedding, lookup, and post-processing times separately.

### Memory Optimization
For large files or limited memory systems:
```bash
# Use a single model, smaller chunks, and explicit serial processing
fantasia_pipeline \
    --serial-models \
    --embed-models prot_t5 \
    --chunk-size 200 \
    large_proteome.fa
```

For the default ProtT5 workflow on a 24 GB-class GPU, start with `--model-batch-sizes prot_t5=4`. Reduce the model batch size if CUDA runs out of memory.

## Supported Models

### Embedder vs Lookup

Lite runs embedding and lookup as separate steps:

- The **embedder** is the local model-inference component in `src/generate_embeddings.py`
- The **lookup** is the nearest-neighbor transfer step against the flat-file reference bundle in `data/lookup/`

These two layers are related, but they do not currently expose exactly the same model set through the Lite CLI.

### Built-in Lite Embedder

The built-in Lite embedder currently supports:
- **`prot_t5`**: Protein T5 model (recommended, good balance of speed and accuracy)
- **`ankh3`**: ANKH large protein language model (slower but potentially more accurate)

The Lite embedder can now also export:
- default last-layer embeddings
- selected intermediate layers with `--layer-indices`
- all available layers with `--all-layers`

This embedding-only mode is independent of lookup. In other words, Lite can generate embeddings locally for the models above, with optional layer export, even when you do not want to run annotation lookup.

### Lookup Bundle Coverage

The bundled Lite lookup table currently contains last-layer reference embeddings for:
- **ESM-2**
- **ProstT5**
- **ProtT5**
- **Ankh3-Large**
- **ESM3c**

Lite can generate matching last-layer query embeddings for all five models. External embeddings must use the same checkpoint, preprocessing, pooling, and layer as the reference model.

## File Format Support
- **Input**: FASTA files (`.fa`, `.faa`, `.fasta`) and gzip-compressed versions (`.fa.gz`, `.fasta.gz`)
- **Output**: CSV files for results, NPZ files for embeddings, TXT files for TopGO compatibility

## Troubleshooting

**Lookup files missing:** ensure the three files are directly under
`data/lookup/`, not in an additional nested directory.

**CUDA unavailable:** check `nvidia-smi`; otherwise use
`--device cpu --no-gpu-lookup` as a slower fallback.

**CUDA out of memory:** use one model with `--serial-models`, then reduce
`--model-batch-sizes`, `--embed-batch-size`, and `--max-batch-residues`.
Failures for individual proteins remain listed in `failed_sequences.csv`.

**Several rows per protein:** expected—`results.csv` has one row per retained
query/model/GO/category combination.

## Further documentation

- [Detailed usage reference](docs/usage_reference.md)
- [April 2026 audit of the earlier lookup bundle](docs/lookup_bundle_audit_2026-04-26.md)
- [FANTASIA Full](https://github.com/CBBIO/FANTASIA)

## Citation

If you use **FANTASIA-Lite** in your research, please cite the tool paper:

Pérez-Canales, F. M., Domínguez-Rodríguez, À., Carbonetto, B., Fernández, R., Cases, I., & Rojas, A. M. (2026).
*FANTASIA suite: a reproducible and configurable framework for embedding-based functional annotation of proteins.*
NAR Genomics and Bioinformatics, 8(3), lqag106.
[DOI: 10.1093/nargab/lqag106](https://doi.org/10.1093/nargab/lqag106)

Please also cite this repository and the version-specific lookup record used in
the analysis. For Lite 1.3, cite the [GOA `2026-11` bundle, DOI 10.5281/zenodo.24842487](https://doi.org/10.5281/zenodo.24842487).

### Related publications

- [Performance of protein language models in model organisms](https://doi.org/10.1093/nargab/lqae078)
- [Application of FANTASIA to functional annotation of dark proteomes](https://doi.org/10.1038/s42003-025-08651-2)
- [Protocol explaining FANTASIA](https://doi.org/10.1007/978-1-0716-4623-6_8)
