# Genomic ancestry workflow

A configurable Snakemake workflow for contamination summaries, reference-PC
alignment, population assignment and PCA plots. The default fresh-clone run is a
**synthetic downstream integration test**: it starts from fabricated
VerifyBamID2-style `.selfSM` and `.Ancestry` files, not CRAM. It neither executes
VerifyBamID2 nor establishes performance on a genomic cohort.

## Run the synthetic example from a fresh clone

Python 3.11; no genomic downloads, reference genome, credentials or VerifyBamID2
installation are needed for this mode:

```bash
git clone https://github.com/Sennaiai/Computational-Biology.git
cd Computational-Biology
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r projects/Genomic_Ancestry/requirements-integration.txt
snakemake --snakefile projects/Genomic_Ancestry/Snakefile --directory projects/Genomic_Ancestry --cores 1
python -m pytest tests/test_extract_pcs.py tests/test_assign_population.py tests/test_genomic_workflow.py
```

`config/config.yaml` selects `mode: downstream`, the real checked-in
`config/samples.tsv`, synthetic reference coordinates and `output/demo/`.
Manifest columns are `sample`, `ancestry`, `selfsm`; use unique IDs matching the
IDs in the input files. Paths in configuration and manifests are relative to this
project directory, or absolute. Outputs are relative to Snakemake's working
directory. A second invocation must report no work to do.

## Expected downstream outputs

| Output under `output/demo/` | Expected synthetic result |
| --- | --- |
| `final/Contamination.txt` | demo_a: FREEMIX 0.01; demo_b: 0.02 |
| `ancestry/reference_pcs.tsv` | 10 invented reference rows, aligned by ID despite shuffled input |
| `ancestry/study_pcs.tsv` | Two study rows with four PCs each |
| `final/Populations.txt` | demo_a → DEMO_A; demo_b → DEMO_B |
| `plots/PC1_PC2.png`, `PC2_PC3.png`, `PC3_PC4.png`, `PC1_PC2_PC3.png` | Two separated reference clouds with study samples |

All four expected tables and the expected plot list are in
[`fixtures/synthetic/expected/`](fixtures/synthetic/expected/). Integration tests
invoke the actual Snakemake DAG from a clean project copy, compare tables within
1e-12 numeric tolerance, decode every plot and verify that a rerun is a no-op.
CI uploads the generated tables and plots. These file-format examples contain no
real individuals or biological measurements. Synthetic tests verify orchestration
and parsing, not ancestry-inference accuracy. See the [fixture description](fixtures/synthetic/README.md).

## Configure a CRAM run with authorized inputs

This is a separate, opt-in mode. **No CRAM-to-results run is validated by this
repository's downstream test.** Install the additional bioinformatics tools with
`conda env create -f projects/Genomic_Ancestry/environment.yml`, then activate
`genomics-env`. This Conda environment is a declared tool specification; the
recorded local integration uses the pip environment above.

Copy `config/cram.example.yaml` to `config/local.cram.yaml` and
`config/samples.cram.example.tsv` to `config/local.samples.tsv`. Set the YAML's
`samples` field to `config/local.samples.tsv`, replace all placeholders, and use:

```bash
snakemake --snakefile projects/Genomic_Ancestry/Snakefile --directory projects/Genomic_Ancestry --cores 1 \
  --configfile projects/Genomic_Ancestry/config/local.cram.yaml --dry-run
snakemake --snakefile projects/Genomic_Ancestry/Snakefile --directory projects/Genomic_Ancestry --cores 4 \
  --configfile projects/Genomic_Ancestry/config/local.cram.yaml
```

Supply and document these inputs locally; the workflow does not download,
construct or establish compatibility of real reference resources:

- **Manifest:** `sample`, `cram`; unique IDs using letters, digits, `_` or `-`.
  Supply a matching `.cram.crai` for each CRAM (create with `samtools index`).
- **FASTA and `.fai`:** the exact reference assembly/contig naming used for CRAM
  encoding and the SVD marker panel. Create the index with `samtools faidx` if
  absent; reference indexing is a prerequisite, not a workflow stage.
- **VerifyBamID2 SVD bundle:** one compatible prefix with `.mu`, `.UD`, `.bed`
  from the same build/panel. The separate `references.pcs` input is not a
  substitute for these marker/loading files.
  The wrapper forwards `references.svd_prefix` and uses four PCs. See the
  [VerifyBamID2 project](https://github.com/Griffan/VerifyBamID) for reference
  bundle formats and supported preparations; select resources compatible with
  the installed tool rather than relabeling files from another build.
- **Reference PCs:** `references.pcs` must contain reference-sample coordinates
  in the same four-component coordinate system and scaling as the sample
  `.Ancestry` outputs. Obtain these from matching panel preparation, with
  explicit source sample IDs/order. The usual VerifyBamID2 resource bundle
  does not necessarily supply this sample-coordinate table. This workflow
  does not construct it from a FASTA or assume an unrelated PCA matrix matches.
- **Population labels:** a whitespace-separated, headerless `ID POPULATION`
  table for exactly the `.V` reference samples. ID-prefixed `.V` files are
  aligned by ID; four-numeric-column `.V` files require labels in the exact same
  row order. Document how IDs/order were obtained from the bundle's source.
- **Provenance:** record the download URLs, assembly, panel release, source
  sample-ID order, checksums, tool version and local preparation commands before
  interpreting results. No real bundle or sample files are redistributed here.

The workflow fails early on absent paths, missing required indexes, duplicate or
unsafe sample IDs, or missing SVD bundle components. It does not detect every
biological mismatch. VerifyBamID2 runs only in `mode: cram`; output prefixes and
all reference paths come from configuration. Local configuration, data and
outputs are ignored by Git. Do not commit genomic records or credentials.

## Scope

Implemented and tested here: downstream table processing, ID alignment,
classification on invented PCs, plotting and Snakemake integration. Not
established: CRAM/VerifyBamID2 integration, reference-build compatibility on real
inputs, cohort accuracy or clinical suitability. DESeq2/RNA-seq is not part of
this ancestry workflow; this repository contains no reproducible RNA-seq
example. See [VALIDATION.md](VALIDATION.md) for execution evidence and remaining
checks.
