# Downstream integration evidence

Scope: Python 3.11, Snakemake 8.30.0, invented downstream observations only.
The direct dependencies are pinned in `requirements-integration.txt`; tested
transitive versions are retained in `constraints-integration.txt`. This records
one local dependency resolution, not cross-platform scientific validation.

## Commands

From the repository root in the installed Python 3.11 environment:

```bash
python -m ruff check projects/Genomic_Ancestry/scripts tests/test_assign_population.py tests/test_extract_pcs.py tests/test_genomic_workflow.py tests/test_workflow_scope.py
python -m ruff format --check projects/Genomic_Ancestry/scripts/workflow_config.py tests/test_genomic_workflow.py tests/test_workflow_scope.py
python -m pytest tests/test_extract_pcs.py tests/test_assign_population.py tests/test_genomic_workflow.py tests/test_workflow_scope.py -q
snakemake --snakefile projects/Genomic_Ancestry/Snakefile --directory projects/Genomic_Ancestry --cores 1
git diff --check
```

Recorded local checks on 14 December 2026:

- 22 scoped tests: original parsing/classification references, workflow-scope
  guards, complete downstream DAG from a clean project copy, configurable
  one-sample override, empty/duplicate/unsafe manifests, missing CRAM inputs,
  missing marker-bundle components and wrapper argument forwarding.
- Four output tables agree with committed synthetic expectations within 1e-12.
- Four PNG plots decode, exceed minimum dimensions, and have nonblank image
  variation. Two representative 2D/3D plots were also visually inspected.
- A second run is a no-op; a separate sample manifest/output directory selects
  only demo_b and produces the expected DEMO_B assignment.
- No credentials, genomic records, real cohort or reference downloads are used.
  The default DAG has five jobs and no VerifyBamID2 job.
- Lint, formatting of new/changed helper tests, and diff whitespace checks pass.

## Failures corrected during development

The first local integration attempt was blocked by Snakemake's macOS source-cache
permissions; a permitted rerun executed the workflow. The initial README command
using only `--directory` could not find the Snakefile from the repository root;
the documented/CI command now passes an explicit `--snakefile` and was executed
successfully. Ruff identified formatting differences in the new helpers/tests;
those files were formatted before final checks. No failing scientific result was
reinterpreted as success.

## CRAM/reference boundary

The wrapper's test uses a fake executable to verify arguments and quoting. Empty
file placeholders test configuration errors only. Neither is an execution test
of VerifyBamID2. Its declared CLI/reference contract was checked against the
[upstream documentation](https://github.com/Griffan/VerifyBamID) and
[Bioconda recipe](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/verifybamid2):
SVD prefix components are `.mu`, `.UD`, `.bed`; the separate sample-PC table is
also required for this project's reference-population classifier. Do not confuse
that table with a marker/loading resource or assume unrelated PCs are aligned.

The Conda environment (including VerifyBamID2 2.1.0 and samtools 1.21) is declared
but was not solved/executed locally. Real CRAM decoding, reference/build matching,
quality of population labels, coordinate compatibility, cohort accuracy and
clinical suitability remain unvalidated. No full CRAM-to-results claim is made.
Completed CRISPR/quantum studies and the FeNNol-PMC submodule were not rerun.

CI has a scoped downstream Snakemake step and uploads its synthetic tables/plots.
The repository's historical unit-only passes are not described as integration
runs. The accompanying PR's checks provide the current Linux CI result.
