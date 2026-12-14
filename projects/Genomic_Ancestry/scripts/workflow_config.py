"""Validate ancestry workflow inputs without reading genomic records."""

import csv
from pathlib import Path
import re


def load_settings(config, project):
    project = Path(project)

    def existing(value, label):
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"Configure {label} with a non-empty path")
        path = Path(value)
        path = path if path.is_absolute() else project / path
        if not path.is_file():
            raise ValueError(f"Missing {label}: {path}")
        return str(path.resolve())

    mode = config.get("mode")
    if mode not in {"downstream", "cram"}:
        raise ValueError("mode must be downstream or cram")
    samples_file = existing(config.get("samples"), "samples manifest")
    with open(samples_file, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = (
            {"sample", "ancestry", "selfsm"}
            if mode == "downstream"
            else {"sample", "cram"}
        )
        if not columns.issubset(reader.fieldnames or []):
            raise ValueError(f"Sample manifest requires columns: {sorted(columns)}")
        rows = list(reader)
    if not rows:
        raise ValueError("Sample manifest must contain at least one sample")
    samples = {}
    for row in rows:
        sample = row["sample"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", sample or ""):
            raise ValueError(
                "Sample IDs must use letters, digits, underscores or hyphens"
            )
        if sample in samples:
            raise ValueError(f"Duplicate sample ID: {sample}")
        samples[sample] = {
            key: existing(row[key], f"{sample} {key}") for key in columns - {"sample"}
        }
        if mode == "cram":
            existing(samples[sample]["cram"] + ".crai", f"{sample} CRAM index")
    references = config.get("references", {})
    reference_v = existing(references.get("pcs"), "reference PCs")
    populations = existing(references.get("populations"), "reference populations")
    result = {
        "mode": mode,
        "samples": samples,
        "reference_v": reference_v,
        "populations": populations,
    }
    if mode == "cram":
        fasta = existing(references.get("fasta"), "reference FASTA")
        fasta_index = existing(fasta + ".fai", "FASTA index")
        prefix = references.get("svd_prefix")
        if not isinstance(prefix, str) or not prefix.strip():
            raise ValueError("Configure references.svd_prefix")
        prefix = Path(prefix)
        prefix = prefix if prefix.is_absolute() else project / prefix
        bundle = [
            existing(str(prefix) + suffix, f"SVD {suffix}")
            for suffix in (".mu", ".UD", ".bed")
        ]
        result.update(
            fasta=fasta,
            fasta_index=fasta_index,
            svd_prefix=str(prefix),
            svd_files=bundle,
        )
    output = config.get("output_dir", "output/demo")
    if not isinstance(output, str) or not output.strip():
        raise ValueError("output_dir must be a non-empty path")
    result["output"] = str(Path(output))
    return result
