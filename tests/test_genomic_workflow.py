"""Run the real Snakemake DAG on invented downstream observations only."""

import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest
from PIL import Image, ImageStat

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "projects/Genomic_Ancestry"
spec = importlib.util.spec_from_file_location(
    "workflow_config", PROJECT / "scripts/workflow_config.py"
)
workflow_config = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow_config)


def run_workflow(project, *args):
    env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(project / ".mplcache"))
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    return subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "--directory",
            str(project),
            "--snakefile",
            str(project / "Snakefile"),
            "--cores",
            "1",
            *args,
        ],
        cwd=project.parent,
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )


def test_downstream_integration_from_clean_project_copy(tmp_path):
    project = tmp_path / "fresh clone with spaces" / "Genomic_Ancestry"
    shutil.copytree(
        PROJECT,
        project,
        ignore=shutil.ignore_patterns("output", ".snakemake", "__pycache__"),
    )
    result = run_workflow(project)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "localrule verify_bamid" not in result.stderr
    output = project / "output/demo"
    expected = project / "fixtures/synthetic/expected"
    for relative in (
        "final/Contamination.txt",
        "final/Populations.txt",
        "ancestry/reference_pcs.tsv",
        "ancestry/study_pcs.tsv",
    ):
        pd.testing.assert_frame_equal(
            pd.read_csv(output / relative, sep="\t"),
            pd.read_csv(expected / Path(relative).name, sep="\t"),
            check_exact=False,
            atol=1e-12,
            rtol=1e-12,
        )
    plot_spec = json.loads((expected / "plots.json").read_text())
    for filename in plot_spec:
        with Image.open(output / "plots" / filename) as image:
            assert image.format == "PNG"
            assert image.width >= 1000 and image.height >= 1000
            assert max(ImageStat.Stat(image.convert("RGB")).stddev) > 10
    # A second run must recognize the completed DAG rather than regenerating it.
    before = {p: p.stat().st_mtime_ns for p in output.rglob("*") if p.is_file()}
    repeated = run_workflow(project)
    assert repeated.returncode == 0, repeated.stdout + repeated.stderr
    assert before == {p: p.stat().st_mtime_ns for p in output.rglob("*") if p.is_file()}


def test_configured_sample_manifest_and_output_directory(tmp_path):
    project = tmp_path / "alternate"
    shutil.copytree(
        PROJECT,
        project,
        ignore=shutil.ignore_patterns("output", ".snakemake", "__pycache__"),
    )
    manifest = project / "config/one-sample.tsv"
    manifest.write_text(
        "sample\tancestry\tselfsm\ndemo_b\tfixtures/synthetic/demo_b.Ancestry\tfixtures/synthetic/demo_b.selfSM\n"
    )
    result = run_workflow(
        project,
        "--config",
        "samples=config/one-sample.tsv",
        "output_dir=output/alternate",
    )
    assert result.returncode == 0, result.stdout + result.stderr
    table = pd.read_csv(project / "output/alternate/final/Populations.txt", sep="\t")
    assert table["SAMPLE"].tolist() == ["demo_b"]
    assert table["POPULATION"].tolist() == ["DEMO_B"]
    assert not (project / "output/demo").exists()


def minimal_config(manifest):
    return {
        "mode": "downstream",
        "samples": str(manifest),
        "references": {
            "pcs": "fixtures/synthetic/reference.V",
            "populations": "fixtures/synthetic/populations.txt",
        },
    }


@pytest.mark.parametrize(
    "sample_rows, message",
    [
        ("", "at least one sample"),
        ("demo\tx\ty\ndemo\tx\ty\n", "Duplicate sample"),
        ("../unsafe\tx\ty\n", "Sample IDs"),
    ],
)
def test_manifest_rejects_ambiguous_or_unsafe_samples(tmp_path, sample_rows, message):
    # Point duplicate rows at existing files so duplicate validation is reached.
    ancestry = PROJECT / "fixtures/synthetic/demo_a.Ancestry"
    selfsm = PROJECT / "fixtures/synthetic/demo_a.selfSM"
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        "sample\tancestry\tselfsm\n"
        + sample_rows.replace("\tx\ty", f"\t{ancestry}\t{selfsm}")
    )
    with pytest.raises(ValueError, match=message):
        workflow_config.load_settings(minimal_config(manifest), PROJECT)


def test_cram_mode_requires_real_external_inputs(tmp_path):
    manifest = tmp_path / "samples.tsv"
    manifest.write_text("sample\tcram\nexample\t/not/a/real/input.cram\n")
    config = minimal_config(manifest)
    config["mode"] = "cram"
    with pytest.raises(ValueError, match="Missing example cram"):
        workflow_config.load_settings(config, PROJECT)


def test_wrapper_uses_explicit_reference_and_output_paths(tmp_path):
    # Argument-contract check only: a fake binary is not VerifyBamID2 validation.
    recorder = tmp_path / "record.json"
    fake = tmp_path / "verifybamid2"
    fake.write_text(
        f"#!{sys.executable}\nimport json,sys\nfrom pathlib import Path\nPath({str(recorder)!r}).write_text(json.dumps(sys.argv[1:]))\n"
    )
    fake.chmod(0o755)
    output = tmp_path / "nested output" / "custom_sample"
    args = [
        "input with spaces.cram",
        "matching ref.fa",
        "reference bundle/prefix",
        str(output),
    ]
    env = dict(os.environ, PATH=str(tmp_path) + os.pathsep + os.environ["PATH"])
    subprocess.run(
        ["bash", str(PROJECT / "scripts/run_verifybamid.sh"), *args],
        env=env,
        check=True,
    )
    assert json.loads(recorder.read_text()) == [
        "--BamFile",
        args[0],
        "--Reference",
        args[1],
        "--SVDPrefix",
        args[2],
        "--NumPC",
        "4",
        "--NumThread",
        "1",
        "--Output",
        args[3],
    ]
    assert output.parent.is_dir()


@pytest.mark.parametrize("missing", [".bed", ".UD", ".mu"])
def test_cram_configuration_requires_complete_marker_bundle(tmp_path, missing):
    # Empty placeholders only exercise configuration validation, never the binary.
    cram = tmp_path / "example.cram"
    fasta = tmp_path / "reference.fa"
    for path in (cram, Path(str(cram) + ".crai"), fasta, Path(str(fasta) + ".fai")):
        path.touch()
    prefix = tmp_path / "panel"
    for suffix in (".mu", ".UD", ".bed"):
        if suffix != missing:
            Path(str(prefix) + suffix).touch()
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(f"sample\tcram\nexample\t{cram}\n")
    config = minimal_config(manifest)
    config["mode"] = "cram"
    config["references"].update(fasta=str(fasta), svd_prefix=str(prefix))
    with pytest.raises(ValueError, match="Missing SVD"):
        workflow_config.load_settings(config, PROJECT)
