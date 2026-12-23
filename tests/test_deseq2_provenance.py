"""Exercise prospective provenance with simulated subprocess output and no fits."""

import hashlib
import json
from pathlib import Path
from subprocess import CompletedProcess

import pandas as pd
import pytest

from analysis import analyze_rnaseq_expression as rnaseq
from scripts import revision_statistics as revision


@pytest.mark.parametrize(
    ("paired", "shared"),
    [
        (("default", "standard"), ("poscounts_fallback", "gene_wise_fallback")),
        (("default", "gene_wise_fallback"), ("poscounts_fallback", "standard")),
        (("not_fitted_no_genes",), ("not_fitted_no_genes",)),
    ],
)
def test_fit_choices_in_manifest(tmp_path, monkeypatch, paired, shared):
    runs = []
    for group in "ABCD":
        for i in (1, 2):
            label = f"{group}{i}"
            runs.append(
                dict(
                    bioproject="demo",
                    run_accession=label,
                    condition=group,
                    sample_pair_id=str(i) if group in "AB" else None,
                )
            )
            folder = tmp_path / label
            folder.mkdir()
            (folder / "quant.sf").write_text("Name\tTPM\tNumReads\nx\t1\t5\n")
    contrasts = [
        dict(name=a + b, case_condition=a, control_condition=b, paired=a == "A")
        for a, b in ("AB", "CD", "DC")
    ]
    source = tmp_path / "inputs.json"
    source.write_text(
        json.dumps(dict(runs=runs, studies={"demo": {"contrasts": contrasts}}))
    )
    catalog = tmp_path / "catalog.csv"
    catalog.write_text("Gene_ID,Protein_Family\nx,example\n")

    def simulated_r(command, **kwargs):
        script = Path(command[1])
        text = script.read_text()
        folder = script.parent
        assert f'fit_record <- "{folder / "deseq2_fit.txt"}"' in text
        assert 'size_factor_method <<- "poscounts_fallback"' in text
        assert 'dispersion_fit <<- "gene_wise_fallback"' in text
        assert 'writeLines("not_fitted_no_genes", fit_record)' in text
        assert "writeLines(c(size_factor_method, dispersion_fit), fit_record)" in text
        study = script.name == "run_deseq2_study.R"
        fields = shared if study else paired
        (folder / "deseq2_fit.txt").write_text("\n".join(fields) + "\n")
        norm = pd.read_csv(folder / "counts.csv")
        result = "Gene_ID,log2FoldChange,stat,pvalue,padj\n"
        if len(fields) == 2:
            result += "x,0.5,1,0.3,0.4\n"
        else:
            norm = norm.iloc[:0]
        norm.to_csv(folder / "deseq2_norm_counts.csv", index=False)
        for name in (
            ["contrast_0.csv", "contrast_1.csv"] if study else ["deseq2_out.csv"]
        ):
            (folder / name).write_text(result)
        return CompletedProcess(command, 0)

    monkeypatch.setattr(
        rnaseq, "_resolve_de_engine", lambda *_: ("deseq2", "mock", None)
    )
    monkeypatch.setattr(rnaseq.subprocess, "run", simulated_r)
    monkeypatch.setattr(
        rnaseq, "run_pairing_sensitivity", lambda **_: (pd.DataFrame(), {})
    )
    monkeypatch.setattr(
        rnaseq, "compute_adhesome_enrichment", lambda **_: pd.DataFrame()
    )
    output = tmp_path / "output"
    rnaseq.run_rnaseq_analysis(
        tmp_path, source, output, catalog, exclude_failed_qc=False
    )
    manifest = json.loads((output / "rnaseq_analysis_manifest.json").read_text())
    study = manifest["studies"]["demo"]
    expected = {"size_factor_method": shared[0], "dispersion_fit": shared[-1]}
    assert study["shared_dispersion_deseq2_model"]["deseq2_fit"] == expected
    for entry in study["outputs"]:
        fields = paired if entry["paired"] else shared
        assert entry["deseq2_fit"] == {
            "size_factor_method": fields[0],
            "dispersion_fit": fields[-1],
        }
        table = pd.read_csv(output / entry["file"])
        assert "dispersion_fit" not in table and "size_factor_method" not in table
        assert entry["n_tested"] == int(len(fields) == 2)


def test_missing_or_ambiguous_fit_is_never_assumed_standard(tmp_path):
    path = tmp_path / "fit.txt"
    with pytest.raises(FileNotFoundError):
        rnaseq._read_deseq2_fit(path)
    for invalid in (
        "",
        "default",
        "default\nunknown",
        "poscounts_fallback\nstandard\nextra",
    ):
        path.write_text(invalid)
        with pytest.raises(ValueError, match="Invalid DESeq2 fit"):
            rnaseq._read_deseq2_fit(path)


def test_historical_cache_requires_exact_manifest_and_both_script_versions(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(revision, "ROOT", tmp_path)
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    script = scripts / "demo.py"
    script.write_bytes(b"logging")
    monkeypatch.setattr(revision, "SCRIPT_INPUTS", (script,))
    path = "scripts/demo.py"
    old = hashlib.sha256(b"original").hexdigest()
    current = revision.digest(script)
    raw = json.dumps({"inputs": {path: old}}).encode()
    pins = {
        "rc1_manifest_sha256": hashlib.sha256(raw).hexdigest(),
        "scripts": {path: {"rc1_sha256": old, "rc2_sha256": current}},
    }
    record = scripts / "rc1_source_provenance.json"
    record.write_text(json.dumps(pins))
    assert revision.verified_source_manifest(raw) == json.loads(raw)
    with pytest.raises(ValueError, match="stale script"):
        revision.verified_source_manifest(raw + b" ")
    script.write_bytes(b"unrecorded change")
    with pytest.raises(ValueError, match="stale RC2"):
        revision.verified_source_manifest(raw)
    script.write_bytes(b"logging")
    pins["scripts"][path]["rc1_sha256"] = "wrong"
    record.write_text(json.dumps(pins))
    with pytest.raises(ValueError, match="Wrong RC1"):
        revision.verified_source_manifest(raw)
    # A prospective run pins its own scripts directly.
    record.unlink()
    future = {"inputs": {path: current}, "deseq2_fits": []}
    assert revision.verified_source_manifest(json.dumps(future).encode()) == future
