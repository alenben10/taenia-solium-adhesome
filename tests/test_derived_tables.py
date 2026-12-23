"""Checks for the offline manuscript reporting archive."""

import json
from zipfile import ZipFile

import pytest

from scripts import derived_tables as archive
from scripts import revision_statistics as revision


@pytest.fixture
def snapshot(tmp_path):
    """Two paths share the same content, like the repeated culture contrasts."""
    names = ("data/analysis/a.csv", "data/analysis/b.csv")
    manifest = {"files": [{"path": name} for name in reversed(names)]}
    (tmp_path / "data/analysis").mkdir(parents=True)
    paths = [tmp_path / name for name in names]
    for path in paths:
        path.write_bytes(b"n\n17\n")
    archive.build(tmp_path, manifest)
    for path in paths:
        path.unlink()
    return manifest, paths


def test_archive_reproducible_and_idempotent(tmp_path, snapshot):
    manifest, paths = snapshot
    with ZipFile(tmp_path / archive.ARCHIVE) as zipped:
        assert zipped.namelist() == ["data/analysis/a.csv"]
    assert archive.verify(tmp_path, manifest) == 0
    assert not any(path.exists() for path in paths)
    assert archive.verify(tmp_path, manifest, restore=True) == 2
    assert archive.verify(tmp_path, manifest, restore=True) == 0
    assert all(path.read_bytes() == b"n\n17\n" for path in paths)
    checksum = manifest["archive_sha256"]
    archive.build(tmp_path, manifest)
    assert manifest["archive_sha256"] == checksum


def test_restore_refuses_overwrite_before_writing(tmp_path, snapshot):
    manifest, (missing, changed) = snapshot
    changed.write_bytes(b"unpublished")
    with pytest.raises(ValueError, match="Refusing to overwrite"):
        archive.verify(tmp_path, manifest, restore=True)
    assert changed.read_bytes() == b"unpublished"
    assert not missing.exists()


def test_reject_corrupt_archive_and_member(tmp_path, snapshot):
    manifest, paths = snapshot
    manifest["files"][1]["sha256"] = "wrong"
    with pytest.raises(ValueError, match="member checksum"):
        archive.verify(tmp_path, manifest, restore=True)
    with (tmp_path / archive.ARCHIVE).open("ab") as stream:
        stream.write(b"bad")
    with pytest.raises(ValueError, match="Archive checksum"):
        archive.verify(tmp_path, manifest, restore=True)
    assert not any(path.exists() for path in paths)


@pytest.mark.parametrize(
    "name", ["data/analysis/../../outside.csv", "data/raw/private.fasta"]
)
def test_reject_invalid_restore_target(tmp_path, snapshot, name):
    manifest, _ = snapshot
    manifest["files"][0]["path"] = name
    with pytest.raises(ValueError, match="Invalid archive target"):
        archive.verify(tmp_path, manifest, restore=True)


def test_archive_covers_release_inputs():
    root = archive.ROOT
    manifest = json.loads((root / archive.MANIFEST).read_text(encoding="utf-8"))
    archive.verify(root, manifest)
    entries = {f["path"]: f for f in manifest["files"]}
    figures = json.loads((root / "figures/figures_manifest.json").read_text())
    # A small number of source records are versioned directly in Git.
    tracked = {"data/analysis/g4_engine_benchmark/g4_gate_decision.json"}
    for figure in figures.values():
        for source, sha in figure["sources"].items():
            if source in tracked:
                assert archive.digest((root / source).read_bytes()) == sha
            else:
                assert entries[source]["sha256"] == sha
    stats = "data/analysis/revision_statistics/"
    with ZipFile(root / archive.ARCHIVE) as zipped:
        cache = revision.verified_source_manifest(
            zipped.read(entries[stats + "analysis_manifest.json"]["member"])
        )
    assert set(cache["sources"]) == set(manifest["excluded_external_inputs"])
    for path, sha in cache["inputs"].items():
        if path in cache["sources"]:
            assert cache["sources"][path] == manifest["external_sources"][path]
        elif not path.endswith(".py"):  # Script hashes checked by verified_source_manifest.
            assert entries[path]["sha256"] == sha
    for name, sha in cache["outputs"].items():
        assert entries[stats + name]["sha256"] == sha
