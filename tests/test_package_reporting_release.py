"""Test packaging on a synthetic working tree without touching the paper."""

import hashlib
import json
from zipfile import ZipFile

import pytest

from scripts import derived_tables, package_reporting_release as release


@pytest.fixture
def project(tmp_path):
    root = tmp_path / "project"
    for name in release.FILES:
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"sample")
    source = "data/analysis/counts.csv"
    (root / source).write_bytes(b"n\n42\n")
    inputs = {"files": [{"path": source}]}
    derived_tables.build(root, inputs)
    (root / source).unlink()  # An unpacked copy is unnecessary.

    figures = {}
    for plate in release.PLATES:
        figures[plate] = {
            "sources": {source: inputs["files"][0]["sha256"]},
            "files": {
                f"{plate}.{ext}": release.fingerprint(b"sample")
                for ext in ("png", "pdf")
            },
        }
    data = json.dumps(figures).encode()
    (root / release.FIGURES).write_bytes(data)
    tracked = dict(path=release.FIGURES, sha256=hashlib.sha256(data).hexdigest())
    runs = dict(path=release.RNA_RUNS, sha256=hashlib.sha256(b"sample").hexdigest())
    (root / release.PROVENANCE).write_text(json.dumps({"manifests": [tracked, runs]}))
    return root


def test_local_release_reproducible_and_scoped(project, tmp_path):
    first = release.build(project, tmp_path / "one")
    for name in (
        ".env",
        "data/raw/reads.fastq",
        "reviews/notes.md",
        "scripts/pubfigs/private.py",
        "manuscript/supplementary_tables/Table_S5_old.csv",
    ):
        extra = project / name
        extra.parent.mkdir(parents=True, exist_ok=True)
        extra.write_bytes(b"private")
    (project / "README.md").touch()
    second = release.build(project, tmp_path / "two")
    assert first.read_bytes() == second.read_bytes()
    with ZipFile(second) as archive:
        prefix = release.RELEASE + "/"
        index = json.loads(archive.read(prefix + release.INDEX))
        assert index["version"] == release.VERSION
        for name in (
            "manuscript/manuscript.md",
            "scripts/build_supplementary_tables.py",
            "manuscript/supplementary_tables/Table_S10.csv",
            derived_tables.ARCHIVE,
            derived_tables.MANIFEST,
            "scripts/rc1_source_provenance.json",
            "tests/test_deseq2_provenance.py",
            release.FIGURES,
        ):
            payload = archive.read(prefix + name)
            assert index["files"][name]["sha256"] == hashlib.sha256(payload).hexdigest()


@pytest.mark.parametrize("linked", [False, True])
def test_release_rejects_missing_files_and_symlinks(project, tmp_path, linked):
    path = project / "README.md"
    path.unlink()
    if linked:
        path.symlink_to(project / "LICENSE")
    with pytest.raises(ValueError, match="Missing or linked"):
        release.build(project, tmp_path)


def test_invalid_rebuild_preserves_existing_candidate(project, tmp_path):
    path = release.build(project, tmp_path)
    (project / f"figures/{release.PLATES[0]}.png").write_bytes(b"new image")
    with pytest.raises(ValueError, match="Stale figure"):
        release.build(project, tmp_path)
    release.verify(path)


def test_release_rejects_stale_sample_metadata(project, tmp_path):
    (project / release.RNA_RUNS).write_text("changed run metadata")
    with pytest.raises(ValueError, match="Stale RNA run metadata"):
        release.build(project, tmp_path)


def test_release_rejects_missing_figure_dependency(project, tmp_path):
    record = project / release.FIGURES
    data = json.loads(record.read_bytes())
    data[release.PLATES[0]]["sources"]["data/analysis/unarchived.csv"] = "missing"
    record.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Missing or stale figure input"):
        release.build(project, tmp_path)


def test_release_detects_changed_member_even_with_new_zip_checksum(project, tmp_path):
    path = release.build(project, tmp_path)
    original = path.rename(tmp_path / "old.zip")
    with ZipFile(original) as src, ZipFile(path, "w") as dst:
        for info in src.infolist():
            data = src.read(info)
            if info.filename == f"{release.RELEASE}/README.md":
                data = b"unexpected"
            dst.writestr(info, data)
    path.with_suffix(".zip.sha256").write_text(release.checksum_line(path))
    with pytest.raises(ValueError, match="Release manifest mismatch"):
        release.verify(path)


def test_release_verification_checks_both_layers(project, tmp_path):
    path = release.build(project, tmp_path)
    with ZipFile(path, "a") as archive:
        archive.writestr("../outside", b"unexpected")
    with pytest.raises(ValueError, match="checksum mismatch"):
        release.verify(path)
    path.with_suffix(".zip.sha256").write_text(release.checksum_line(path))
    with pytest.raises(ValueError, match="Unexpected release paths"):
        release.verify(path)
    assert not (tmp_path / "outside").exists()
