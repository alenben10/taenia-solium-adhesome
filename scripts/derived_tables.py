#!/usr/bin/env python3
"""Build, check or restore the reporting tables listed in data/derived_tables_manifest.json.

Only the build command writes the archive or updates its checksums. To change
its contents, edit the manifest's files list, then build from a complete copy.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = "data/derived_tables_manifest.json"
ARCHIVE = "data/derived_tables.zip"


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def inputs(root, manifest):
    files = {}
    for item in manifest["files"]:
        name = item["path"]
        path = root / name
        if (
            name in files
            or path.relative_to(root).as_posix() != name
            or not name.startswith(("data/analysis/", "data/raw/"))
            or ".." in path.parts
            or path.resolve() != path
            or path.suffix not in {".csv", ".tsv", ".json", ".sf", ".xlsx", ".sha256"}
        ):
            raise ValueError(f"Invalid archive target {name!r}")
        files[name] = path
    if not files:
        raise ValueError("No files to archive")
    return files


def build(root, manifest):
    files = inputs(root, manifest)
    entries, members = [], {}
    with TemporaryDirectory(dir=root / "data") as temp:
        output = Path(temp) / "tables.zip"
        with ZipFile(output, "w") as archive:
            for name, path in sorted(files.items()):
                data = path.read_bytes()
                sha = digest(data)
                # Equal culture contrasts across QC profiles need only one member.
                member = members.setdefault(sha, name)
                if member == name:
                    entry = ZipInfo(name)  # Fixed timestamp and permissions
                    entry.create_system = 3
                    entry.external_attr = 0o100644 << 16
                    archive.writestr(entry, data, compress_type=ZIP_DEFLATED)
                entries.append(
                    dict(path=name, member=member, bytes=len(data), sha256=sha)
                )
        manifest.update(archive_sha256=digest(output.read_bytes()), files=entries)
        index = Path(temp) / "tables.json"
        index.write_text(
            json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        output.replace(root / ARCHIVE)
        index.replace(root / MANIFEST)


def verify(root, manifest, restore=False):
    """Check all members and any existing targets before writing missing files."""
    files = inputs(root, manifest)
    output = root / ARCHIVE
    if digest(output.read_bytes()) != manifest["archive_sha256"]:
        raise ValueError(f"Archive checksum mismatch for {ARCHIVE}")
    pending = []
    with ZipFile(output) as archive:
        members = {entry["member"] for entry in manifest["files"]}
        if sorted(archive.namelist()) != sorted(members) or not members <= files.keys():
            raise ValueError("Unexpected ZIP contents")
        for entry in manifest["files"]:
            member, path = entry["member"], files[entry["path"]]
            if (
                archive.getinfo(member).file_size != entry["bytes"]
                or digest(archive.read(member)) != entry["sha256"]
            ):
                raise ValueError(f"Archive member checksum mismatch for {member}")
            if restore:
                if not path.exists():
                    pending.append((path, member))
                elif digest(path.read_bytes()) != entry["sha256"]:
                    raise ValueError(f"Refusing to overwrite different file {path}")
        for path, member in pending:
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                stream.write(archive.read(member))
    return len(pending)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("build", "verify", "restore"))
    command = parser.parse_args().command
    manifest = json.loads((ROOT / MANIFEST).read_text(encoding="utf-8"))
    if command == "build":
        build(ROOT, manifest)
    count = verify(ROOT, manifest, command == "restore")
    print(
        f"Verified {len(manifest['files'])} reporting inputs. SHA-256 {manifest['archive_sha256']}"
    )
    if command == "restore":
        print(f"Restored {count} missing files.")


if __name__ == "__main__":
    main()
