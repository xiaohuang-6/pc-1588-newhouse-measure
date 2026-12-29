#!/usr/bin/env python3
"""Build or verify SHA-256 manifest.json for PC-1588."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from guard import check, require_unoptimized

EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json", "cpp/crosscheck"}


def iter_files() -> list[Path]:
    files = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.as_posix() in EXCLUDE_FILES:
            continue
        if rel.suffix in (".pyc", ".pyo", ".pdf", ".tex"):
            continue
        files.append(p)
    return files


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build() -> None:
    entries = {}
    for p in iter_files():
        rel = p.relative_to(ROOT).as_posix()
        entries[rel] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }
    manifest = {
        "schema": "pc-manifest/1",
        "problem": "PC-1588",
        "file_count": len(entries),
        "files": entries,
    }
    (ROOT / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"Wrote manifest.json ({len(entries)} files)")


def verify() -> None:
    mpath = ROOT / "manifest.json"
    check(mpath.is_file(), "manifest.json missing")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    files = manifest.get("files", {})
    check(manifest.get("file_count") == len(files), "file_count mismatch")

    # Check zero .pyc/.pdf/.tex anywhere in repo
    bad = [
        p.relative_to(ROOT).as_posix()
        for p in ROOT.rglob("*")
        if p.is_file() and ".git" not in p.relative_to(ROOT).parts and p.suffix in (".pyc", ".pyo", ".pdf", ".tex")
    ]
    check(len(bad) == 0, f"Forbidden files present: {bad}")

    actual = {p.relative_to(ROOT).as_posix(): p for p in iter_files()}
    check(set(actual.keys()) == set(files.keys()),
          f"Manifest set mismatch: extra={set(actual)-set(files)} missing={set(files)-set(actual)}")
    for rel, meta in sorted(files.items()):
        p = actual[rel]
        check(p.stat().st_size == meta["bytes"], f"Size mismatch: {rel}")
        check(sha256_file(p) == meta["sha256"], f"SHA-256 mismatch: {rel}")
    print(f"MANIFEST VERIFIED: {len(files)} files OK")


if __name__ == "__main__":
    require_unoptimized()
    if len(sys.argv) > 1 and sys.argv[1] == "--build":
        build()
    else:
        verify()
