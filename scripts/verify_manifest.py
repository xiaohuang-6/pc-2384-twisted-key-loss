"""Build or verify SHA-256 manifest.json over committed repository files."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO_ROOT, enforce_no_optimize  # noqa: E402

SKIP_DIRS = {".git", "__pycache__"}
SKIP_FILES = {"manifest.json"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        if any(part in SKIP_DIRS for part in rel.parts):
            continue
        if rel.name in SKIP_FILES or rel.suffix == ".pyc":
            continue
        out[rel.as_posix()] = sha256_file(p)
    return out


def main() -> None:
    enforce_no_optimize()
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--root", type=str, default=str(REPO_ROOT))
    args = ap.parse_args()

    root = Path(args.root).resolve()
    mpath = root / "manifest.json"
    if args.write:
        files = collect_files(root)
        data = {"schema": "pc-manifest/1", "file_count": len(files), "files": files}
        mpath.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"MANIFEST WRITTEN: {len(files)} files")
        return

    if not mpath.is_file():
        sys.stderr.write(f"ERROR: missing {mpath}\n")
        sys.exit(1)
    expected = json.loads(mpath.read_text(encoding="utf-8"))["files"]
    if root == REPO_ROOT:
        actual = collect_files(root)
        missing = sorted(set(expected) - set(actual))
        extra = sorted(set(actual) - set(expected))
        bad = sorted(k for k in set(expected) & set(actual) if expected[k] != actual[k])
        if missing or extra or bad:
            sys.stderr.write(f"MANIFEST FAIL: missing={missing} extra={extra} bad={bad}\n")
            sys.exit(1)
        print(f"MANIFEST PASS: {len(expected)} files verified")
    else:
        # Partial-root mode (used by isolated tamper tests)
        checked = 0
        for rel, h_exp in sorted(expected.items()):
            p = root / rel
            if rel.startswith("data/"):
                if not p.is_file():
                    sys.stderr.write(f"MANIFEST FAIL: missing {rel}\n")
                    sys.exit(1)
                if sha256_file(p) != h_exp:
                    sys.stderr.write(f"MANIFEST FAIL: bad hash {rel}\n")
                    sys.exit(1)
                checked += 1
        print(f"MANIFEST PARTIAL PASS: {checked} files verified")


if __name__ == "__main__":
    main()
