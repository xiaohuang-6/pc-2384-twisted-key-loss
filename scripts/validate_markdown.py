"""Validate Markdown math balance, heading structure, and leak/hygiene checks."""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REPO_ROOT, enforce_no_optimize  # noqa: E402

LEAK_TOKENS = [
    "/pscratch",
    "/global/homes",
    "/global/cfs",
    "login03",
    "xhuang6",
    "gho_",
    "ghp_",
    "github_pat_",
    "sk-proj-",
    "sk-ant-",
]


def check_math_and_headers(md_path: Path) -> None:
    text = md_path.read_text(encoding="utf-8")
    lines = text.splitlines()
    in_fence = False
    clean_lines: list[str] = []
    for idx, ln in enumerate(lines, start=1):
        if re.match(r"^\s*```", ln):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        if re.match(r"^[ \t]+### ", ln):
            raise AssertionError(f"{md_path.name}:{idx}: nested indented ### header")
        if re.match(r"^#### ", ln):
            raise AssertionError(f"{md_path.name}:{idx}: forbidden #### header")
        if re.match(r"^>\s*```math", ln):
            raise AssertionError(f"{md_path.name}:{idx}: forbidden > ```math block")
        clean_lines.append(ln)

    body = "\n".join(clean_lines)
    # Strip inline code spans before counting $ and $$
    body_nc = re.sub(r"`[^`\n]+`", "", body)
    dd_count = len(re.findall(r"\$\$", body_nc))
    if dd_count % 2 != 0:
        raise AssertionError(f"{md_path.name}: unbalanced $$ ({dd_count})")
    body_nodd = body_nc.replace("$$", "")
    # Count unescaped $
    single_count = len(re.findall(r"(?<!\\)\$", body_nodd))
    if single_count % 2 != 0:
        raise AssertionError(f"{md_path.name}: unbalanced $ ({single_count})")


def main() -> None:
    enforce_no_optimize()
    md_files = sorted(REPO_ROOT.glob("*.md"))
    for mf in md_files:
        check_math_and_headers(mf)

    pyc_count = len([p for p in REPO_ROOT.rglob("*.pyc") if ".git" not in p.parts])
    leak_hits = 0
    for p in sorted(REPO_ROOT.rglob("*")):
        if not p.is_file() or ".git" in p.parts:
            continue
        if p.suffix.lower() in {".png", ".jpg", ".jpeg", ".pdf"}:
            if p.suffix.lower() == ".pdf":
                raise AssertionError(f"PDF redistributed inside repo: {p}")
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for tok in LEAK_TOKENS:
            if tok in txt:
                # Ignore validator itself listing token literals
                if p.name == "validate_markdown.py":
                    continue
                sys.stderr.write(f"LEAK HIT ({tok}) in {p.relative_to(REPO_ROOT)}\n")
                leak_hits += 1

    if pyc_count != 0 or leak_hits != 0:
        sys.exit(1)
    print(f"MARKDOWN/HYGIENE PASS: {len(md_files)} md files, PYC_COUNT={pyc_count}, LEAK_HITS={leak_hits}")


if __name__ == "__main__":
    main()
