#!/usr/bin/env python3
"""Validate Markdown math delimiters, header rules, and leak hygiene."""
from __future__ import annotations

import re
import sys
from pathlib import Path

LEAK_PATTERNS = [
    re.compile(r"/pscratch/sd/[a-z]/[A-Za-z0-9_]+"),
    re.compile(r"/global/homes/[a-z]/[A-Za-z0-9_]+"),
    re.compile(r"\bgh[opsu]_[A-Za-z0-9_]{10,}\b"),
    re.compile(r"\bm[0-9]{4}(?:_g)?\b"),
    re.compile(r"\bnid[0-9]{4,}\b"),
    re.compile(r"\blogin[0-9]{2,}\b"),
    re.compile(r"\b[A-Za-z0-9._%+-]+@(?!users\.noreply\.github\.com\b)[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b"),
]

REF_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]


def check_markdown_text(text: str, label: str, check_issue_headers: bool = False) -> list[str]:
    errs = []
    # Strip fenced code blocks before checking $ / $$ and ###
    in_fence = False
    fence_char = ""
    non_code_lines = []
    for i, line in enumerate(text.splitlines(), 1):
        stripped = line.lstrip()
        if stripped.startswith(">") and "```math" in stripped:
            errs.append(f"{label}:{i}: forbidden '> ```math' blockquote math fence")
        if stripped.startswith("```"):
            if not in_fence:
                in_fence = True
                fence_char = "```"
            elif fence_char == "```":
                in_fence = False
            continue
        if in_fence:
            continue
        non_code_lines.append((i, line))

    if in_fence:
        errs.append(f"{label}: unclosed code fence")

    # Check nested ### (i.e. #### or indented ###)
    for i, line in non_code_lines:
        if line.startswith(" ") and line.lstrip().startswith("### "):
            errs.append(f"{label}:{i}: nested/indented '### ' header")
        if line.startswith("####"):
            errs.append(f"{label}:{i}: nested '####' header")

    if check_issue_headers:
        hdrs = [line for _, line in non_code_lines if line.startswith("### ")]
        if hdrs != REF_HEADERS:
            errs.append(f"{label}: headers mismatch! got {len(hdrs)}: {hdrs}")

    # Strip inline backticks before checking $ / $$ balance
    cleaned = "\n".join(line for _, line in non_code_lines)
    cleaned = re.sub(r"`[^`\n]*`", "", cleaned)
    # Count unescaped $$
    dd = len(re.findall(r"(?<!\\)\$\$", cleaned))
    if dd % 2 != 0:
        errs.append(f"{label}: unbalanced $$ delimiters (count={dd})")
    # Remove $$ pairs and count remaining unescaped $
    rem = re.sub(r"(?<!\\)\$\$", "", cleaned)
    sd = len(re.findall(r"(?<!\\)\$", rem))
    if sd % 2 != 0:
        errs.append(f"{label}: unbalanced $ delimiters (count={sd})")

    # Leak scan on full raw text
    for pat in LEAK_PATTERNS:
        m = pat.search(text)
        if m:
            errs.append(f"{label}: LEAK pattern matched: {pat.pattern!r}")

    return errs


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    targets = []
    check_issue = False
    if len(sys.argv) > 1:
        for arg in sys.argv[1:]:
            if arg == "--issue":
                check_issue = True
            else:
                targets.append(Path(arg))
    else:
        for fn in ["README.md", "proof.md", "log.md"]:
            p = root / fn
            if p.is_file():
                targets.append(p)

    all_errs = []
    for p in targets:
        text = p.read_text(encoding="utf-8")
        all_errs.extend(check_markdown_text(text, str(p), check_issue_headers=(check_issue and p.name.startswith("issue"))))

    # Leak scan across scripts, cpp, tests, data, trace
    leak_hits = 0
    for sub in ["scripts", "cpp", "tests", "data", "trace"]:
        d = root / sub
        if not d.is_dir():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file() or p.suffix in (".pyc", ".pyo") or p.name == "crosscheck":
                continue
            txt = p.read_text(encoding="utf-8", errors="replace")
            for pat in LEAK_PATTERNS:
                if pat.search(txt):
                    all_errs.append(f"LEAK {p.relative_to(root)}: {pat.pattern}")
                    leak_hits += 1

    if all_errs:
        for e in all_errs:
            print("ERROR:", e)
        sys.exit(1)
    print(f"DOC_AND_HYGIENE OK: {len(targets)} markdown file(s), LEAK_HITS={leak_hits}")


if __name__ == "__main__":
    main()
