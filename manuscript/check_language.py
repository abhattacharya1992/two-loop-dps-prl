#!/usr/bin/env python3
"""Check the agreed manuscript prose rules, excluding comments and literal paths."""
from pathlib import Path
import re
import sys

root = Path(__file__).resolve().parent
pattern = re.compile(r"\bremainders?\b|\bvirtualit(?:y|ies)\b|physical-region|amplitude-level|higher-order|vector-boson|leading-power|incoming-gluon|Grammer--Yennie|(?<![+-])---(?![+-])|[—–]", re.I)
errors = []
for name in ["letter.tex", "supplement.tex", "pinch_checks.tex", *[str(p.relative_to(root)) for p in sorted((root / "figures").glob("*.tex")) + sorted((root / "tables").glob("*.tex"))]]:
    for number, raw in enumerate((root / name).read_text().splitlines(), 1):
        line = re.split(r"(?<!\\)%", raw, maxsplit=1)[0]
        line = re.sub(r"\\(?:texttt|url)\{[^}]*\}", "", line)
        if pattern.search(line):
            errors.append(f"{name}:{number}: {raw}")
if errors:
    print("\n".join(errors), file=sys.stderr)
    sys.exit(1)
print("PASS: agreed manuscript prose checks")
