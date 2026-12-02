#!/usr/bin/env python3
"""Run the eight documented analytical checks in a clean scratch copy.

The scripts check particular region identities, not full QCD factorisation.
Keep source files unchanged; collect the per-command logs, result JSON and
a summary even when one of the commands fails.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import sympy

ROOT = Path(__file__).resolve().parent
# label, script, arguments, generated JSON, expected check count (if reported)
CHECKS = [
    ("static", "static_overlaps/overlaps/independent_static_and_regions.py", [],
     "static_overlaps/overlaps/independent_static_and_regions.json", 18),
    ("causal", "shifted_glauber/derive_causal_glauber.py", [],
     "shifted_glauber/causal_glauber_results.json", 21),
    ("ordered", "shifted_glauber/derive_ordered_overlap.py", [],
     "shifted_glauber/ordered_overlap_results.json", 12),
    ("quark", "shifted_glauber/quark/derive_glauber_current.py", [],
     "shifted_glauber/quark/glauber_current_results.json", 39),
    ("transverse", "shifted_glauber/quark/derive_transverse_overlap.py", [],
     "shifted_glauber/quark/transverse_overlap_results.json", 8),
    ("regions", "shifted_glauber/regions/derive_region_identities.py", [],
     "shifted_glauber/regions/region_identities.json", None),
    ("gluon_poles", "shifted_glauber/gluon/abstract_glauber_tensor.py", ["--model", "both"],
     "shifted_glauber/gluon/abstract_glauber_both.json", 54),
    ("gluon_contacts", "shifted_glauber/gluon/abstract_glauber_tensor.py",
     ["--model", "both", "--contacts"],
     "shifted_glauber/gluon/abstract_glauber_contacts_both.json", 84),
]


def validate_result(label, data, expected, stdout):
    if data.get("all_passed") is False or data.get("failures"):
        raise ValueError("Result reports failed identities")
    if label == "regions":
        if json.loads(stdout).get("all_exact_checks_passed") is not True:
            raise ValueError("Missing region identity success marker")
        if data.get("new_calculation") is not True:
            raise ValueError("Missing region result")
        return "exact identities passed"
    if label.startswith("gluon_"):
        if not all(all(values) for values in data["checks"].values()):
            raise ValueError("Failed gluon tensor identity")
        count = sum(len(values) for values in data["checks"].values())
    else:
        count = len(data["checks"])
        if any(row.get("passed") is False for row in data["checks"]):
            raise ValueError("Failed reported identity")
    if count != expected:
        raise ValueError(f"Expected {expected} checks; found {count}")
    return f"{count}/{expected} identities passed"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path,
                        help="New directory for logs, JSON results and summary")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out / "logs").mkdir()
    (out / "results").mkdir()
    env = dict(os.environ)
    env.pop("PYTHONOPTIMIZE", None)
    env["PYTHONHASHSEED"] = "0"
    summary = [
        f"Python: {sys.version.split()[0]}",
        f"SymPy: {sympy.__version__}",
        f"Source: {env.get('GITHUB_SHA', 'local execution')}",
        "Scope: specified analytic identities, not a complete QCD region theorem.",
    ]
    print("\n".join(summary), flush=True)
    rows = []
    with tempfile.TemporaryDirectory(prefix="dps-analytic-") as tmp:
        work = Path(tmp)
        hashes = {}
        for name in sorted({item[1] for item in CHECKS}):
            src = ROOT / name
            dest = work / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dest)
            hashes[name] = hashlib.sha256(src.read_bytes()).hexdigest()
        (out / "source-sha256.json").write_text(json.dumps(hashes, indent=2) + "\n")
        for label, script, flags, result, expected in CHECKS:
            command = [sys.executable, script, *flags]
            log = out / "logs" / f"{label}.log"
            start = time.monotonic()
            record = {"check": label, "command": command}
            stdout = ""
            try:
                target = work / result
                # Do not accept a JSON file left by an earlier command.
                target.unlink(missing_ok=True)
                proc = subprocess.run(command, cwd=work, env=env,
                                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                      text=True, timeout=1800, check=False)
                stdout = proc.stdout
                record["exit_code"] = proc.returncode
                if proc.returncode != 0:
                    raise ValueError(f"exit code {proc.returncode}")
                data = json.loads(target.read_text())
                record["result"] = validate_result(label, data, expected, stdout)
                shutil.copy2(target, out / "results" / f"{label}.json")
                record["passed"] = True
            except Exception as exc:
                if isinstance(exc, subprocess.TimeoutExpired):
                    raw = exc.stdout or ""
                    stdout = raw.decode(errors="replace") if isinstance(raw, bytes) else raw
                record.update(passed=False, result=str(exc))
            finally:
                log.write_text(stdout)
                record["seconds"] = round(time.monotonic() - start, 3)
                rows.append(record)
                line = (f"{label}: {'PASS' if record['passed'] else 'FAIL'} "
                        f"({record['result']}; {record['seconds']:.3f} s)")
                print(line, flush=True)
                summary.append(line)
    passed = sum(row["passed"] for row in rows)
    summary.append(f"Analytical commands passed: {passed}/{len(CHECKS)}")
    (out / "summary.txt").write_text("\n".join(summary) + "\n")
    (out / "summary.json").write_text(json.dumps(rows, indent=2) + "\n")
    print(summary[-1], flush=True)
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
