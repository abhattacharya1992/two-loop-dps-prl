#!/usr/bin/env python3
"""Regenerate the transverse-boundary result from this directory's source only."""
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(parents=True, exist_ok=True)
source = HERE / "transverse_log_boundary_check.py"
run = subprocess.run([sys.executable, str(source)], cwd=HERE,
                     text=True, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT)
log = OUT / "transverse_log_boundary_check.log"
log.write_text(run.stdout)
print(run.stdout, end="")
manifest = {
    "status": "PASS" if run.returncode == 0 else "FAIL",
    "exit_code": run.returncode,
    "python": platform.python_version(),
    "source": source.name,
    "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
    "inputs": "Python source only; no archived result is an input.",
    "log": str(log.relative_to(HERE)),
}
if run.returncode == 0:
    fresh = json.loads((OUT / "transverse_log_boundary_checks.json").read_text())
    manifest["check_count"] = fresh["check_count"]
    classification = {
        "status": "EVALUATED_TRANSVERSE_LOG_BLOCK_ONLY",
        "source_check_count": fresh["check_count"],
        "source_coefficient": fresh["source_tensor_prefactor"],
        "outer_scope": (
            "The eta^0 Laurent coefficient of the proper outer longitudinal "
            "answer at fixed transverse invariants. Commutation of this "
            "coefficient extraction with the finite-eta full transverse "
            "integral and original v-boundary forests is not established."
        ),
        "common_width": "a=-i*delta, delta>0",
        "exact_candidate_corners": fresh["exact_candidate_overlaps"],
        "subtracted_block": fresh["subtracted_transverse_block"],
        "nonlocal_finite_difference": fresh["finite_width_nonlocal_proof"]["finite_difference"],
        "IR_width_logs_removed": False,
        "QCD_forest_incidence_established": False,
        "rapidity_renormalized_graph_established": False,
        "eta_transverse_exchange_established": False,
        "complete_E_ps": None,
        "missing_assignments": fresh["missing_assignments"],
        "report_fragment": "transverse_boundary_addendum.tex",
    }
    (OUT / "classification.json").write_text(json.dumps(classification, indent=2) + "\n")
(OUT / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
raise SystemExit(run.returncode)
