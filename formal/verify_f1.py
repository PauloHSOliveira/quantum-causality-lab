"""Local F1 build and axiom audit. Fail closed; preserve logs on failure."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

FORMAL = Path(__file__).resolve().parent
ROOT = FORMAL.parent
MATHLIB_REV = "5ed2965256430c3649e86755f9576b54eca72435"
TOOLCHAIN = "leanprover/lean4:v4.34.0"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
NAMES = {
    "archived_margin_identity", "archived_margin_positive",
    "spectral_slack_positive", "perturbation_margin_positive",
    "adjusted_scalar_slack", "fixed_shift_example",
    "closed_noise_radius_inside", "closed_noise_bound_identity",
    "closed_noise_bound_positive", "terminal_trace_arithmetic",
    "labelled_level_counts", "type_level_counts", "terminal_type_inventory",
    "labelled_node_count", "type_node_count", "labelled_edge_count",
    "canonical_edge_count", "zero_edge_count", "labelled_projection_valid",
    "canonical_lift_valid",
}
EXPECTED = {"QuantumCausality." + n for n in NAMES}
LEAN_FILES = (
    "QuantumCausality.lean", "QuantumCausality/Arithmetic.lean",
    "QuantumCausality/History.lean", "Audit.lean",
)
SOURCES = LEAN_FILES + (
    "lean-toolchain", "lakefile.toml", "lake-manifest.json", "verify_f1.py",
)


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def source_hashes():
    return {f"formal/{p}": digest(FORMAL / p) for p in SOURCES}


def run(args, log=None, cwd=FORMAL):
    print("+", " ".join(args), flush=True)
    proc = subprocess.run(args, cwd=cwd, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, check=False)
    if log is not None:
        log.write_text(proc.stdout, encoding="utf-8")
    print(proc.stdout, end="", flush=True)
    require(proc.returncode == 0, f"Command failed: {args}")
    return proc.stdout


def dependencies():
    manifest = json.loads((FORMAL / "lake-manifest.json").read_text())
    packages = manifest["packages"]
    require(isinstance(packages, list) and packages, "Empty dependency manifest")
    out = {}
    for p in packages:
        name, rev = p["name"], p["rev"]
        require(re.fullmatch(r"[A-Za-z0-9_.-]+", name) and name not in {".", ".."}
                and name not in out and re.fullmatch(r"[0-9a-f]{40}", rev),
                "Invalid package pin")
        require(p["type"] == "git", f"Non-git dependency: {name}")
        local = FORMAL / ".lake" / "packages" / name
        require(run(["git", "rev-parse", "HEAD"], cwd=local).strip() == rev,
                f"Dependency revision mismatch: {name}")
        require(not run(["git", "status", "--porcelain", "--untracked-files=no"],
                        cwd=local).strip(), f"Modified tracked dependency: {name}")
        out[name] = rev
    require(out.get("mathlib") == MATHLIB_REV, "Mathlib pin mismatch")
    return out


def parse_axioms(log):
    pattern = r"'(QuantumCausality\.[A-Za-z0-9_]+)' (?:does not depend on any axioms|depends on axioms:\s*\[([^\]]*)\])"
    found = {}
    for m in re.finditer(pattern, log):
        name = m.group(1)
        require(name not in found, f"Duplicate axiom report: {name}")
        axioms = {x.strip() for x in (m.group(2) or "").split(",") if x.strip()}
        require(axioms <= ALLOWED_AXIOMS, f"Unexpected axioms: {name}: {axioms}")
        found[name] = sorted(axioms)
    require(set(found) == EXPECTED, f"Wrong theorem inventory: missing={EXPECTED-set(found)}, extra={set(found)-EXPECTED}")
    return found


def audit(output):
    output.mkdir(parents=True, exist_ok=False)
    require((FORMAL / "lean-toolchain").read_text().strip() == TOOLCHAIN,
            "Unexpected toolchain")
    actual = {"QuantumCausality.lean", "Audit.lean"}
    actual.update(str(p.relative_to(FORMAL))
                  for p in (FORMAL / "QuantumCausality").rglob("*.lean"))
    require(actual == set(LEAN_FILES), "Unexpected proof source inventory")
    for p in LEAN_FILES:
        require(not re.search(r"\b(sorry|admit|sorryAx|native_decide|axiom)\b",
                              (FORMAL / p).read_text()),
                f"Prohibited proof token: {p}")
    before = source_hashes()
    commit = run(["git", "rev-parse", "HEAD"], cwd=ROOT).strip()
    require(not run(["git", "diff", "HEAD", "--", "formal"], cwd=ROOT).strip(),
            "Commit tracked formal edits before validation; new manifest may be untracked")
    deps = dependencies()
    versions = run(["lake", "env", "lean", "--version"], output / "lean-version.txt")
    require(re.search(r"\bversion 4\.34\.0\b", versions), "Lean version mismatch")
    run(["lake", "--version"], output / "lake-version.txt")
    build = run(["lake", "build"], output / "build.log")
    ax = run(["lake", "env", "lean", "Audit.lean"], output / "axioms.log")
    require(not re.search(r"\bsorry\b|\bsorryAx\b", build + ax),
            "Incomplete proof detected")
    axioms = parse_axioms(ax)
    require(before == source_hashes(), "Proof sources changed during build")
    require(deps == dependencies(), "Dependencies changed during build")
    require(commit == run(["git", "rev-parse", "HEAD"], cwd=ROOT).strip(),
            "Commit changed during build")
    artifacts = {p.name: digest(p) for p in sorted(output.iterdir())}
    result = {
        "schema": "QCL-F1-LEAN-FOUNDATION-1",
        "status": "F1_LEAN_FOUNDATION_PASS",
        "execution_commit": commit,
        "toolchain": TOOLCHAIN,
        "mathlib_rev": MATHLIB_REV,
        "dependency_revisions": deps,
        "source_sha256": before,
        "artifact_sha256": artifacts,
        "theorems_checked": len(axioms),
        "theorem_axioms": axioms,
        "scope": "SCALAR_ARITHMETIC_AND_FINITE_HISTORY_ENUMERATION_ONLY",
        "full_quantum_theorem_formalized": False,
        "matrix_certificate_checked_in_lean": False,
        "independent_external_review": False,
        "novelty_established": False,
    }
    (output / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    audit(args.output.resolve())
