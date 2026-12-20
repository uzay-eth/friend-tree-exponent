#!/usr/bin/env python3
"""Recompile from source, check the locked statement, audit axioms, replay.

Run with the pinned Mathlib on LEAN_PATH, e.g. lake env python3 -IBu audit.py.
The optional --kernels exports the named theorems with their dependencies
and checks that same export with the checkers shipped in Lean 4.35.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LOCK = HERE.parents[1] / "round4-proof-finder" / "q8-k11" / "Challenge.lean"
LOCK_HASH = "14a9c7f24af17d196ef345dfd1a4984711f3eb1bbd735674e0605a5b4c6dab65"
MATHLIB = "56a005855ea17e0b0958f73ec801ae140b0a1679"
NAMESPACE = "FriendTreeQ8Odd11."
TARGETS = {
    "WalkParity": (
        "odd_walk_linear_hub",
        "odd_walk_11_linear_hub",
        "even_walk_power_bound",
        "linear_hub_iff_odd",
        "even_walk_leaf_bound",
        "odd_walk_core_bound",
        "leaf_density_iff_odd",
    ),
    "WalkPath": (
        "law_correct",
        "ae_even_max_power",
        "ae_odd_core_power",
        "ae_even_leaf_upper",
        "ae_leaf_lower",
        "ae_odd_unit_mass",
        "ae_parity",
        "walk_parity",
    ),
}
KERNELS = (
    ("leanchecker", "--from-export"),
    ("leanchecker-paranoid", "--from-export"),
    ("lean4lean", "--import"),
    ("nanoda_bin",),
    ("con-leche",),
    ("con-ron",),
)


def require(ok, what):
    if not ok:
        raise SystemExit("FAIL " + what)


def check_lock():
    data = LOCK.read_bytes()
    require(hashlib.sha256(data).hexdigest() == LOCK_HASH, "Round 4 source hash")
    challenge = data.decode()
    prefix, statement = challenge.split("/-- Q8 open problem for odd walk length", 1)
    statement = statement[statement.index("theorem odd_walk_11_linear_hub"):]
    statement = statement.split(":= by", 1)[0] + ":= by"
    candidate = (HERE / "WalkParity.lean").read_text()
    require(candidate.startswith(prefix), "change to the model definitions")
    require(candidate.count(statement) == 1, "change to the locked theorem")
    print("PASS original model and k=11 statement match Round 4 byte for byte")
    manifest = json.loads((HERE / "lake-manifest.json").read_text())
    rev = [x["rev"] for x in manifest["packages"] if x["name"] == "mathlib"]
    require(rev == [MATHLIB], "Mathlib lock")
    version = subprocess.check_output(["lean", "--version"], text=True)
    require("version 4.35.0," in version, "expected Lean 4.35.0")
    print(version.strip())


def check_module(module, targets, tmp, env):
    src = HERE / (module + ".lean")
    source = src.read_text()
    require(not re.search(r"\b(sorry|admit|axiom|sorryAx|native_decide|unsafe)\b", source),
            "unexpected proof shortcut in " + module)
    shutil.copy2(src, tmp)
    proc = subprocess.run(["lean", "-o", module + ".olean", src.name], cwd=tmp, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    expected = [f"'{NAMESPACE}{name}' depends on axioms: [propext, Classical.choice, Quot.sound]"
                for name in targets]
    if proc.stdout.strip().splitlines() != expected:
        print(proc.stdout)
        raise SystemExit("FAIL unexpected diagnostics or axiom reports in " + module)
    print(f"PASS {module} compiled cleanly, {len(expected)} axiom reports match")


def nanoda_config(tmp, export):
    # nanoda takes a JSON configuration file. The other checkers take the export.
    config = tmp / "nanoda.json"
    config.write_text(json.dumps({
        "use_stdin": False,
        "export_file_path": str(export),
        "permitted_axioms": ["propext", "Classical.choice", "Quot.sound"],
        "unpermitted_axiom_hard_error": True,
        "num_threads": 4,
        "nat_extension": True,
        "string_extension": True,
    }))
    return config


def check_export(tmp, env):
    targets = [NAMESPACE + name for names in TARGETS.values() for name in names]
    export = tmp / "suite.ndjson"
    with export.open("wb") as out:
        subprocess.run(["leanexport", "WalkPath", "--", *targets], env=env,
                       cwd=tmp, stdout=out, check=True)
    print(f"Exported {len(targets)} theorems and dependencies ({export.stat().st_size} bytes)")
    for cmd in KERNELS:
        print("Checking with", cmd[0], flush=True)
        arg = nanoda_config(tmp, export) if cmd[0] == "nanoda_bin" else export
        subprocess.run([*cmd, str(arg)], check=True, env=env, cwd=tmp)
        print("PASS", cmd[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernels", action="store_true", help="also replay the closed NDJSON export")
    args = parser.parse_args()
    check_lock()
    with tempfile.TemporaryDirectory(prefix="friend-tree-") as d:
        tmp = Path(d)
        paths = [str(Path(p).resolve()) for p in os.environ.get("LEAN_PATH", "").split(os.pathsep) if p]
        env = {**os.environ, "LEAN_PATH": os.pathsep.join([str(tmp), *paths])}
        for module, targets in TARGETS.items():
            check_module(module, targets, tmp, env)
        subprocess.run(["leanchecker", "-v", *TARGETS], env=env, cwd=tmp, check=True)
        print("PASS kernel replay of both modules")
        if args.kernels:
            check_export(tmp, env)


if __name__ == "__main__":
    main()
