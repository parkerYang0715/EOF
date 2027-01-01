#!/usr/bin/env python3
"""Compare modular src/ solvers against EOF_legacy.f90 on the eof_channel case.

Builds both with gfortran, runs the same physical case for --steps steps,
then compares final fields: potential psi, velocity u/v, concentrations
con_p/con_n. Legacy output is dimensional (psi*KbTovere, u*Uref, con*Cref,
written F14.9); the new VTK is dimensionless, so it is scaled up first.

Usage:
    python tools/compare_legacy.py              # 100 steps (default)
    python tools/compare_legacy.py --steps 10   # quicker check
    python tools/compare_legacy.py --steps 9000 # full legacy case, very slow
    python tools/compare_legacy.py --tol 1e-3

Exit code 0 = PASS, 1 = FAIL, 2 = could not run (e.g. no gfortran).
"""
import argparse
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LEGACY_OUT = "7_2mum_case1 EP UV cp cn.dat"
FIELDS = ["psi", "u", "v", "con_p", "con_n"]


def read_nml(path):
    """Pull numeric values out of the namelist config (simple key = value)."""
    text = re.sub(r"!.*", "", Path(path).read_text())
    vals = {}
    for key, raw in re.findall(
            r"(\w+)\s*=\s*(-?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?)", text):
        vals[key] = float(raw.replace("d", "e").replace("D", "E"))
    return vals


def run(cmd, cwd):
    print("+", " ".join(map(str, cmd)), f"(in {cwd})")
    r = subprocess.run(cmd, cwd=cwd, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print("\n".join(r.stdout.splitlines()[-5:]))
    if r.returncode != 0:
        print(r.stdout)  # full output: first error line names the cause
        sys.exit(f"command failed ({r.returncode}): {' '.join(map(str, cmd))}")


def build_and_run(gfortran, steps, cfg, work):
    nx, ny = int(cfg["nx"]), int(cfg["ny"])

    # --- legacy: positional input.dat, order fixed by FileIn() ---
    legacy_dir = work / "legacy"
    legacy_dir.mkdir()
    order = ["nx", "ny", "pot_tol", "visco_dim", "diffusity", "Dref", "epi",
             "epi_ref", "Faraday_con", "kb", "Temperature", "e_charge",
             "Lref", "Uref", "Cref", "Ex_dim", "dP_dim", "zeta_dim"]
    # nx/ny are read as integers: "10.0" would abort the list-directed read
    lines = [repr(steps)] + [str(int(cfg[k])) if k in ("nx", "ny")
                             else repr(cfg[k]) for k in order]
    (legacy_dir / "input.dat").write_text("\n".join(lines) + "\n")
    exe = "legacy.exe" if sys.platform == "win32" else "legacy"
    run([gfortran, "-O2", "-fopenmp", str(ROOT / "EOF_legacy.f90"),
         "-o", exe], legacy_dir)
    run([str(legacy_dir / exe)], legacy_dir)

    # --- modular: same config, only step counts overridden ---
    new_dir = work / "modular"
    new_dir.mkdir()
    text = (ROOT / "examples" / "eof_channel.nml").read_text()
    text = re.sub(r"max_steps\s*=\s*\d+", f"max_steps = {steps}", text)
    text = re.sub(r"output_every\s*=\s*\d+", f"output_every = {steps}", text)
    (new_dir / "case.nml").write_text(text)
    exe = "lbm.exe" if sys.platform == "win32" else "lbm"
    srcs = [ROOT / "src" / f for f in
            ("common.f90", "fluid_solver.f90", "potential_solver.f90",
             "concentration_solver.f90", "main.f90")]
    run([gfortran, "-O2", "-fopenmp", *map(str, srcs), "-o", exe], new_dir)
    run([str(new_dir / exe), "case.nml"], new_dir)

    vtk = new_dir / f"eof_channel_step_{steps:06d}.vtk"
    return legacy_dir / LEGACY_OUT, vtk, nx, ny


def parse_legacy(path, nx, ny):
    rows = [[float(x) for x in line.split()]
            for line in Path(path).read_text().splitlines() if line.split()]
    expect = (nx + 1) * (ny + 1)
    if len(rows) != expect or any(len(r) != 5 for r in rows):
        sys.exit(f"legacy output: expected {expect} rows x 5 cols, "
                 f"got {len(rows)} rows")
    return {f: [r[i] for r in rows] for i, f in enumerate(FIELDS)}


def parse_vtk(path, cfg):
    """FIELD FieldData blocks; scale dimensionless fields to dimensional."""
    kb_volt = cfg["kb"] * cfg["Temperature"] / cfg["e_charge"]
    scale = {"ElectricPotential": ("psi", kb_volt),
             "Concentration_cation": ("con_p", cfg["Cref"]),
             "Concentration_anion": ("con_n", cfg["Cref"])}
    tokens = Path(path).read_text().split()
    out, i = {}, 0
    while i < len(tokens):
        name = tokens[i]
        if name == "Velocity":
            n = int(tokens[i + 2])
            vals = [float(x) for x in tokens[i + 4:i + 4 + 3 * n]]
            out["u"] = [v * cfg["Uref"] for v in vals[0::3]]
            out["v"] = [v * cfg["Uref"] for v in vals[1::3]]
            i += 4 + 3 * n
        elif name in scale:
            field, s = scale[name]
            n = int(tokens[i + 2])
            out[field] = [float(x) * s for x in tokens[i + 4:i + 4 + n]]
            i += 4 + n
        else:
            i += 1
    missing = [f for f in FIELDS if f not in out]
    if missing:
        sys.exit(f"VTK missing fields: {missing}")
    return out


def compare(legacy, new, tol):
    print(f"\n{'field':<8} {'max|diff|':>12} {'mean|diff|':>12} "
          f"{'max rel':>10}  verdict")
    ok = True
    for f in FIELDS:
        a, b = legacy[f], new[f]
        if len(a) != len(b):
            sys.exit(f"{f}: size mismatch {len(a)} vs {len(b)}")
        diffs = [abs(x - y) for x, y in zip(a, b)]
        scale = max((abs(x) for x in a), default=0.0) or 1.0
        rel = max(diffs) / scale
        passed = rel <= tol and all(math.isfinite(d) for d in diffs)
        ok &= passed
        print(f"{f:<8} {max(diffs):12.5e} {sum(diffs)/len(diffs):12.5e} "
              f"{rel:10.3e}  {'PASS' if passed else 'FAIL'}")
    print(f"\n{'PASS' if ok else 'FAIL'} (tol: max rel diff <= {tol:g}, "
          f"rel = max|diff| / max|legacy|)")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--steps", type=int, default=100,
                    help="steps for both codes (default 100, try 10 for a "
                         "quicker check; full case 9000 "
                         "is very slow, Poisson-dominated)")
    ap.add_argument("--tol", type=float, default=1e-2,
                    help="pass threshold on max relative diff (default 1e-2)")
    ap.add_argument("--keep", action="store_true",
                    help="keep the temp build/run directory")
    args = ap.parse_args()

    cfg = read_nml(ROOT / "examples" / "eof_channel.nml")
    gfortran = shutil.which("gfortran")
    if not gfortran:
        print("gfortran not found on PATH - cannot build either code.\n"
              "Install it (see README) and rerun: "
              "python tools/compare_legacy.py")
        return 2

    work = Path(tempfile.mkdtemp(prefix="eof-compare-"))
    try:
        legacy_dat, vtk, nx, ny = build_and_run(gfortran, args.steps, cfg, work)
        ok = compare(parse_legacy(legacy_dat, nx, ny), parse_vtk(vtk, cfg),
                     args.tol)
    finally:
        if args.keep:
            print(f"work dir kept: {work}")
        else:
            shutil.rmtree(work, ignore_errors=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
