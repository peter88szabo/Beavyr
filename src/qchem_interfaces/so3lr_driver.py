# Run in a fresh calculation directory with the selected SO3LR Python environment.
import json
import os
from pathlib import Path
import sys

# Keep JAX on the requested CPUs, even on desktops whose BLAS settings use every core.
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:CPU_CORES])
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = str(CPU_CORES)
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

# For a multi-evaluation search, stdout carries only replies to the optimizer.
serving = sys.argv[1:] == ["--serve"]
if serving:
    replies, sys.stdout = sys.stdout, sys.stderr

from jax import config
config.update("jax_enable_x64", True)

import numpy as np
from ase import Atoms
from ase.io import iread
import so3lr
from so3lr.model_registry import canonical_models

EV_PER_HARTREE = 27.211386245988
ANGSTROM_PER_BOHR = 0.529177210903
LR_CUTOFF = 100.0  # isolated molecule

if MODEL not in canonical_models():
    raise ValueError(f"{MODEL} is unavailable in SO3LR {so3lr.__version__}. Check Configure.")
electrons = sum(NUMBERS) - CHARGE
if (electrons <= 0 or not 1 <= MULTIPLICITY <= electrons + 1
        or (electrons - MULTIPLICITY + 1) % 2):
    raise ValueError("Check SO3LR charge and multiplicity for this electron count")
print(f"SO3LR {so3lr.__version__}  {MODEL}  {JOB}  float64")
print(f"Charge {CHARGE}  multiplicity {MULTIPLICITY}  long-range cutoff {LR_CUTOFF:g} Å")
if MODEL == "so3lr":
    print("Original SO3LR energies are comparable only for the same composition.")

atoms = Atoms(numbers=NUMBERS, positions=np.array(POSITIONS_ANGSTROM).reshape(-1, 3))
atoms.info.update(charge=CHARGE, multiplicity=MULTIPLICITY)
symbols = atoms.get_chemical_symbols()
n = len(atoms)


def checked(value, shape):
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError(f"Invalid SO3LR result, expected finite data of shape {shape}")
    return array


def xyz(handle, positions, comment):
    print(n, comment, sep="\n", file=handle)
    for symbol, row in zip(symbols, checked(positions, (n, 3)), strict=True):
        print(symbol, *(f"{v:.15g}" for v in row), file=handle)


def calculator(hessian=False):
    return so3lr.So3lrCalculator(model=MODEL, lr_cutoff=LR_CUTOFF, precision="float64",
                                 calculate_hessian=hessian)


def evaluate():
    energy = float(checked(atoms.get_potential_energy(), ())) / EV_PER_HARTREE
    forces = checked(atoms.get_forces(), (n, 3))
    gradient = -forces * (ANGSTROM_PER_BOHR / EV_PER_HARTREE)
    return energy, gradient


def serve():
    # Keep one compiled calculator alive for every trial step, including line searches.
    atoms.calc = calculator()
    for line in sys.stdin:
        seq, *values = line.split()
        coords = np.array(values, dtype=float).reshape(n, 3)
        atoms.positions = checked(coords, (n, 3)) * ANGSTROM_PER_BOHR
        energy, gradient = evaluate()
        print("BEAVYR", int(seq), energy, *gradient.ravel().tolist(), file=replies, flush=True)


def fire():
    # Call the same entry point as 'so3lr opt' in this interpreter. A single
    # process lets Cancel stop the running calculation, including compilation.
    from so3lr.cli.so3lr_cli import fire_optimization

    with open("initial.xyz", "w") as out:
        xyz(out, atoms.positions, "SO3LR input")
    journal_pattern = "fire.*.events.jsonl"
    before = set(Path(".").glob(journal_pattern))
    fire_optimization.main(args=[
        "--input", "initial.xyz", "--output", "fire.extxyz",
        "--model", MODEL, "--lr-cutoff", str(LR_CUTOFF),
        "--total-charge", str(CHARGE), "--spin", str(MULTIPLICITY - 1),
        "--precision", "float64", "--engine", "standard",
        "--min-cycles", str(FIRE_MAX_STEPS), "--min-steps", "1",
        "--force-conv", str(FIRE_FORCE),
    ], standalone_mode=False)

    # The console rounds to 0.001 eV or eV/Å. Match the full-precision journal
    # to this run's frames, including the initial geometry at step zero.
    journals = set(Path(".").glob(journal_pattern)) - before
    if len(journals) != 1:
        raise RuntimeError("Missing or ambiguous SO3LR FIRE step journal")
    steps = []
    with journals.pop().open(encoding="utf-8") as journal:
        for line in journal:
            data = json.loads(line)["data"]
            if "opt_step" in data:
                if data["opt_step"] != len(steps):
                    raise ValueError("Unexpected FIRE step number")
                steps.append(checked([data["opt_energy_eV"], data["opt_force_max_eVA"]], (2,)))
    if not steps:
        raise RuntimeError("SO3LR did not record any FIRE iterations")
    with open("trajectory.xyz", "w") as out:
        for i, (frame, (ev, force)) in enumerate(zip(iread("fire.extxyz", index=":"), steps, strict=True)):
            if not np.array_equal(frame.numbers, atoms.numbers):
                raise ValueError("SO3LR changed the atom order")
            atoms.positions = frame.positions
            energy = ev / EV_PER_HARTREE
            xyz(out, atoms.positions, f"cycle {i} E = {energy:.15g} Eh")
    converged = force <= FIRE_FORCE
    print(f"FIRE steps {i}  final max force {force:.10g} eV/Å  target {FIRE_FORCE:g} eV/Å")
    print("SO3LR FIRE converged =", "yes" if converged else "no")
    return energy, converged


def run():
    optimize = JOB in ("optimize", "optimize+frequencies")
    hessian = JOB in ("hessian", "frequencies", "optimize+frequencies")
    if optimize:
        energy, converged = fire()
        if not converged:
            print("FIRE reached the step limit without convergence.")
            if hessian:
                print("Frequencies skipped because the geometry did not converge.")
                hessian = False
    if not optimize or hessian:
        atoms.calc = calculator(hessian)
        energy, gradient = evaluate()
        if JOB == "gradient" or hessian:
            with open("so3lr.grad", "w") as out:
                print("$grad", file=out)
                for symbol, row in zip(symbols, atoms.positions / ANGSTROM_PER_BOHR, strict=True):
                    print(*row, symbol.lower(), file=out)
                np.savetxt(out, gradient, fmt="%.16e")
                print("$end", file=out)
        if hessian:
            h = checked(atoms.calc.results["hessian"], (n, 3, n, 3)).reshape(3*n, 3*n)
            with open("so3lr_hessian.txt", "w") as out:
                print("$hessian", file=out)
                np.savetxt(out, h * (ANGSTROM_PER_BOHR**2 / EV_PER_HARTREE), fmt="%.16e")
    with open("final.xyz", "w") as out:
        xyz(out, atoms.positions, f"{MODEL} E = {energy:.15g} Eh")
    print(f"SO3LR energy (Eh) = {energy:.17g}")


if __name__ == "__main__":
    if serving:
        serve()
    else:
        run()
