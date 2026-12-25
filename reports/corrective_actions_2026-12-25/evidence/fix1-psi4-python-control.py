import psi4
psi4.core.set_output_file("/tmp/beavyr-psi4-python-control.out", False)
psi4.set_memory("1000 MB")
psi4.set_num_threads(1)
mol = psi4.geometry("""
0 1
H 0.0 0.0 0.0
H 0.0 0.0 0.74
units angstrom
no_com
no_reorient
""")
psi4.set_options({"basis": "sto-3g"})
energy = psi4.energy("scf")
print("BEAVYR_PYTHON_ENERGY", energy)
