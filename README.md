## Electron spill-out from a thin metallic slab — numerical simulation (TF & KS)

C++ codes developed for my thesis work on the simulation of electron spill-out from thin metallic slabs using two models:
- **Thomas–Fermi (TF)**
- **Kohn–Sham (KS)**

The repository includes the core solvers (C++) and example input files. Post-processing and plotting (Python) can be added under `analysis/` as the project evolves.

The full work can be found here: https://materia.fisica.unimi.it/manini/theses/fecia_di_cossato.pdf

---

### Repository structure
- `src/tf/` — Thomas–Fermi model (C++)
- `src/ks/` — Kohn–Sham model (C++)
- `inputs/` — example input files for both models
- `bin/` — build artifacts (created by `make`, not versioned)

---

### Dependencies
- **C++ compiler**: `g++`
- **KS model**: links against **LAPACK/BLAS**
  - macOS: uses `Accelerate`
  - Linux: uses `-llapack -lblas`

---

### Build
From the repository root:

```bash
make clean
make
>>>>>>> 2774073 (Add README)
