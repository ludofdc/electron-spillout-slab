## Electron spill-out from a thin metallic slab — numerical simulation (TF & KS)

C++ codes developed for my thesis work on the simulation of electron spill-out from thin metallic slabs using two models:
- **Thomas–Fermi (TF)**
- **Kohn–Sham (KS)**

The repository includes the core solvers (C++), example input files, and Python post-processing scripts for analysis and plotting.

The full work can be found here: https://materia.fisica.unimi.it/manini/theses/fecia_di_cossato.pdf

English translation (AI-assisted): [docs/thesis_english.pdf](docs/thesis_english.pdf)

---

### Repository structure
- `src/tf/` — Thomas–Fermi model (C++)
- `src/ks/` — Kohn–Sham model (C++)
- `inputs/` — example input files for both models
- `analysis/` — Python plotting scripts
  - `analysis/tf/` — Thomas–Fermi post-processing
  - `analysis/ks/` — Kohn–Sham post-processing
- `bin/` — build artifacts (created by `make`, not versioned)

---

### Sample results

**Spillout fraction vs surface charge density**

![Spillout vs sigma](docs/figures/spillout_vs_sigma_E0.0001.png)

**Electron density with Friedel oscillations**

![Friedel oscillations](docs/figures/friedel.png)

**Kohn–Sham band structure**

![Band structure](docs/figures/band_structure_kx.png)

---

### Dependencies
- **C++ compiler**: `g++`
- **KS model**: links against **LAPACK/BLAS**
  - macOS: uses `Accelerate`
  - Linux: uses `-llapack -lblas`
- **Python 3** with `numpy` and `matplotlib` (for analysis scripts)

---

### Build
From the repository root:

```bash
make clean
make
```
