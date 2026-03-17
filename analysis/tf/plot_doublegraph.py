#!/usr/bin/env python3
"""
Plot n(z) e delta-n nel core per diversi valori di sigma a K fissato (Thomas-Fermi).

Genera due PDF:
  - n(z) vs z per vari sigma
  - delta-n = n(z) - n_bg(z) nella regione core

Uso:
  python3 plot_doublegraph.py    # dalla cartella con i file K0p0001_sigma*.txt
"""

import glob
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

# =====================================
# PARAMETRI DA PERSONALIZZARE
# =====================================

FILE_PATTERN = "K0p0001_sigma*.txt"

E_VALUE = 0.0001   # in Ha/a0

Z_CORE_MIN, Z_CORE_MAX = -10.0, 10.0
DELTA_SCALE = 1e4

OUT_NZ = "nz_vs_sigma_K0p0001.pdf"
OUT_DELTAN = "deltan_core_vs_sigma_K0p0001.pdf"

# =====================================
# FUNZIONI DI UTILITA
# =====================================

def parse_sigma_from_stem(stem):
    """Estrae il valore di sigma dal nome file (es. 'K0p0001_sigma05' -> 0.5)."""
    m = re.search(r"sigma(\d+)", stem)
    if not m:
        return None
    s = m.group(1)
    if len(s) == 2:
        return int(s) / 10.0
    elif len(s) == 3:
        return int(s) / 100.0
    else:
        return int(s) / (10 ** (len(s) - 1))


def load_file(path):
    """Legge file con colonne: z  n(z)  n_bg(z) ..."""
    z, n, nbg = [], [], []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split()
            z.append(float(parts[0]))
            n.append(float(parts[1]))
            nbg.append(float(parts[2]))
    return np.array(z), np.array(n), np.array(nbg)


def add_E_inset(ax, E_value, pos=(0.70, 0.80, 0.25, 0.12), fontsize=14):
    """Aggiunge un box con il valore del campo elettrico K."""
    ax_E = ax.inset_axes(pos, transform=ax.transAxes)

    E_str = f"{E_value}" if isinstance(E_value, str) else f"{E_value:g}"

    ax_E.text(
        0.5, 0.5,
        rf"$K = {E_str}\ \mathrm{{Ha}}/a_0$",
        ha="center", va="center", fontsize=fontsize,
        bbox=dict(facecolor="white", edgecolor="black", alpha=0.7,
                  boxstyle="round,pad=0.25")
    )
    ax_E.set_xticks([])
    ax_E.set_yticks([])
    ax_E.set_frame_on(False)
    return ax_E


def main():
    # =====================================
    # CARICAMENTO DATI
    # =====================================

    files = sorted(glob.glob(FILE_PATTERN))
    if not files:
        raise SystemExit(f"Nessun file trovato con pattern: {FILE_PATTERN}")

    curves = []
    for path in files:
        stem = path.split("/")[-1].split(".")[0]
        sigma_val = parse_sigma_from_stem(stem)
        if sigma_val is None:
            print(f"Warning: impossibile leggere sigma da {path}")
            continue
        z, n, nbg = load_file(path)
        curves.append({
            "sigma": sigma_val,
            "z": z,
            "n": n,
            "nbg": nbg,
            "label": rf"$\sigma = {sigma_val:g}\; a_0^{{-2}}$"
        })

    if not curves:
        raise SystemExit("Nessuna curva valida caricata (problema nel parsing di sigma).")

    curves.sort(key=lambda c: c["sigma"])

    z_ref = curves[0]["z"]
    for c in curves[1:]:
        if not np.allclose(z_ref, c["z"]):
            print("Warning: griglie z non perfettamente identiche.")
    z_min, z_max = z_ref.min(), z_ref.max()

    # =====================================
    # FIGURA 1: n(z) per diversi sigma
    # =====================================

    plt.rcParams.update({"font.size": 12})

    fig1, ax1 = plt.subplots(figsize=(10, 6))

    for c in curves:
        ax1.plot(c["z"], c["n"], linewidth=2.4, label=c["label"])

    ax1.set_xlabel("z [a$_0$]", fontsize=20)
    ax1.set_ylabel("n(z) [a$_0^{-3}$]", fontsize=20)
    ax1.tick_params(axis="both", labelsize=20)
    ax1.set_xlim(z_min, z_max)
    ax1.legend(
        loc="center",
        bbox_to_anchor=(0.5, 0.75),
        fontsize=16
    )
    ax1.grid(alpha=0.25)

    add_E_inset(ax1, E_VALUE, pos=(0.35, 0.23, 0.30, 0.10), fontsize=16)

    fig1.tight_layout()
    fig1.savefig(OUT_NZ, dpi=300)
    plt.close(fig1)
    print(f"Salvato {OUT_NZ}")

    # =====================================
    # FIGURA 2: delta-n nel core (zoom)
    # =====================================

    mask_core = (z_ref >= Z_CORE_MIN) & (z_ref <= Z_CORE_MAX)

    ymin = (-0.00003) * DELTA_SCALE
    ymax = (0.00001) * DELTA_SCALE

    fig2, ax2 = plt.subplots(figsize=(10, 6))

    for c in curves:
        delta_n = c["n"] - c["nbg"]
        ax2.plot(
            c["z"][mask_core],
            delta_n[mask_core] * DELTA_SCALE,
            linewidth=2.4,
            label=c["label"]
        )

    ax2.set_xlim(Z_CORE_MIN, Z_CORE_MAX)
    ax2.set_ylim(ymin, ymax)

    ax2.set_xlabel("z [a$_0$]", fontsize=20)
    ax2.set_ylabel(r"$10^{4}\,[\,n(z)-n_{\mathrm{bg}}(z)\,]$ [a$_0^{-3}$]", fontsize=20)
    ax2.tick_params(axis="both", labelsize=20)

    ax2.axhline(0.0, color="grey", linestyle="--", linewidth=1.2)
    ax2.legend(
        loc="upper left",
        bbox_to_anchor=(0.35, 0.45),
        fontsize=16
    )

    ax2.xaxis.set_major_locator(MaxNLocator(nbins=6))
    ax2.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax2.grid(alpha=0.25)

    add_E_inset(ax2, E_VALUE, pos=(0.35, 0.85, 0.30, 0.10), fontsize=16)

    fig2.tight_layout()
    fig2.savefig(OUT_DELTAN, dpi=300)
    plt.close(fig2)
    print(f"Salvato {OUT_DELTAN}")


if __name__ == "__main__":
    main()
