#!/usr/bin/env python3
"""
Plot della densita n(z) con inset della regione core per diversi valori
del campo elettrico K a sigma fissata (Thomas-Fermi).

Genera:
  - combined (main + inset core)
  - K=0 core zoom (se presente)

Uso:
  python3 plot_nz_insets.py    # dalla cartella con i file sigma01_K0*.txt
"""

import glob
import re
import os
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib.ticker as mticker
from matplotlib.ticker import MaxNLocator

# ==========================
# Parametri da personalizzare
# ==========================

FILE_PATTERN = "sigma01_K0*.txt"

Z_CORE_MIN, Z_CORE_MAX = -10.0, 10.0

SIGMA_VALUE = 0.1   # a0^-2

OUTPUT_FILE = "n_z_core_inset_sigma01_units.pdf"


# ==========================
# Funzioni di utilita
# ==========================

def parse_K_from_stem(stem: str):
    """Estrae K dal nome file (es: sigma01_K0p01 -> 0.01)."""
    m = re.search(r"(?:^|_)K([0-9p\-]+)(?:_|$)", stem)
    if not m:
        return None
    s = m.group(1).replace("p", ".")
    try:
        return float(s)
    except ValueError:
        return None


def load_file(path: str):
    """
    Legge file con colonne: z  n(z)  n_bg(z) ...
    Se ci sono z duplicati, tiene l'ultima occorrenza.
    """
    data = {}

    with open(path) as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue

            z_str = parts[0]
            z = float(parts[0])
            n = float(parts[1])
            nbg = float(parts[2])

            data[z_str] = (z, n, nbg)

    if not data:
        raise ValueError(f"Nessun dato numerico letto da: {path}")

    z_list, n_list, nbg_list = zip(*data.values())
    return np.array(z_list), np.array(n_list), np.array(nbg_list)


def save_pdf(fig, filename):
    """Salva una figura come PDF."""
    fig.savefig(filename, bbox_inches="tight")
    print(f"Salvato in {filename}")


def add_sigma_inset(ax, sigma_value, pos, fontsize=15):
    """Aggiunge un box con il valore di sigma."""
    ax_sigma = ax.inset_axes(pos, transform=ax.transAxes)
    ax_sigma.text(
        0.5, 0.5,
        rf"$\sigma = {sigma_value}\; a_0^{{-2}}$",
        ha="center", va="center", fontsize=fontsize
    )
    ax_sigma.set_xticks([])
    ax_sigma.set_yticks([])
    ax_sigma.set_frame_on(True)
    return ax_sigma


def main():
    # ==========================
    # Caricamento dati
    # ==========================

    files = sorted(glob.glob(FILE_PATTERN))
    if not files:
        raise SystemExit(f"Nessun file trovato con pattern: {FILE_PATTERN}")

    curves = []
    for path in files:
        stem = path.split("/")[-1].split(".")[0]
        K_value = parse_K_from_stem(stem)
        if K_value is None:
            continue

        z, n, nbg = load_file(path)
        curves.append({
            "K": K_value,
            "z": z,
            "n": n,
            "nbg": nbg,
            "label": f"K = {K_value:g} Ha/a$_0$",
        })

    if not curves:
        raise SystemExit("Impossibile caricare curve valide.")

    curves.sort(key=lambda c: c["K"])

    z_ref = curves[0]["z"]
    for c in curves[1:]:
        if not np.allclose(z_ref, c["z"]):
            print("Warning: griglie z non perfettamente identiche.")

    z_min, z_max = z_ref.min(), z_ref.max()

    # Limiti y nel core
    n_core_max = 0.00505
    n_core_min = 0.00495

    # Nomi file extra
    base, _ = os.path.splitext(OUTPUT_FILE)
    OUT_K0P0_CORE = f"{base}_K0p0_z_-10_10.pdf"

    # ==========================
    # Plot principale + inset core + inset sigma (COMBINED)
    # ==========================

    plt.rcParams.update({"font.size": 15})

    fig, ax_main = plt.subplots(figsize=(10, 6))

    for c in curves:
        ax_main.plot(c["z"], c["n"], label=c["label"], linewidth=2.0)

    ax_main.set_xlabel("z [a$_0$]", fontsize=20)
    ax_main.set_ylabel("n(z) [a$_0^{-3}$]", fontsize=20)
    ax_main.tick_params(axis="both", labelsize=18)
    ax_main.set_xlim(z_min, z_max)

    # === Inset del core ===
    ax_core = inset_axes(
        ax_main,
        width="70%", height="80%",
        bbox_to_anchor=(0.24, 0.1, 0.7, 0.8),
        bbox_transform=ax_main.transAxes,
        loc="lower left",
    )
    ax_core.legend(
        ax_main.get_lines(),
        [c["label"] for c in curves],
        loc="upper center",
        bbox_to_anchor=(0.5, 1.18),
        ncol=1,
        fontsize=15,
        framealpha=1.0,
        edgecolor="black",
    )

    for c in curves:
        ax_core.plot(c["z"], c["n"], linewidth=2.0)

    ax_core.set_xlim(Z_CORE_MIN, Z_CORE_MAX)
    ax_core.set_ylim(n_core_min, n_core_max)
    ax_core.tick_params(axis="both", labelsize=10)
    ax_core.xaxis.set_major_locator(MaxNLocator(4))
    ax_core.yaxis.set_major_locator(MaxNLocator(5))

    add_sigma_inset(ax_main, SIGMA_VALUE, pos=(0.01, 0.85, 0.15, 0.07))

    fig.tight_layout()
    save_pdf(fig, OUTPUT_FILE)

    # ==========================
    # FIGURA SEPARATA: SOLO K=0.0 e z in [-10, 10]
    # ==========================

    k0_curve = None
    for c in curves:
        if np.isclose(c["K"], 0.0, atol=1e-12, rtol=0.0):
            k0_curve = c
            break

    if k0_curve is None:
        print("Warning: curva K=0.0 (K0p0) non trovata: non salvo il 2 PDF.")
    else:
        z = k0_curve["z"]
        n = k0_curve["n"]
        mask = (z >= Z_CORE_MIN) & (z <= Z_CORE_MAX)

        fig4, ax4 = plt.subplots(figsize=(10, 6))
        ax4.plot(z[mask], n[mask], linewidth=2.4,
                 label=r"$K = 0\, \mathrm{Ha}/a_0$")

        ax4.set_xlim(Z_CORE_MIN, Z_CORE_MAX)
        ax4.set_ylim(0.005, 0.0050001)
        ax4.set_xlabel("z [a$_0$]", fontsize=20)
        ax4.set_ylabel("n(z) [a$_0^{-3}$]", fontsize=20)
        ax4.tick_params(axis="both", labelsize=18)
        ax4.legend(loc="upper right", fontsize=20)

        ax4.ticklabel_format(axis="y", style="plain", useOffset=False)
        ax4.yaxis.offsetText.set_visible(False)
        ax4.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.8f"))

        add_sigma_inset(ax4, SIGMA_VALUE, pos=(0.05, 0.90, 0.16, 0.07))

        fig4.tight_layout()
        save_pdf(fig4, OUT_K0P0_CORE)


if __name__ == "__main__":
    main()
