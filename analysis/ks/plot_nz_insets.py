#!/usr/bin/env python3
"""
Plot della densità elettronica n(z) con inset della regione core,
per diversi valori del campo elettrico K a sigma fissata.

Genera tre PDF:
  - combined (main + inset core + inset sigma)
  - main only (senza zoom core)
  - core only (solo zoom)

Uso:
  python3 plot_nz_insets.py          # usa parametri di default
"""

import glob
import re
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

# ==========================
# Parametri da personalizzare
# ==========================

FILE_PATTERN = "E*_sigma01.txt"

Z_CORE_MIN, Z_CORE_MAX = -10.0, 10.0

SIGMA_VALUE = 0.1   # a0^-2

SHOW_NBG = True

OUTPUT_COMBINED  = "n_z_core_inset_sigma01_units.pdf"
OUTPUT_MAIN_ONLY = "n_z_sigma01_main_only.pdf"
OUTPUT_CORE_ONLY = "n_z_sigma01_core_only.pdf"

CORE_YLIM = (0.0045, 0.0057)


# ==========================
# Funzioni di utilità
# ==========================

def parse_E_from_stem(stem):
    """Es: E0p01_sigma01 -> 0.01 (in unità Ha/a0)."""
    m = re.match(r"E([0-9p\-]+)_", stem)
    if not m:
        return None
    s = m.group(1).replace("p", ".")
    return float(s)


def load_file(path):
    """Legge file con colonne: z  n(z)  n_bg(z) ..."""
    zs, ns, nbgs = [], [], []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split()
            zs.append(float(parts[0]))
            ns.append(float(parts[1]))
            nbgs.append(float(parts[2]))
    return np.array(zs), np.array(ns), np.array(nbgs)


def legend_k_then_nbg(ax, loc="upper right", fontsize=14, anchor=None):
    """Ordina la legenda mettendo le curve K prima di n_bg."""
    handles, labels = ax.get_legend_handles_labels()
    pairs = list(zip(handles, labels))

    k_pairs = [(h, l) for h, l in pairs if "n_bg" not in l]
    nbg_pairs = [(h, l) for h, l in pairs if "n_bg" in l]

    ordered = k_pairs + nbg_pairs
    if not ordered:
        return None

    h_ord = [h for h, _ in ordered]
    l_ord = [l for _, l in ordered]

    if anchor is None:
        leg = ax.legend(h_ord, l_ord, loc=loc, fontsize=fontsize)
    else:
        leg = ax.legend(
            h_ord, l_ord,
            loc=loc,
            bbox_to_anchor=anchor,
            bbox_transform=ax.transAxes,
            fontsize=fontsize
        )
    return leg


def add_sigma_inset(ax, sigma_value, pos=(0.60, 0.10, 0.30, 0.12), fontsize=16,
                    unit=r"a_0^{-2}", alpha=0.4):
    """Aggiunge un box con il valore di sigma all'interno del grafico."""
    ax_s = ax.inset_axes(pos, transform=ax.transAxes)
    ax_s.patch.set_alpha(alpha)

    sigma_str = f"{sigma_value}" if isinstance(sigma_value, str) else f"{sigma_value:g}"

    ax_s.text(
        0.5, 0.5,
        rf"$\sigma = {sigma_str}\; {unit}$",
        ha="center", va="center", fontsize=fontsize
    )
    ax_s.set_xticks([])
    ax_s.set_yticks([])
    ax_s.set_frame_on(True)
    return ax_s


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
        E_value = parse_E_from_stem(stem)
        if E_value is None:
            continue
        z, n, nbg = load_file(path)
        curves.append({
            "K": E_value,
            "z": z,
            "n": n,
            "nbg": nbg,
            "label": f"K = {E_value:g} Ha/a$_0$",
        })

    if not curves:
        raise SystemExit("Impossibile caricare curve valide.")

    curves.sort(key=lambda c: c["K"])

    z_ref = curves[0]["z"]
    for c in curves[1:]:
        if (z_ref.shape != c["z"].shape) or (not np.allclose(z_ref, c["z"])):
            print("Warning: griglie z non perfettamente identiche (shape o valori).")

    z_min, z_max = z_ref.min(), z_ref.max()

    # ==========================
    # Impostazioni stile
    # ==========================

    plt.rcParams.update({"font.size": 12})

    # ==========================
    # 1) FIGURA COMBINED (main + inset core + inset sigma)
    # ==========================

    fig, ax_main = plt.subplots(figsize=(10, 6))

    for c in curves:
        ax_main.plot(c["z"], c["n"], label=c["label"], linewidth=2.5)

    if SHOW_NBG:
        ax_main.plot(curves[0]["z"], curves[0]["nbg"],
                     linestyle="--", linewidth=1.2, color="0.35",
                     label="n_bg(z)")

    ax_main.set_xlabel("z  (a$_0$)", fontsize=18)
    ax_main.set_ylabel("n(z)  (a$_0^{-3}$)", fontsize=18)
    ax_main.tick_params(axis="both", labelsize=16)
    ax_main.set_xlim(z_min, z_max)

    legend_k_then_nbg(ax_main, loc="upper left", anchor=(0.35, 0.80), fontsize=15)

    # === Inset del core ===
    ax_core = ax_main.inset_axes([0.27, 0.10, 0.50, 0.50])

    for c in curves:
        ax_core.plot(c["z"], c["n"], linewidth=2.5)

    if SHOW_NBG:
        ax_core.plot(curves[0]["z"], curves[0]["nbg"],
                     linestyle="--", linewidth=1.2, color="0.35")

    ax_core.set_xlim(Z_CORE_MIN, Z_CORE_MAX)
    ax_core.set_ylim(*CORE_YLIM)
    ax_core.set_xlabel("", fontsize=12)
    ax_core.set_ylabel("", fontsize=12)
    ax_core.tick_params(axis="both", labelsize=12)
    ax_core.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax_core.yaxis.set_major_locator(MaxNLocator(nbins=3))

    add_sigma_inset(ax_core, SIGMA_VALUE, pos=(0.62, 0.12, 0.30, 0.12), fontsize=16)

    fig.tight_layout()

    if OUTPUT_COMBINED is not None:
        fig.savefig(OUTPUT_COMBINED)
        print(f"Salvato combined in {OUTPUT_COMBINED}")

    # ==========================
    # 2) FIGURA MAIN ONLY
    # ==========================

    if OUTPUT_MAIN_ONLY is not None:
        fig_main2, ax2 = plt.subplots(figsize=(10, 6))

        for c in curves:
            ax2.plot(c["z"], c["n"], label=c["label"], linewidth=2.5)

        if SHOW_NBG:
            ax2.plot(curves[0]["z"], curves[0]["nbg"],
                     linestyle="--", linewidth=2.5, color="0.35",
                     label=r"$n_{bg}(z)$")

        ax2.set_xlabel("z [a$_0$]", fontsize=18)
        ax2.set_ylabel("n(z) [a$_0^{-3}$]", fontsize=18)
        ax2.set_xlim(z_min, z_max)
        ax2.tick_params(axis="both", labelsize=16)
        legend_k_then_nbg(ax2, loc="lower center", fontsize=16)

        add_sigma_inset(ax2, SIGMA_VALUE, pos=(0.4, 0.4, 0.20, 0.08), fontsize=16)

        fig_main2.tight_layout()
        fig_main2.savefig(OUTPUT_MAIN_ONLY)
        plt.close(fig_main2)
        print(f"Salvato main-only in {OUTPUT_MAIN_ONLY}")

    # ==========================
    # 3) FIGURA CORE ONLY (zoom)
    # ==========================

    if OUTPUT_CORE_ONLY is not None:
        fig_core2, ax3 = plt.subplots(figsize=(10, 6))

        for c in curves:
            ax3.plot(c["z"], c["n"], label=c["label"], linewidth=2.5)

        if SHOW_NBG:
            ax3.plot(curves[0]["z"], curves[0]["nbg"],
                     linestyle="--", linewidth=2.5, color="0.35",
                     label="n_bg(z)")

        ax3.set_xlim(Z_CORE_MIN, Z_CORE_MAX)
        ax3.set_ylim(*CORE_YLIM)
        ax3.set_xlabel("z [a$_0$]", fontsize=18)
        ax3.set_ylabel("n(z) [a$_0^{-3}$]", fontsize=18)
        ax3.tick_params(axis="both", labelsize=16)
        ax3.xaxis.set_major_locator(MaxNLocator(nbins=4))
        ax3.yaxis.set_major_locator(MaxNLocator(nbins=3))

        legend_k_then_nbg(ax3, loc="upper center", fontsize=16)

        add_sigma_inset(ax3, SIGMA_VALUE, pos=(0.4, 0.05, 0.20, 0.08), fontsize=16)

        fig_core2.tight_layout()
        fig_core2.savefig(OUTPUT_CORE_ONLY)
        plt.close(fig_core2)
        print(f"Salvato core-only in {OUTPUT_CORE_ONLY}")


if __name__ == "__main__":
    main()
