#!/usr/bin/env python3
"""
Plot dei risultati dello sweep su sigma (Kohn-Sham): spillout, energie, mu, bande.

Legge: sweep_sigma.txt
Genera 6 PDF in fig_sigma/
"""
import numpy as np
import matplotlib.pyplot as plt
import os

# ==========================
# Parametri principali
# ==========================
INPUT_FILE = "sweep_sigma.txt"
OUTPUT_DIR = "fig_sigma"

def ensure_dir(path):
    if not os.path.exists(path):
        os.makedirs(path)

def add_K_inset(ax, K_value, pos, fontsize=8, unit=r"\mathrm{Ha}/a_0"):
    """
    pos = (x0, y0, w, h) in coordinate ax.transAxes (0..1)
    K_value: lo scrivi tu (numero o stringa)
    """
    ax_K = ax.inset_axes(pos, transform=ax.transAxes)

    K_str = f"{K_value}" if isinstance(K_value, str) else f"{K_value:g}"

    ax_K.text(
        0.5, 0.5,
        rf"$K = {K_str}\; {unit}$",
        ha="center", va="center", fontsize=fontsize
    )
    ax_K.set_xticks([])
    ax_K.set_yticks([])
    ax_K.set_frame_on(True)
    return ax_K


def plot_spillout(sigma, spill_tot, spill_left, spill_right, nbands):
    plt.figure(figsize=(7, 4))

    # Asse y principale: spillout
    ax1 = plt.gca()
    ax1.plot(sigma, spill_tot,   "k-", linewidth=3.5, label="Spillout totale")
    ax1.plot(sigma, spill_left,  "r--", linewidth=2.7, label="Spillout sinistro")
    ax1.plot(sigma, spill_right, "g--", linewidth=2.7, label="Spillout destro")

    ax1.set_xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    ax1.set_ylabel("Spillout fraction (%)", fontsize=18)
    ax1.set_ylim(0, 8)
    ax1.tick_params(axis="both", labelsize=16)
    ax1.grid(True, alpha=0.3)

    add_K_inset(ax1, "0.0001", pos=(0.20, 0.05, 0.31, 0.08), fontsize=14)

    # Asse y secondario: numero di bande
    ax2 = ax1.twinx()
    ax2.plot(sigma, nbands,
             color="gray",
             linestyle=":",
             linewidth=2.7,
             alpha=0.5,
             label="Numero di bande")

    ax2.set_ylabel("Numero di bande occupate", fontsize=16)
    ax2.tick_params(axis="both", labelsize=14)

    # Legenda combinata dei due assi
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2,
               loc="upper right", framealpha=0.8,
               fontsize=14)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/spillout_vs_sigma.pdf")
    plt.close()


def plot_spillout_zoom(sigma, spill_tot, spill_left, spill_right, nbands):
    plt.figure(figsize=(7, 4))

    # Asse principale
    ax1 = plt.gca()

    add_K_inset(ax1, "0.0001", pos=(0.02, 0.87, 0.31, 0.08), fontsize=14)

    ax1.plot(sigma, spill_tot,   "k-", linewidth=3.5, label="Spillout totale")
    ax1.plot(sigma, spill_left,  "r--", linewidth=2.7, label="Spillout sinistro")
    ax1.plot(sigma, spill_right, "g--", linewidth=2.7, label="Spillout destro")

    ax1.set_xlim(0.0, 0.2)   # ZOOM
    ax1.set_ylim(0, 7)
    ax1.set_xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    ax1.set_ylabel("Spillout fraction (%)", fontsize=18)
    ax1.tick_params(axis="both", labelsize=14)
    ax1.grid(True, alpha=0.3)

    # Asse secondario per n_bande
    ax2 = ax1.twinx()
    ax2.plot(sigma, nbands,
             color="gray",
             linestyle=":",
             linewidth=2.7,
             alpha=0.5,
             label="Numero di bande")
    ax2.set_ylabel("Numero di bande occupate", fontsize=14)
    ax2.tick_params(labelsize=14)

    # Legenda combinata
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2,
               loc="upper center",
               bbox_to_anchor=(0.82, 1.01),
               framealpha=0.9, fontsize=9.5)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/spillout_vs_sigma_zoom.pdf")
    plt.close()



def plot_energies(sigma, E_tot, E_kin, E_coul, E_ext, E_xc):
    plt.figure(figsize=(7, 4))

    # Linee con stili diversi
    plt.plot(sigma, E_tot,  "k-",  linewidth=4.0, label="E_tot")
    plt.plot(sigma, E_kin,  "b--", linewidth=3.2, label="E_kin")
    plt.plot(sigma, E_coul, "r-.", linewidth=3.2, label="E_C")
    plt.plot(sigma, E_ext,  "g:",  linewidth=3.2, label="E_ext")
    plt.plot(sigma, E_xc,   "m--", linewidth=3.2, dashes=(4,2,1,2), label="E_xc")

    ax = plt.gca()
    add_K_inset(ax, "0.0001", pos=(0.40, 0.90, 0.31, 0.08), fontsize=14)

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel(r"Energia [$\mathrm{Ha}/a_0^2$]", fontsize=18)
    plt.tick_params(axis="both", labelsize=14)
    plt.grid(True, alpha=0.3)
    plt.legend(framealpha=0.5, fontsize=12)
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/energies_vs_sigma.pdf")
    plt.close()

def plot_energies_zoom(sigma, E_tot, E_kin, E_coul, E_ext, E_xc):
    plt.figure(figsize=(7, 4))

    # Linee con stili diversi (come nel grafico principale)
    plt.plot(sigma, E_tot,  "k-",  linewidth=4.0, label="E_tot")
    plt.plot(sigma, E_kin,  "b--", linewidth=3.2, label="E_kin")
    plt.plot(sigma, E_coul, "r-.", linewidth=3.2, label="E_coul")
    plt.plot(sigma, E_ext,  "g:",  linewidth=3.2, label="E_ext")
    plt.plot(sigma, E_xc,   "m--", linewidth=3.2, dashes=(4,2,1,2), label="E_xc")

    ax = plt.gca()
    add_K_inset(ax, "0.0001", pos=(0.40, 0.90, 0.31, 0.08), fontsize=14)

    plt.xlim(0.0, 0.2)
    plt.ylim(-0.04, 0.04)

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel(r"Energia [$\mathrm{Ha}/a_0^2$]", fontsize=18)
    plt.tick_params(axis="both", labelsize=14)
    plt.grid(True, alpha=0.3)

    plt.legend(framealpha=0.7, fontsize=12)
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/energies_vs_sigma_zoom.pdf")
    plt.close()


def plot_mu(sigma, mu, nbands):
    plt.figure(figsize=(7, 4))

    ax1 = plt.gca()

    add_K_inset(ax1, "0.0001", pos=(0.20, 0.90, 0.34, 0.08), fontsize=14)

    ax1.plot(sigma, mu, "r-", linewidth=4.0, label=r"$\mu$")

    ax1.set_xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    ax1.set_ylabel(r"Potenziale chimico $\mu$ [Ha]", fontsize=18)
    ax1.tick_params(axis="both", labelsize=14)
    ax1.grid(True, alpha=0.3)

    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-0.15, 0.0)

    # Asse secondario con numero di bande
    ax2 = ax1.twinx()
    ax2.plot(sigma, nbands,
             color="gray",
             linestyle=":",
             linewidth=3.2,
             alpha=0.5,
             label="Numero di bande")
    ax2.set_ylabel("Numero di bande occupate", fontsize=18)
    ax2.tick_params(labelsize=14)

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()

    ax1.legend(
        lines1 + lines2, labels1 + labels2,
        loc="lower center",
        framealpha=0.5,
        fontsize=12
    )

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/mu_vs_sigma.pdf")
    plt.close()


def plot_bands(sigma, nbands):
    plt.figure(figsize=(7, 4))
    plt.plot(sigma, nbands, "k-", linewidth=3.5)
    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel("Numero di bande occupate", fontsize=16)
    plt.tick_params(axis="both", labelsize=14)
    plt.grid(True, alpha=0.3)
    ax = plt.gca()
    add_K_inset(ax, "0.0001", pos=(0.60, 0.10, 0.30, 0.08), fontsize=14)
    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/bands_vs_sigma.pdf")
    plt.close()


def main():
    ensure_dir(OUTPUT_DIR)

    # Colonne:
    # 0:sigma  1:n_bande  2:mu  3:E_tot  4:E_kin  5:E_coul  6:E_ext  7:E_xc
    # 8:spillout_tot  9:spillout_L  10:spillout_R  11:dipolo  12:iter
    data = np.loadtxt(INPUT_FILE, comments="#")

    sigma      = data[:, 0]
    nbands     = data[:, 1]
    mu         = data[:, 2]
    E_tot      = data[:, 3]
    E_kin  = data[:, 4]
    E_coul = data[:, 5]
    E_ext  = data[:, 6]
    E_xc   = data[:, 7]
    spill_tot  = data[:, 8] * 100.0
    spill_left = data[:, 9] * 100.0
    spill_right= data[:,10] * 100.0
    # dipole   = data[:,11]
    # iters    = data[:,12]

    # Genera tutte le figure
    plot_spillout(sigma, spill_tot, spill_left, spill_right, nbands)
    plot_spillout_zoom(sigma, spill_tot, spill_left, spill_right, nbands)
    plot_energies(sigma, E_tot, E_kin, E_coul, E_ext, E_xc)
    plot_energies_zoom(sigma, E_tot, E_kin, E_coul, E_ext, E_xc)
    plot_mu(sigma, mu, nbands)
    plot_bands(sigma, nbands)

    print("\nTutte le figure salvate in:", OUTPUT_DIR)


if __name__ == "__main__":
    main()
