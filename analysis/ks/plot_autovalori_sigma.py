#!/usr/bin/env python3
"""
Plot degli autovalori Kohn-Sham in funzione di sigma.

Legge: sweep_sigma_autovalori.txt
Genera: eps_all_vs_sigma.pdf, eps_bound_vs_sigma.pdf, n_bound_vs_sigma.pdf
"""
import numpy as np
import matplotlib.pyplot as plt
import os

# ==========================
# Parametri principali
# ==========================
INPUT_FILE = "sweep_sigma_autovalori.txt"
OUTPUT_DIR = "fig_autovalori"


def ensure_dir(path):
    if not os.path.exists(path):
        os.makedirs(path)

def add_K_inset(ax, K_value, pos, fontsize=8, unit=r"\mathrm{Ha}/a_0"):
    """
    pos = (x0, y0, w, h) in coordinate ax.transAxes (0..1)
    K_value: numero o stringa
    """
    ax_K = ax.inset_axes(pos, transform=ax.transAxes)

    K_str = f"{K_value}" if isinstance(K_value, str) else f"{K_value:g}"

    ax_K.text(
        0.5, 0.5,
        rf"$K = {K_str}\,{unit}$",
        ha="center", va="center", fontsize=fontsize
    )
    ax_K.set_xticks([])
    ax_K.set_yticks([])
    ax_K.set_frame_on(True)
    return ax_K


def plot_all_levels(sigma, eps):
    """
    Grafico di tutti gli autovalori ε_n(σ).
    """
    n_levels = eps.shape[1]

    plt.figure(figsize=(7, 4))

    for n in range(n_levels):
        if n == 0:
            plt.plot(sigma, eps[:, n], "k-", linewidth=2.5, label=r"$\epsilon_0$")
        else:
            plt.plot(sigma, eps[:, n], linewidth=2.5, label=rf"$\epsilon_{n}$")

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel(r"Autovalori $\epsilon_n$ (Ha)", fontsize=18)
    plt.tick_params(axis="both", labelsize=16)
    plt.grid(True, alpha=0.3)

    ax = plt.gca()
    add_K_inset(ax, "0.0001", pos=(0.60, 0.82, 0.34, 0.09), fontsize=13)

    plt.legend(loc="center left",
               bbox_to_anchor=(1.02, 0.5),
               framealpha=0.9,
               fontsize=13)

    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "eps_all_vs_sigma.pdf"), bbox_inches="tight")
    plt.close()


def plot_bound_levels(sigma, eps):
    """
    Grafico solo degli stati legati (ε_n < 0), con riga di riferimento a 0.
    """
    n_levels = eps.shape[1]

    plt.figure(figsize=(7, 4))

    for n in range(n_levels):
        eps_n = eps[:, n].copy()
        eps_n[eps_n >= 0.0] = np.nan
        if n == 0:
            plt.plot(sigma, eps_n, "k-", linewidth=2.5,
                     label=r"Stati legati ($\epsilon_n < 0$)")
        else:
            plt.plot(sigma, eps_n, linewidth=2.5)

    plt.axhline(0.0, color="gray", linestyle="--", linewidth=2.5, alpha=0.7)

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel(r"Autovalori $\epsilon_n$ (Ha)", fontsize=18)
    plt.tick_params(axis="both", labelsize=16)
    plt.grid(True, alpha=0.3)

    ax = plt.gca()
    add_K_inset(ax, "0.0001", pos=(0.02, 0.25, 0.32, 0.09), fontsize=14)

    plt.legend(loc="lower left", framealpha=0.9, fontsize=14)
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "eps_bound_vs_sigma.pdf"))
    plt.close()


def plot_n_bound(sigma, eps):
    """
    Numero di stati legati (ε_n < 0) in funzione di σ.
    """
    n_bound = np.sum(eps < 0.0, axis=1)

    plt.figure(figsize=(7, 4))
    plt.step(sigma, n_bound, where="mid", linewidth=3.0, color="k")

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel("Numero di stati legati", fontsize=18)
    plt.tick_params(axis="both", labelsize=16)
    plt.grid(True, alpha=0.3)

    ax = plt.gca()
    ax.set_xlim(0.03, 1.0)
    add_K_inset(ax, "0.0001", pos=(0.65, 0.1, 0.30, 0.09), fontsize=13)

    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "n_bound_vs_sigma.pdf"))
    plt.close()

    jumps = np.where(np.diff(n_bound) != 0)[0]
    if len(jumps) > 0:
        print("\nPunti in cui cambia il numero di stati legati:")
        for j in jumps:
            print(f"  sigma ≈ {sigma[j]:.4f} -> n_bound: {n_bound[j]} → {n_bound[j+1]}")


def main():
    ensure_dir(OUTPUT_DIR)

    # File: sigma  eps_0  eps_1  ...  eps_9
    data = np.loadtxt(INPUT_FILE, comments="#")

    sigma = data[:, 0]
    eps   = data[:, 1:]  # tutte le colonne degli autovalori

    plot_all_levels(sigma, eps)
    plot_bound_levels(sigma, eps)
    plot_n_bound(sigma, eps)

    print(f"\nFigure salvate in: {OUTPUT_DIR}/")
    print(" - eps_all_vs_sigma.pdf")
    print(" - eps_bound_vs_sigma.pdf")
    print(" - n_bound_vs_sigma.pdf")


if __name__ == "__main__":
    main()
