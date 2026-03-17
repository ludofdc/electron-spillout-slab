#!/usr/bin/env python3
"""
Plot combinato di autovalori e potenziale chimico mu vs sigma (Kohn-Sham).

Legge: sweep_sigma_autovalori.txt, sweep_sigma.txt
Genera: eps_levels_plus_mu_vs_sigma.pdf (e versione zoom)
"""
import numpy as np
import matplotlib.pyplot as plt
import os

# ==========================
# Parametri principali
# ==========================
EV_FILE = "sweep_sigma_autovalori.txt"
MU_FILE = "sweep_sigma.txt"
OUTPUT_DIR = "fig_autovalori"


def ensure_dir(path):
    if not os.path.exists(path):
        os.makedirs(path)


def add_K_inset(ax, K_value, pos, fontsize=8, unit=r"\mathrm{Ha}/a_0"):
    """
    pos = (x0, y0, w, h) in coordinate ax.transAxes (0..1)
    K_value: lo scrivi tu (numero o stringa)
    """
    ax_K = ax.inset_axes(pos, transform=ax.transAxes)
    ax_K.patch.set_alpha(0.4)   # 0 = trasparente, 1 = opaco

    # se vuoi poter passare anche stringhe tipo "0.01" o "1.0e-3"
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


def load_eigenvalues():
    """
    Ritorna: sigma_ev (N,), eps (N, n_levels)
    """
    data = np.loadtxt(EV_FILE, comments="#")
    sigma_ev = data[:, 0]
    eps = data[:, 1:]
    return sigma_ev, eps


def load_mu():
    """
    Ritorna: sigma_mu (M,), mu (M,)
    File sweep_sigma.txt:
    # 1:sigma  2:n_bande  3:mu  4:E_tot  ...
    """
    data = np.loadtxt(MU_FILE, comments="#")
    sigma_mu = data[:, 0]
    mu = data[:, 2]
    return sigma_mu, mu


def mu_on_sigma_grid(sigma_target, sigma_src, mu_src, rtol=1e-12, atol=1e-15):
    """
    Restituisce mu valutato su sigma_target.
    - Se le griglie coincidono (stessa shape + allclose) restituisce mu_src.
    - Altrimenti interpola mu_src su sigma_target in modo robusto.
    """
    # Caso facile: stessa griglia (evita crash di np.allclose su shape diverse)
    if (sigma_target.shape == sigma_src.shape) and np.allclose(sigma_target, sigma_src, rtol=rtol, atol=atol):
        return mu_src

    # Assicuro monotonia per np.interp (richiede x crescente)
    order = np.argsort(sigma_src)
    sigma_sorted = sigma_src[order]
    mu_sorted = mu_src[order]

    # Se sigma_target esce dal range, metto NaN per accorgersene subito
    return np.interp(sigma_target, sigma_sorted, mu_sorted, left=np.nan, right=np.nan)


def plot_levels_with_mu(sigma_ev, eps, sigma_mu, mu, nbands):
    """
    Grafico di tutti gli autovalori ε_n(σ) con sovrapposto µ(σ).
    Se le griglie in σ non coincidono, µ viene interpolato su sigma_ev.
    """
    mu_on_ev = mu_on_sigma_grid(sigma_ev, sigma_mu, mu)

    n_levels = eps.shape[1]

    plt.figure(figsize=(7.5, 4.5))

    # Autovalori: ground state più marcato, gli altri più sottili
    for n in range(n_levels):
        if n == 0:
            plt.plot(
                sigma_ev, eps[:, n],
                "k-",
                linewidth=2.2,
                label=r"$\epsilon_0$"
            )
        else:
            plt.plot(
                sigma_ev, eps[:, n],
                linewidth=2.0,
                alpha=0.9,
                label=rf"$\epsilon_{n}$"
            )

    # µ(σ)
    plt.plot(
        sigma_ev, mu_on_ev,
        color="tab:red",
        linewidth=3.0,
        linestyle=(0, (6, 3)),  # 6 on, 3 off
        label=r"$\mu(\sigma)$"
    )

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel(r"Energia [$\mathrm{Ha}$]", fontsize=18)
    plt.ylim(-0.6, 0.3)
    plt.tick_params(axis="both", labelsize=16)
    plt.grid(False)

    # ---------------------------------------
    # AGGIUNTA: salti di banda (asse destro)
    # ---------------------------------------
    ax1 = plt.gca()
    ax1.set_xlim(0.0, 1.0)

    # Indici in cui il numero di bande cambia
    jump_idx = np.where(np.diff(nbands) != 0)[0]
    sigma_jumps = sigma_mu[jump_idx + 1]

    # Righe verticali ai salti di banda
    for i, xj in enumerate(sigma_jumps):
        ax1.axvline(
            x=xj,
            color="gray",
            linestyle=":",
            linewidth=2.0,
            alpha=1.0,
        )

    ax = plt.gca()
    add_K_inset(ax, "0.0001", pos=(0.05, 0.05, 0.36, 0.09), fontsize=14)

    # legenda fuori a destra per non coprire il grafico
    plt.legend(
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        framealpha=0.9,
        fontsize=12
    )

    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, "eps_levels_plus_mu_vs_sigma.pdf")
    plt.savefig(out, bbox_inches="tight")
    plt.close()
    print(f"Salvato: {out}")


def plot_levels_with_mu_zoom(sigma_ev, eps, sigma_mu, mu, nbands):
    """
    Versione zoom del grafico autovalori + µ + salti di banda.
    """
    mu_on_ev = mu_on_sigma_grid(sigma_ev, sigma_mu, mu)

    plt.figure(figsize=(7.5, 4.5))

    n_levels = eps.shape[1]

    # --- Autovalori ---
    for n in range(n_levels):
        if n == 0:
            plt.plot(sigma_ev, eps[:, n], "k-", linewidth=1.8)
        else:
            plt.plot(sigma_ev, eps[:, n], linewidth=1.8, alpha=0.9)

    # --- µ(σ) ---
    plt.plot(
        sigma_ev, mu_on_ev,
        color="tab:red",
        linewidth=4.0,
        label=r"$\mu(\sigma)$"
    )

    # --- Linea a E = 0 ---
    plt.axhline(0.0, color="gray", linestyle="--", linewidth=2.0, alpha=0.7)

    # --- ZOOM ---
    plt.xlim(0, 0.2)
    plt.ylim(-0.25, 0.25)

    plt.xlabel(r"$\sigma\,[a_0^{-2}]$", fontsize=18)
    plt.ylabel(r"Energia (Ha)",fontsize=18)
    plt.tick_params(axis="both", labelsize=15)
    plt.grid(False)

    # ---------------------------------------
    # AGGIUNTA: salti di banda (asse destro)
    # ---------------------------------------
    ax1 = plt.gca()
    ax1.set_xlim(0.0, 0.2)

    # Indici in cui il numero di bande cambia
    jump_idx = np.where(np.diff(nbands) != 0)[0]
    sigma_jumps = sigma_mu[jump_idx + 1]

    # Righe verticali ai salti di banda
    for i, xj in enumerate(sigma_jumps):
        ax1.axvline(
            x=xj,
            color="gray",
            linestyle=":",
            linewidth=2.0,
            alpha=1.0,
            label="Salti di banda" if i == 0 else None
        )

    # Inset con K
    add_K_inset(ax1, "0.0001", pos=(0.67, 0.90, 0.32, 0.09), fontsize=13)

    # Legenda (unica, su ax1)
    handles, labels = ax1.get_legend_handles_labels()
    ax1.legend(
        handles,
        labels,
        loc="upper right",
        bbox_to_anchor=(1.0, 0.9),
        framealpha=0.7,
        fontsize=13
    )

    plt.tight_layout()
    out = os.path.join(OUTPUT_DIR, "eps_levels_plus_mu_vs_sigma_zoom.pdf")
    plt.savefig(out, bbox_inches="tight")
    plt.close()
    print(f"Salvato: {out}")


def main():
    ensure_dir(OUTPUT_DIR)

    sigma_ev, eps = load_eigenvalues()
    sigma_mu, mu = load_mu()

    data_sigma = np.loadtxt("sweep_sigma.txt", comments="#")
    nbands = data_sigma[:, 1]

    plot_levels_with_mu(sigma_ev, eps, sigma_mu, mu, nbands)
    plot_levels_with_mu_zoom(sigma_ev, eps, sigma_mu, mu, nbands)


if __name__ == "__main__":
    main()
