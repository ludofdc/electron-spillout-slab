#!/usr/bin/env python3
"""
Plot della struttura a bande E_alpha(kx) = eps_alpha + kx^2 / 2
per il gas elettronico in "discesa" (modello KS).

Legge i dati da:
  - eigenvalues.txt   : autovalori eps_alpha e potenziale chimico mu
  - output_ks.txt     : parametri sigma e K dall'header

La relazione di dispersione in unita' atomiche (hbar=1, m_e=1) e':
    E_alpha(kx) = eps_alpha + kx^2 / (2 m*)
con m* = 1 (elettrone libero), quindi curvatura = 1/2.

Il vettore d'onda di Fermi per ogni banda occupata e':
    kF_alpha = sqrt(2 * (mu - eps_alpha))

L'intervallo di kx e' scelto come ~1.4 * max(kF) per mostrare
anche la parte vuota delle parabole oltre il livello di Fermi.
"""

import numpy as np
import matplotlib.pyplot as plt
import re
import os

# Font settings (coerenti con gli altri script della tesi)
plt.rcParams.update({"font.size": 12})

# Posizione inset parametri [x, y, larghezza, altezza]
INSET_POS = [0.0, 0.0, 0.28, 0.16]


def read_eigenvalues(filepath):
    """Legge eigenvalues.txt: estrae mu dall'header e tutti gli autovalori."""
    mu = None
    eigenvalues = []
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('#'):
                match = re.search(r'mu\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)', line)
                if match:
                    mu = float(match.group(1))
            elif line:
                eigenvalues.append(float(line))
    return mu, np.array(eigenvalues)


def read_output_params(filepath):
    """Legge output_ks.txt: estrae sigma e K dall'header."""
    sigma = None
    K = None
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line.startswith('#'):
                break
            match_sigma = re.search(r'sigma_target\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)', line)
            match_K = re.search(r'E\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)', line)
            if match_sigma:
                sigma = float(match_sigma.group(1))
            if match_K:
                K = float(match_K.group(1))
    return sigma, K


def aggiungi_inset(ax, sigma, K, posizione):
    """Aggiunge box con parametri sigma e K (stile coerente con gli altri grafici)."""
    ax_in = ax.inset_axes(posizione)
    ax_in.axis("off")
    testo = (rf"$\sigma = {sigma:g}\;a_0^{{-2}}$" + "\n"
             + rf"$K = {K:g}\;\mathrm{{Ha}}/a_0$")
    ax_in.text(0.5, 0.5, testo, ha="center", va="center", fontsize=16,
               bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                         edgecolor="black", linewidth=0.8))


def main():
    # --- Percorsi dei file (modifica se necessario) ---
    script_dir = os.path.dirname(os.path.abspath(__file__))
    eigenvalues_file = os.path.join(script_dir, 'eigenvalues.txt')
    output_file = os.path.join(script_dir, 'output_ks.txt')

    # --- Lettura dati ---
    mu, all_eps = read_eigenvalues(eigenvalues_file)
    sigma, K = read_output_params(output_file)

    print(f"Parametri: sigma = {sigma} a0^-2, K = {K} Ha/a0")
    print(f"mu = {mu:.6f} Ha")
    print(f"Totale autovalori: {len(all_eps)}")

    # --- Selezione bande da plottare ---
    occupied_mask = all_eps < mu
    n_occ = np.sum(occupied_mask)
    n_show = n_occ + 1
    eps = all_eps[:n_show]

    print(f"Bande occupate: {n_occ}")
    for i in range(n_show):
        tag = "(occupata)" if eps[i] < mu else "(vuota)"
        print(f"  eps_{i} = {eps[i]:.6f} Ha  {tag}")

    # --- Vettori d'onda di Fermi ---
    kF = np.zeros(n_show)
    for i in range(n_show):
        diff = mu - eps[i]
        if diff > 0:
            kF[i] = np.sqrt(2 * diff)

    # --- Intervallo kx ---
    kx_max = np.max(kF) * 1.4
    kx = np.linspace(-kx_max, kx_max, 500)

    # --- Plot ---
    fig, ax = plt.subplots(figsize=(10, 7))

    # Colori per le bande occupate
    cmap = plt.cm.tab10
    colors_occ = [cmap(i) for i in range(n_occ)]
    color_empty = '#999999'

    for i in range(n_show):
        E = eps[i] + kx**2 / 2.0
        is_occupied = (eps[i] < mu)

        if is_occupied:
            color = colors_occ[i]
            # Parte occupata (sotto mu): tratto solido
            mask_occ = E <= mu
            ax.plot(kx[mask_occ], E[mask_occ], color=color, linewidth=2.5,
                    label=rf'$\varepsilon_{i} = {eps[i]:.4f}\;\mathrm{{Ha}}$')

            # Parte vuota (sopra mu): tratto sottile tratteggiato
            kx_left = kx[kx < -kF[i]]
            kx_right = kx[kx > kF[i]]
            ax.plot(kx_left, eps[i] + kx_left**2 / 2, color=color,
                    linewidth=1.5, linestyle='--', alpha=0.4)
            ax.plot(kx_right, eps[i] + kx_right**2 / 2, color=color,
                    linewidth=1.5, linestyle='--', alpha=0.4)

            # Punti ai kF
            ax.plot([-kF[i], kF[i]], [mu, mu], 'o', color=color,
                    markersize=6, zorder=5)

            # Shading stati occupati
            kx_fill = np.linspace(-kF[i], kF[i], 300)
            E_fill = eps[i] + kx_fill**2 / 2
            ax.fill_between(kx_fill, E_fill, mu, alpha=0.08, color=color)
        else:
            # Banda vuota
            ax.plot(kx, E, color=color_empty, linewidth=2, linestyle='--',
                    alpha=0.6,
                    label=rf'$\varepsilon_{i} = {eps[i]:.4f}\;\mathrm{{Ha}}$ (vuota)')

    # Livello di Fermi
    ax.axhline(y=mu, color='red', linewidth=2, linestyle='--', zorder=4,
               label=rf'$\mu\;\mathrm{{(Fermi)}} = {mu:.4f}\;\mathrm{{Ha}}$')

    # Inset parametri
    aggiungi_inset(ax, sigma, K, INSET_POS)

    # Assi e formattazione
    ax.set_xlabel(r'$k_x$ [$a_0^{-1}$]', fontsize=18)
    ax.set_ylabel(r'Energia [$\mathrm{Ha}$]', fontsize=18)
    ax.tick_params(axis="both", labelsize=16)

    y_min = min(eps) - 0.01
    y_max = mu + 0.06
    ax.set_xlim(-kx_max, kx_max)
    ax.set_ylim(y_min, y_max)

    ax.legend(
    fontsize=13,
    framealpha=0.9,
    loc="upper right",
    bbox_to_anchor=(1.005, 0.31)
)
    ax.grid(True, alpha=0.3, linestyle='--')

    plt.tight_layout()

    out_pdf = os.path.join(script_dir, 'band_structure_kx.pdf')
    plt.savefig(out_pdf, bbox_inches='tight')
    print(f"\nFigure salvate: {out_pdf}")


if __name__ == '__main__':
    main()