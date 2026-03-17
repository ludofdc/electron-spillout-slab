#!/usr/bin/env python3
"""
Visualizzazione autofunzioni Kohn-Sham e decomposizione densita.

Legge: output_ks.txt, autofunzioni_ks.txt, eigenvalues.txt
Genera tre PDF:
  - autofunzioni_non_pesate.pdf
  - autofunzioni_pesate.pdf
  - decomposizione_densita.pdf

Uso:
  python3 plot_autofunzioni.py              # mostra tutte le bande occupate
  python3 plot_autofunzioni.py --nbands 5   # mostra solo le prime 5 bande
"""

import argparse
import numpy as np
import matplotlib.pyplot as plt

# Font settings
plt.rcParams.update({"font.size": 12})

# Posizioni inset [x, y, larghezza, altezza]
INSET_UNWEIGHTED = [0.36, 0.85, 0.28, 0.16]
INSET_WEIGHTED = [0.0, 0.85, 0.28, 0.16]
INSET_DECOMPOSITION = [0.0, 0.85, 0.28, 0.16]


def carica_dati():
    """Carica dati da file output"""
    # Densità e griglia da output_ks.txt
    data = np.loadtxt('output_ks.txt')
    z = data[:, 0]
    n = data[:, 1]
    
    # Autofunzioni da autofunzioni_ks.txt
    psi_data = np.loadtxt('autofunzioni_ks.txt')
    z_psi = psi_data[:, 0]
    psi_sq = psi_data[:, 1:]
    
    # Autovalori
    eigenvalues = np.loadtxt('eigenvalues.txt')
    
    # Parametri dall'header
    params = {}
    with open('output_ks.txt', 'r') as f:
        for line in f:
            if line.startswith('#'):
                if 'sigma_target' in line:
                    params['sigma'] = float(line.split('=')[1].split()[0])
                elif 'E =' in line and 'E_tot' not in line:
                    params['K'] = float(line.split('=')[1].split()[0])
                elif 'mu =' in line:
                    params['mu'] = float(line.split('=')[1].split()[0])
    
    return z, n, z_psi, psi_sq, eigenvalues, params


def aggiungi_inset(ax, sigma, K, posizione):
    """Aggiunge box con parametri sigma e K"""
    ax_in = ax.inset_axes(posizione)
    ax_in.axis("off")
    
    testo = rf"$\sigma = {sigma:g}\;a_0^{{-2}}$" + "\n" + rf"$K = {K:g}\;$Ha/$a_0$"
    ax_in.text(0.5, 0.5, testo, ha="center", va="center", fontsize=14,
               bbox=dict(boxstyle="round,pad=0.35", facecolor="white", 
                        edgecolor="black", linewidth=0.8))


def grafico_autofunzioni(z, psi_sq, eigenvalues, mu, sigma, K, n_bands):
    """Crea grafici autofunzioni non pesate e pesate"""
    
    # Normalizzazione: le autofunzioni salvate vanno divise per dz
    dz = z[1] - z[0]
    psi_sq_norm = psi_sq / dz
    
    # Trova bande occupate (epsilon < mu)
    occupate = np.where(eigenvalues < mu)[0]
    
    if n_bands is not None:
        occupate = occupate[:n_bands]
    
    colori = plt.cm.viridis(np.linspace(0.1, 0.9, len(occupate)))
    
    # --- Grafico 1: Autofunzioni non pesate ---
    fig1, ax1 = plt.subplots(figsize=(8, 6))
    
    for idx, i in enumerate(occupate):
        label = f'$|\\psi_{{{i}}}|^2$, $\\varepsilon_{{{i}}} = {eigenvalues[i]:.4f}$'
        ax1.plot(z, psi_sq_norm[:, i], label=label, color=colori[idx], linewidth=2.5)
    
    ax1.set_xlabel('$z$ [$a_0$]', fontsize=18)
    ax1.set_ylabel('$|\\psi_\\alpha(z)|^2$ [$a_0^{-1}$]', fontsize=18)
    ax1.tick_params(axis="both", labelsize=16)
    ax1.legend(loc='best', framealpha=0.9, fontsize=11.6)
    ax1.grid(True, alpha=0.3, linestyle='--')
    ax1.axhline(y=0, color='k', linewidth=0.8)
    
    aggiungi_inset(ax1, sigma, K, INSET_UNWEIGHTED)
    
    plt.tight_layout()
    plt.savefig('autofunzioni_non_pesate.pdf', dpi=300, bbox_inches='tight')
    plt.close()
    print("  ✓ autofunzioni_non_pesate.pdf")
    
    # --- Grafico 2: Autofunzioni pesate ---
    fig2, ax2 = plt.subplots(figsize=(8, 6))
    
    for idx, i in enumerate(occupate):
        peso = mu - eigenvalues[i]
        psi_pesato = peso * psi_sq_norm[:, i] / np.pi
        
        label = f'$(\\mu - \\varepsilon_{{{i}}}) |\\psi_{{{i}}}|^2 / \\pi$'
        ax2.plot(z, psi_pesato, label=label, color=colori[idx], linewidth=2.5)
    
    ax2.set_xlabel('$z$ [$a_0$]', fontsize=18)
    ax2.set_ylabel(r'$\frac{1}{\pi}(\mu - \varepsilon_\alpha) |\psi_\alpha(z)|^2$ [$a_0^{-3}$]', fontsize=18)
    ax2.tick_params(axis="both", labelsize=16)
    ax2.legend(loc='best', framealpha=0.9, fontsize=11.8)
    ax2.grid(True, alpha=0.3, linestyle='--')
    ax2.axhline(y=0, color='k', linewidth=0.8)
    
    aggiungi_inset(ax2, sigma, K, INSET_WEIGHTED)
    
    plt.tight_layout()
    plt.savefig('autofunzioni_pesate.pdf', dpi=300, bbox_inches='tight')
    plt.close()
    print("  ✓ autofunzioni_pesate.pdf")


def grafico_decomposizione(z, psi_sq, eigenvalues, mu, n_scf, sigma, K, n_bands):
    """Crea grafico decomposizione densità (contributi impilati)"""
    
    dz = z[1] - z[0]
    psi_sq_norm = psi_sq / dz
    
    occupate = np.where(eigenvalues < mu)[0]
    
    # Bande da visualizzare come aree
    if n_bands is not None:
        n_plot = min(n_bands, len(occupate))
    else:
        n_plot = len(occupate)
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    colori = plt.cm.viridis(np.linspace(0.1, 0.9, n_plot))
    
    # Somma cumulativa
    densita_cumulativa = np.zeros_like(z)
    
    for idx in range(n_plot):
        i = occupate[idx]
        peso = mu - eigenvalues[i]
        contributo = peso * psi_sq_norm[:, i] / np.pi
        
        ax.fill_between(z, densita_cumulativa, densita_cumulativa + contributo,
                        alpha=0.7, color=colori[idx], label=f'Banda {i}')
        
        densita_cumulativa += contributo
    
    # Aggiungi bande rimanenti (se presenti)
    if len(occupate) > n_plot:
        for i in occupate[n_plot:]:
            peso = mu - eigenvalues[i]
            contributo = peso * psi_sq_norm[:, i] / np.pi
            densita_cumulativa += contributo
        
        ax.plot(z, densita_cumulativa, 'r--', linewidth=2, alpha=0.7,
               label=f'Somma tutte le {len(occupate)} bande', zorder=9)
    
    # Densità SCF
    ax.plot(z, n_scf, 'k-', linewidth=2.5, label='$n(z)$ totale', zorder=10)
    
    ax.set_xlabel('$z$ [$a_0$]', fontsize=18)
    ax.set_ylabel('$n(z)$ [$a_0^{-3}$]', fontsize=18)
    ax.tick_params(axis="both", labelsize=16)
    ax.legend(fontsize=13, ncol=1, loc='best', framealpha=0.9)
    ax.grid(True, alpha=0.3)
    
    aggiungi_inset(ax, sigma, K, INSET_DECOMPOSITION)
    
    plt.tight_layout()
    plt.savefig('decomposizione_densita.pdf', dpi=300, bbox_inches='tight')
    plt.close()
    print("  ✓ decomposizione_densita.pdf")


def main():
    ap = argparse.ArgumentParser(
        description="Grafici autofunzioni Kohn-Sham e decomposizione densita"
    )
    ap.add_argument(
        "--nbands", type=int, default=None,
        help="Numero di bande da visualizzare (default: tutte le occupate)"
    )
    args = ap.parse_args()

    print("\nCaricamento dati...")
    z, n_scf, z_psi, psi_sq, eigenvalues, params = carica_dati()

    sigma = params.get('sigma', 0.1)
    K = params.get('K', 0.1)
    mu = params.get('mu')

    occupate = np.where(eigenvalues < mu)[0]

    print(f"  sigma = {sigma} a0^-2")
    print(f"  K = {K} Ha/a0")
    print(f"  mu = {mu:.6f} Ha")
    print(f"  Bande occupate: {len(occupate)}")

    n_bands = args.nbands

    print("\nGenerazione grafici...")
    grafico_autofunzioni(z_psi, psi_sq, eigenvalues, mu, sigma, K, n_bands)
    grafico_decomposizione(z_psi, psi_sq, eigenvalues, mu, n_scf, sigma, K, n_bands)

    print("\nFile generati:")
    print("  1. autofunzioni_non_pesate.pdf")
    print("  2. autofunzioni_pesate.pdf")
    print("  3. decomposizione_densita.pdf")


if __name__ == '__main__':
    main()