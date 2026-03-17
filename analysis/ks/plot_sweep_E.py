#!/usr/bin/env python3
"""
Plot dei risultati dello sweep sul campo elettrico E (effetto Stark).

Legge: sweep_E_spillout.txt (e opzionalmente sweep_E_autovalori.txt)
Genera fino a 9 PDF con spillout, dipolo, polarizzabilita, asimmetria,
energia totale, sommario multi-pannello e autovalori vs E.

Uso:
  python3 plot_sweep_E.py    # dalla cartella con i file di output
"""

import numpy as np
import matplotlib.pyplot as plt


def add_sigma_inset(ax, sigma_value="0.1", pos=(0.78, 0.88, 0.18, 0.08), fontsize=11):
    """Inserisce un box con sigma in coordinate assi."""
    ax_in = ax.inset_axes(pos, transform=ax.transAxes)
    ax_in.text(
        0.5, 0.5,
        rf"$\sigma = {sigma_value}\; a_0^{{-2}}$",
        ha="center", va="center", fontsize=fontsize
    )
    ax_in.set_xticks([])
    ax_in.set_yticks([])
    ax_in.set_frame_on(True)
    return ax_in


def main():
    # Colonne: E  spillout_tot  spillout_left  spillout_right  dipolo  E_tot  mu  n_bande  iter_scf
    data = np.loadtxt('sweep_E_spillout.txt', comments='#')

    E = data[:, 0]
    spillout_tot = data[:, 1]
    spillout_left = data[:, 2]
    spillout_right = data[:, 3]
    dipolo = data[:, 4]
    E_tot = data[:, 5]
    mu = data[:, 6]
    n_bande = data[:, 7]

    # =====================
    # PLOT 1: Spillout vs E
    # =====================
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(E, spillout_tot * 100, 'k-', lw=4.0, label='Spillout totale')
    ax.plot(E, spillout_left * 100, 'r--', lw=3.0, label='Spillout sinistro')
    ax.plot(E, spillout_right * 100, 'g--', lw=3.0, label='Spillout destro')
    ax.set_xlabel(r'Campo elettrico $K$ [$\mathrm{Ha}/a_0$]', fontsize=18)
    ax.set_ylabel('Spillout fraction [%]', fontsize=18)
    ax.tick_params(axis="both", labelsize=16)
    ax.legend(fontsize=16)
    add_sigma_inset(ax, "0.1", pos=(0.45, 0.88, 0.16, 0.07), fontsize=16)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig('spillout_vs_E.pdf')
    plt.close()
    print('Salvato: spillout_vs_E.pdf')

    # =====================
    # PLOT 2: Dipolo vs E
    # =====================
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(E, dipolo, 'b-', lw=2, marker='o', markersize=5)
    ax.set_xlabel(r'Campo elettrico $E$ (Ha/a$_0$)', fontsize=14)
    ax.set_ylabel(r'Dipolo $d = \int z \, n(z) \, dz$ (a$_0^{-1}$)', fontsize=14)
    ax.grid(True, alpha=0.3)
    ax.axhline(y=0, color='gray', ls='--', alpha=0.5)
    plt.tight_layout()
    plt.savefig('dipolo_vs_E.pdf')
    plt.close()
    print('Salvato: dipolo_vs_E.pdf')

    # =====================
    # PLOT 3: Polarizzabilita (dipolo/E)
    # =====================
    fig, ax = plt.subplots(figsize=(10, 6))
    mask = E > 1e-10
    polarizzabilita = None
    if np.sum(mask) > 1:
        polarizzabilita = dipolo[mask] / E[mask]
        ax.plot(E[mask], polarizzabilita, 'g-', lw=2, marker='s', markersize=5)
        ax.set_xlabel(r'Campo elettrico $E$ (Ha/a$_0$)', fontsize=14)
        ax.set_ylabel(r'Polarizzabilita $\alpha = d/E$ (a$_0^{2}$)', fontsize=14)
        ax.grid(True, alpha=0.3)
        if len(polarizzabilita) > 0:
            ax.axhline(y=polarizzabilita[0], color='red', ls='--', lw=1.5,
                       label=rf'$\alpha(E\to0) \approx {polarizzabilita[0]:.3f}\,a_0^2$')
            ax.legend(fontsize=12)
        plt.tight_layout()
        plt.savefig('polarizzabilita_vs_E.pdf')
        plt.close()
        print('Salvato: polarizzabilita_vs_E.pdf')

    # =====================
    # PLOT 4: Asimmetria
    # =====================
    asimmetria = (spillout_right - spillout_left) / (spillout_tot + 1e-15)
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(E, asimmetria, 'g-', lw=2)
    ax.axhline(y=0, color='gray', ls='--', alpha=0.5)
    ax.set_xlabel(r'Campo elettrico $E$ (Ha/a$_0$)', fontsize=14)
    ax.set_ylabel(r'Asimmetria $(S_R - S_L) / S_{tot}$', fontsize=14)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig('asimmetria_vs_E.pdf')
    plt.close()
    print('Salvato: asimmetria_vs_E.pdf')

    # =====================
    # PLOT 5: Energia totale
    # =====================
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(E, E_tot * 1000, 'b-', lw=2)
    ax.set_xlabel(r'Campo elettrico $E$ (Ha/a$_0$)', fontsize=14)
    ax.set_ylabel(r'$E_{tot}$ (mHa/a$_0^2$)', fontsize=14)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig('energia_vs_E.pdf')
    plt.close()
    print('Salvato: energia_vs_E.pdf')

    # =====================
    # PLOT 6: Multi-panel summary
    # =====================
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))

    ax = axes[0, 0]
    ax.plot(E, spillout_tot * 100, 'k-', lw=2, label='Totale')
    ax.plot(E, spillout_left * 100, 'r--', lw=1.5, label='Sinistra')
    ax.plot(E, spillout_right * 100, 'g--', lw=1.5, label='Destra')
    ax.set_xlabel(r'$E$ (Ha/a$_0$)')
    ax.set_ylabel('Spillout (%)')
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)

    ax = axes[0, 1]
    ax.plot(E, dipolo, 'b-', lw=2, marker='o', markersize=4)
    ax.axhline(y=0, color='gray', ls='--', alpha=0.5)
    ax.set_xlabel(r'$E$ (Ha/a$_0$)')
    ax.set_ylabel(r'Dipolo (a$_0^{-1}$)')
    ax.grid(True, alpha=0.3)

    ax = axes[0, 2]
    if polarizzabilita is not None and np.sum(mask) > 1:
        ax.plot(E[mask], polarizzabilita, 'g-', lw=2, marker='s', markersize=4)
        ax.set_xlabel(r'$E$ (Ha/a$_0$)')
        ax.set_ylabel(r'$\alpha$ = d/E (a$_0^{2}$)')
        ax.grid(True, alpha=0.3)

    ax = axes[1, 0]
    ax.plot(E, asimmetria, 'g-', lw=2)
    ax.axhline(y=0, color='gray', ls='--', alpha=0.5)
    ax.set_xlabel(r'$E$ (Ha/a$_0$)')
    ax.set_ylabel('Asimmetria')
    ax.grid(True, alpha=0.3)

    ax = axes[1, 1]
    ax.plot(E, E_tot * 1000, 'b-', lw=2)
    ax.set_xlabel(r'$E$ (Ha/a$_0$)')
    ax.set_ylabel(r'$E_{tot}$ (mHa/a$_0^2$)')
    ax.grid(True, alpha=0.3)

    ax = axes[1, 2]
    ax.plot(E, mu, 'm-', lw=2)
    ax.set_xlabel(r'$E$ (Ha/a$_0$)')
    ax.set_ylabel(r'$\mu$ (Ha)')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('sweep_E_summary.pdf')
    plt.close()
    print('Salvato: sweep_E_summary.pdf')

    # =====================
    # PLOT 7: Autovalori vs E (se il file esiste)
    # =====================
    try:
        eps_data = np.loadtxt('sweep_E_autovalori.txt', comments='#')
        E_eps = eps_data[:, 0]
        autovalori = eps_data[:, 1:]

        fig, ax = plt.subplots(figsize=(10, 6))
        colors = plt.cm.tab10(np.arange(10))

        for i in range(min(8, autovalori.shape[1])):
            ax.plot(E_eps, autovalori[:, i], 'o-', color=colors[i], lw=1.5,
                    markersize=5, label=rf'$\varepsilon_{i}$')

        ax.plot(E, mu, 'k--', lw=2, label=r'$\mu$ (Fermi)')

        ax.set_xlabel(r'Campo elettrico $E$ (Ha/a$_0$)', fontsize=14)
        ax.set_ylabel(r'Energia (Ha)', fontsize=14)
        ax.legend(fontsize=10, ncol=3)
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig('autovalori_vs_E.pdf')
        plt.close()
        print('Salvato: autovalori_vs_E.pdf')

        # Zoom sui primi livelli occupati
        fig, ax = plt.subplots(figsize=(10, 6))
        n_occ = int(n_bande[0])
        for i in range(min(n_occ + 2, autovalori.shape[1])):
            marker = 'o' if i < n_occ else 's'
            ls = '-' if i < n_occ else '--'
            ax.plot(E_eps, autovalori[:, i], marker=marker, ls=ls, color=colors[i],
                    lw=1.5, markersize=5,
                    label=rf'$\varepsilon_{i}$' + (' (occ)' if i < n_occ else ''))

        ax.plot(E, mu, 'k--', lw=2, label=r'$\mu$')
        ax.set_xlabel(r'Campo elettrico $E$ (Ha/a$_0$)', fontsize=14)
        ax.set_ylabel(r'Energia (Ha)', fontsize=14)
        ax.legend(fontsize=11)
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig('autovalori_vs_E_zoom.pdf')
        plt.close()
        print('Salvato: autovalori_vs_E_zoom.pdf')

    except FileNotFoundError:
        print('sweep_E_autovalori.txt non trovato, skip plot autovalori')


if __name__ == "__main__":
    main()
