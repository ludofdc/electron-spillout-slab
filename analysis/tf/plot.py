#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Convergenza vs griglia: plot di dn(0) e dEkin in funzione di Nz (Thomas-Fermi).

Legge: output.txt
Genera: dn0_vs_Nz.pdf, dEkin_vs_Nz.pdf
"""

import numpy as np
import matplotlib.pyplot as plt


def leggi_dati_da_file(nome_file: str):
    """
    Atteso file con header (1 riga) + 4 colonne:
    1) Nz   2) n0   3) spill   4) Ekin
    """
    data = np.loadtxt(nome_file, skiprows=1)

    if data.ndim == 1:
        data = data.reshape(1, -1)
    if data.shape[1] != 4:
        raise ValueError(f"Mi aspettavo 4 colonne, ma ne ho trovate {data.shape[1]}.")

    Nz = data[:, 0].astype(int)
    n0 = data[:, 1]
    ekin = data[:, 3]
    return Nz, n0, ekin


def add_inset(ax, sigma, K, x=0.55, y=0.08, fontsize=18):
    # Ha in roman: \mathrm{Ha}
    testo = (
        rf"$\sigma = {sigma}\,a_0^{{-2}}$" + "\n" +
        rf"$K = {K}\,\mathrm{{Ha}}/a_0$"
    )
    ax.text(
        x, y, testo,
        transform=ax.transAxes,
        ha="left", va="bottom",
        fontsize=fontsize,
        bbox=dict(boxstyle="round", facecolor="white", edgecolor="black")
    )


def fai_plot(Nz, y, xlabel, ylabel, nome_pdf, sigma, K, ylim=None):
    fig, ax = plt.subplots()

    ax.plot(Nz, y, marker="o", lw=3.0, linestyle="-")
    ax.set_xlabel(xlabel, fontsize=18)
    ax.set_ylabel(ylabel, fontsize=18)
    ax.tick_params(axis="both", labelsize=16)
    ax.grid(True)

    if ylim is not None:
        ax.set_ylim(ylim[0], ylim[1])

    # niente offset/formatting “strano”
    ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    ax.yaxis.offsetText.set_visible(False)

    add_inset(ax, sigma=sigma, K=K, x=0.55, y=0.08, fontsize=16)

    fig.tight_layout()
    fig.savefig(nome_pdf)
    plt.close(fig)


def main():
    nome_file = "output.txt"

    sigma = 0.1
    K = 0.0001

    n_bg = 0.0049999919

    Nz, n0, ekin = leggi_dati_da_file(nome_file)

    # ordina per Nz crescente
    ordine = np.argsort(Nz)
    Nz = Nz[ordine]
    n0 = n0[ordine]
    ekin = ekin[ordine]

    dn0_plot = (n0 - n_bg) * 1e9 
    fai_plot(
        Nz, dn0_plot,
        xlabel=r"$N_z$",
        ylabel=r"$(n(0)-n_{\mathrm{bg}})\;[10^{-9}\,a_0^{-3}]$",
        nome_pdf="dn0_vs_Nz.pdf",
        sigma=sigma, K=K,
        ylim=None
    )

    Eref = ekin[-1]                 
    dE_plot = (ekin - Eref) * 1e9   
    fai_plot(
        Nz, dE_plot,
        xlabel=r"$N_z$",
        ylabel=r"$10^{9}\,(E_{\mathrm{kin}}-E_{\mathrm{kin}}^{max})\;[\mathrm{Ha}]$",
        nome_pdf="dEkin_vs_Nz.pdf",
        sigma=sigma, K=K,
        ylim=None
    )


if __name__ == "__main__":
    main()