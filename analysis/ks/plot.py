#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Convergenza vs griglia: plot di dn(0), dEkin e spillout in funzione di Nz (Kohn-Sham).

Legge file tipo N100.txt, N200.txt, ... nella cartella corrente.
Genera: dn0_vs_Nz.pdf, dEkin_vs_Nz.pdf, spillout_vs_Nz.pdf
"""

import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def parse_Nz_from_filename(fname: str) -> int:
    stem = Path(fname).stem  # "N100"
    m = re.match(r"^N(\d+)$", stem)
    if not m:
        raise ValueError(f"Nome file non riconosciuto: {fname} (atteso tipo N100.txt)")
    return int(m.group(1))


def leggi_file_N(fname: str):
    """
    Legge un file tipo N100.txt con header/commenti e colonne:
    z  n(z)  n_bg(z)  V_ext(z)  V_coul(z)  V_xc(z)  V_eff(z)

    Estrae:
    - Nz (dal nome file)
    - n0 = n(z~0)
    - nbg0 = n_bg(z~0)
    - E_kin (da header)
    - sigma_target (da header)
    - K (da header: riga '# E = ... Ha/a0')
    - spillout (da riga '° Spillout tot = ... (fraction)')
    """
    Nz = parse_Nz_from_filename(fname)

    sigma = None
    K = None
    Ekin = None
    spill = None

    z_list, n_list, nbg_list = [], [], []

    with open(fname, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue

            # Header/commenti con '#'
            if s.startswith("#"):
                if "sigma_target" in s:
                    m = re.search(r"sigma_target\s*=\s*([+-]?\d+(\.\d+)?([eE][+-]?\d+)?)", s)
                    if m:
                        sigma = float(m.group(1))
                elif re.search(r"#\s*E\s*=", s):
                    m = re.search(r"#\s*E\s*=\s*([+-]?\d+(\.\d+)?([eE][+-]?\d+)?)", s)
                    if m:
                        K = float(m.group(1))
                elif "E_kin" in s:
                    m = re.search(r"E_kin\s*=\s*([+-]?\d+(\.\d+)?([eE][+-]?\d+)?)", s)
                    if m:
                        Ekin = float(m.group(1))
                continue

            # Riga spillout (può iniziare con '°' oppure altro simbolo simile)
            if "Spillout" in s and "tot" in s:
                m = re.search(r"Spillout\s*tot\s*=\s*([+-]?\d+(\.\d+)?([eE][+-]?\d+)?)", s)
                if m:
                    spill = float(m.group(1))
                continue

            # Righe numeriche: z n n_bg ...
            parts = s.split()
            if len(parts) < 3:
                continue
            try:
                z = float(parts[0])
                n = float(parts[1])
                nbg = float(parts[2])
            except ValueError:
                continue

            z_list.append(z)
            n_list.append(n)
            nbg_list.append(nbg)

    if Ekin is None:
        raise ValueError(f"Non ho trovato E_kin nell'header di {fname}")
    if sigma is None:
        raise ValueError(f"Non ho trovato sigma_target nell'header di {fname}")
    if K is None:
        raise ValueError(f"Non ho trovato E (=K) nell'header di {fname}")
    if spill is None:
        raise ValueError(f"Non ho trovato la riga 'Spillout tot = ...' in {fname}")

    z_arr = np.array(z_list, dtype=float)
    n_arr = np.array(n_list, dtype=float)
    nbg_arr = np.array(nbg_list, dtype=float)

    if z_arr.size == 0:
        raise ValueError(f"Nessun dato numerico letto da {fname}")

    # Punto più vicino a z=0
    i0 = int(np.argmin(np.abs(z_arr - 0.0)))
    n0 = n_arr[i0]
    nbg0 = nbg_arr[i0]

    return Nz, n0, nbg0, Ekin, spill, sigma, K


def add_inset(ax, sigma, K, x=0.55, y=0.80, fontsize=18):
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

    ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    ax.yaxis.offsetText.set_visible(False)

    add_inset(ax, sigma=sigma, K=K, x=0.55, y=0.80, fontsize=16)

    fig.tight_layout()
    fig.savefig(nome_pdf)
    plt.close(fig)


def main():
    files = sorted(Path(".").glob("N*.txt"))
    if not files:
        raise FileNotFoundError("Non trovo file N*.txt nella cartella corrente.")

    Nz_list, n0_list, nbg0_list, ekin_list, spill_list = [], [], [], [], []

    sigma_ref = None
    K_ref = None

    for fp in files:
        Nz, n0, nbg0, Ekin, spill, sigma, K = leggi_file_N(str(fp))

        Nz_list.append(Nz)
        n0_list.append(n0)
        nbg0_list.append(nbg0)
        ekin_list.append(Ekin)
        spill_list.append(spill)

        if sigma_ref is None:
            sigma_ref = sigma
        if K_ref is None:
            K_ref = K

    Nz_arr = np.array(Nz_list, dtype=int)
    n0_arr = np.array(n0_list, dtype=float)
    nbg0_arr = np.array(nbg0_list, dtype=float)
    ekin_arr = np.array(ekin_list, dtype=float)
    spill_arr = np.array(spill_list, dtype=float)

    # ordina per Nz crescente
    ordine = np.argsort(Nz_arr)
    Nz_arr = Nz_arr[ordine]
    n0_arr = n0_arr[ordine]
    nbg0_arr = nbg0_arr[ordine]
    ekin_arr = ekin_arr[ordine]
    spill_arr = spill_arr[ordine]

    # 1) dn(0)
    dn0_plot = (n0_arr - nbg0_arr) * 1e4
    fai_plot(
        Nz_arr, dn0_plot,
        xlabel=r"$N_z$",
        ylabel=r"$(n(0)-n_{\mathrm{bg}}(0))\;[10^{-4}\,a_0^{-3}]$",
        nome_pdf="dn0_vs_Nz.pdf",
        sigma=sigma_ref, K=K_ref
    )

    # 2) dEkin
    Eref = ekin_arr[-1]
    dE_plot = (ekin_arr - Eref) * 1e5
    fai_plot(
        Nz_arr, dE_plot,
        xlabel=r"$N_z$",
        ylabel=r"$10^{5}\,(E_{\mathrm{kin}}-E_{\mathrm{kin}}^{max})\;[\mathrm{Ha}/a_0^2]$",
        nome_pdf="dEkin_vs_Nz.pdf",
        sigma=sigma_ref, K=K_ref
    )

    # 3) Spillout (%)
    spill_pct = spill_arr * 100.0
    fai_plot(
        Nz_arr, spill_pct,
        xlabel=r"$N_z$",
        ylabel=r"$\mathrm{Spillout}\;[\%]$",
        nome_pdf="spillout_vs_Nz.pdf",
        sigma=sigma_ref, K=K_ref,
        ylim=None  
    )


if __name__ == "__main__":
    main()