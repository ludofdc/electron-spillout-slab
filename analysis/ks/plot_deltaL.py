#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def load_data(path: Path):
    """
    Atteso formato (con eventuali righe commentate #):
    delta_L  spillout_tot%  spillout_L%  spillout_R%
    """
    data = np.loadtxt(path, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)
    if data.shape[1] < 4:
        raise ValueError(f"Mi aspettavo >=4 colonne, trovate {data.shape[1]}.")
    dL = data[:, 0]
    tot = data[:, 1]
    left = data[:, 2]
    right = data[:, 3]
    return dL, tot, left, right


def add_text_box(ax, text, xy=(0.50, 0.15), fontsize=18):
    """
    Text box in coordinate assi (0..1).
    """
    ax.text(
        xy[0], xy[1], text,
        transform=ax.transAxes,
        ha="center", va="center",
        fontsize=fontsize,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="black", linewidth=1.2, alpha=0.85),
        zorder=50
    )


def main():
    ap = argparse.ArgumentParser(description="Plot spillout vs ΔL dal file sweep_deltaL_spillout.txt")
    ap.add_argument("--file", default="sweep_deltaL_spillout.txt", help="File di input (default: sweep_deltaL_spillout.txt)")
    ap.add_argument("--out", default="spillout_vs_deltaL.pdf", help="Output PDF/PNG (default: spillout_vs_deltaL.pdf)")
    ap.add_argument("--sigma", type=float, default=0.1, help="Valore sigma da mostrare nel box (default: 0.1)")
    ap.add_argument("--K", type=float, default=0.0001, help="Valore K da mostrare nel box (default: 0.0001)")
    args = ap.parse_args()

    path = Path(args.file)
    if not path.exists():
        raise SystemExit(f"File non trovato: {path.resolve()}")

    dL, tot, left, right = load_data(path)

    # Stile generale (simile allo screenshot)
    plt.rcParams.update({
        "font.size": 14,
        "axes.labelsize": 26,
        "xtick.labelsize": 18,
        "ytick.labelsize": 18,
        "legend.fontsize": 18,
        "axes.linewidth": 1.2,
    })

    fig, ax = plt.subplots(figsize=(10.5, 7.2))

    # Curve (linea + marker pieno)
    ax.plot(dL, tot, "-o", color="black", linewidth=3.0, markersize=10, label="spillout total")
    ax.plot(dL, left, "-s", color="tab:red", linewidth=2.5, markersize=9, label="spillout left")
    ax.plot(dL, right, "-v", color="green", linewidth=2.5, markersize=9, label="spillout right")

    ax.set_xlabel(r"$\Delta L\ [a_0]$")
    ax.set_ylabel(r"Spillout (%)")

    # Griglia leggera
    ax.grid(True, alpha=0.25)

    # Limiti: lasciare automatici ma con un piccolo margine
    ax.set_xlim(np.min(dL) - 0.5, np.max(dL) + 0.5)
    y_max = float(np.max(tot))
    ax.set_ylim(0.0, y_max * 1.08)

    # Legenda in basso a destra con box
    leg = ax.legend(loc="lower right", framealpha=0.9)
    leg.get_frame().set_linewidth(1.0)

    # Due box centrali in basso (posizioni tarate “a occhio” come nello screenshot)
    add_text_box(ax, rf"$\sigma = {args.sigma:g}\ [a_0^{{-2}}]$", xy=(0.48, 0.155), fontsize=18)
    add_text_box(ax, rf"$K = {args.K:g}\ [\mathrm{{Ha}}/a_0]$", xy=(0.48, 0.07), fontsize=18)

    fig.tight_layout()
    fig.savefig(args.out, bbox_inches="tight")
    print(f"Salvato: {args.out}")


if __name__ == "__main__":
    main()
