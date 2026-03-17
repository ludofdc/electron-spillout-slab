#!/usr/bin/env python3
"""
Genera 3 PDF da uno sweep su sigma:
- energy components vs sigma
- mu vs sigma
- spillout vs sigma

Se NON passi l'input, lo script cerca automaticamente l'unico file .txt/.dat nella cartella corrente.

Colonne attese:
1:sigma  2:E_kin  3:E_coul  4:E_ext  5:E_xc  6:E_tot
7:spillout_tot  8:spill_left  9:spill_right  10:mu  11:iter  12:lambda_final

Uso:
  python3 plot_vs_sigma.py
  python3 plot_vs_sigma.py sweep_sigma_results.txt
  python3 plot_vs_sigma.py --outdir plots
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def read_header_value(path: Path, key: str) -> float | None:
    pat = re.compile(rf"{re.escape(key)}\s*=\s*([+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)")
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.lstrip().startswith("#"):
                break
            m = pat.search(line)
            if m:
                try:
                    return float(m.group(1))
                except ValueError:
                    return None
    return None


def auto_pick_input(cwd: Path) -> Path:
    """
    Sceglie automaticamente l'input:
    - se c'è un solo .txt/.dat nella cartella: prende quello
    - altrimenti prova a prendere quello che contiene 'sigma' nel nome se è unico
    - altrimenti errore guidato
    """
    candidates = sorted(
        [p for p in cwd.iterdir() if p.is_file() and p.suffix.lower() in {".txt", ".dat"}]
    )
    if not candidates:
        raise FileNotFoundError("Nessun file .txt/.dat trovato nella cartella corrente.")

    if len(candidates) == 1:
        return candidates[0]

    sigma_like = [p for p in candidates if "sigma" in p.stem.lower()]
    if len(sigma_like) == 1:
        return sigma_like[0]

    names = "\n".join(f"  - {p.name}" for p in candidates[:50])
    raise RuntimeError(
        "Trovati più file .txt/.dat e non so quale scegliere.\n"
        "Passa il nome file esplicitamente, es:\n"
        "  python3 plot_vs_sigma.py <file>\n\n"
        f"Candidati:\n{names}"
        + ("\n  ..." if len(candidates) > 50 else "")
    )


def k_box_text(inp: Path) -> str:
    # Nel file hai "# E_field = 0.01 a.u." ma lo vuoi visualizzare come K nello stesso formato
    E_field = read_header_value(inp, "E_field")
    if E_field is None:
        E_field = read_header_value(inp, "K")
    if E_field is None:
        return r"$K = 0.01\,E_{Ha}/a_0$"
    return rf"$K = {E_field:g}\,Ha/a_0$"


def plot_energy(sigma, E_kin, E_coul, E_ext, E_xc, E_tot, box_text: str, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(16, 9))

    ax.plot(sigma, E_tot, color="black", lw=6.0, label=r"$E_{\mathrm{tot}}$")
    ax.plot(sigma, E_kin, color="blue", lw=5.0, ls="--", label=r"$E_{\mathrm{kin}}$")
    ax.plot(sigma, E_coul, color="red", lw=5.0, ls="-.", label=r"$E_{\mathrm{C}}$")
    ax.plot(sigma, E_ext, color="green", lw=5.0, ls=":", label=r"$E_{\mathrm{ext}}$")
    ax.plot(sigma, E_xc,  color="purple", lw=5.0, ls="-.", label=r"$E_{\mathrm{xc}}$")

    ax.set_xlabel(r"$\sigma\ [a_0^{-2}]$", fontsize=30)
    ax.set_ylabel("Energia [$\mathrm{Ha}/a_0^2$]", fontsize=30)

    ax.grid(True, alpha=0.35)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.3, 0.8)

    ax.tick_params(axis="both", labelsize=24)
    ax.legend(loc="upper left", fontsize=24, frameon=True)

    ax.text(
        0.5, 0.92, box_text,
        transform=ax.transAxes,
        ha="center", va="center",
        fontsize=24,
        bbox=dict(boxstyle="square,pad=0.4", facecolor="white", edgecolor="black", linewidth=1.5),
    )

    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)

def plot_spillout(sigma, spill_tot, spill_L, spill_R, box_text: str, out: Path) -> None:

    st = 100.0 * spill_tot
    sl = 100.0 * spill_L
    sr = 100.0 * spill_R

    fig, ax = plt.subplots(figsize=(16, 9))

    ax.plot(sigma, st, color="black", lw=7.0, label="Spillout totale")
    ax.plot(sigma, sl, color="red", lw=6.0, ls="--", label="Spillout sinistro")
    ax.plot(sigma, sr, color="green", lw=5.0, ls="--", label="Spillout destro")

    ax.set_xlabel(r"$\sigma\ [a_0^{-2}]$", fontsize=40)
    ax.set_ylabel("Spillout fraction (%)", fontsize=40)

    ax.grid(True, alpha=0.35)
    ax.set_xlim(0.0, 1.0)

    # Metto un piccolo margine sotto 0 così la linea a 0 non è “incollata” allo spine
    ax.set_ylim(-0.05, 4.0)

    ax.tick_params(axis="both", labelsize=36)
    ax.legend(loc="lower right", fontsize=36, frameon=True)

    ax.text(
        0.16, 0.90, box_text,
        transform=ax.transAxes,
        ha="center", va="center",
        fontsize=28,
        bbox=dict(boxstyle="square,pad=0.4", facecolor="white", edgecolor="black", linewidth=1.5),
    )

    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=None,
        help="File di output dello sweep su sigma (opzionale: auto-detect se manca)",
    )
    ap.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Cartella output (default: cartella corrente)",
    )
    args = ap.parse_args()

    inp = args.input if args.input is not None else auto_pick_input(Path.cwd())
    if not inp.exists():
        raise FileNotFoundError(f"File non trovato: {inp}")

    outdir = args.outdir if args.outdir is not None else Path.cwd()
    outdir.mkdir(parents=True, exist_ok=True)

    data = np.loadtxt(inp, comments="#")
    if data.ndim == 1:
        data = data.reshape(1, -1)

    if data.shape[1] < 10:
        raise ValueError(f"Mi aspettavo almeno 10 colonne (fino a mu incluso), trovate {data.shape[1]}.")

    sigma = data[:, 0]
    E_kin = data[:, 1]
    E_coul = data[:, 2]
    E_ext = data[:, 3]
    E_xc = data[:, 4]
    E_tot = data[:, 5]
    spill_tot = data[:, 6]
    spill_L = data[:, 7]
    spill_R = data[:, 8]
    mu = data[:, 9]

    box_text = k_box_text(inp)
    base = inp.stem

    out_energy = outdir / f"{base}_energy_vs_sigma.pdf"
    out_spill = outdir / f"{base}_spillout_vs_sigma.pdf"

    plot_energy(sigma, E_kin, E_coul, E_ext, E_xc, E_tot, box_text, out_energy)
    plot_spillout(sigma, spill_tot, spill_L, spill_R, box_text, out_spill)

    print("Input:", inp.name)
    print("Creati:")
    print(" ", out_energy.name)
    print(" ", out_spill.name)


if __name__ == "__main__":
    main()
