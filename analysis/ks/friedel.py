#!/usr/bin/env python3
"""
Plot di n(z) per sigma variabile con sovrapposizione della lunghezza d'onda
di Friedel (lambda_F = pi / k_F). Supporta override manuali per le posizioni
delle barre.

Uso:
  python3 friedel.py                        # glob automatico sigma*_K*.txt
  python3 friedel.py file1.txt file2.txt    # file espliciti
  python3 friedel.py --friedel              # mostra barre lambda_F
"""
import re
import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def token_to_float(tok: str) -> float:
    tok = tok.strip()
    if tok.startswith("m"):
        tok = "-" + tok[1:]
    tok = tok.replace("p", ".")
    return float(tok)


def parse_from_stem(stem: str, key: str):
    m = re.search(rf"{key}(m?\d+(?:p\d+)?)", stem, flags=re.IGNORECASE)
    if not m:
        return None
    return token_to_float(m.group(1))


def load_zn(path: Path):
    data = np.loadtxt(path, comments="#", usecols=(0, 1))
    return data[:, 0], data[:, 1]


def longest_true_segment(mask: np.ndarray):
    if mask.size == 0 or not np.any(mask):
        return None
    idx = np.where(mask)[0]
    breaks = np.where(np.diff(idx) > 1)[0]
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]]
    lengths = ends - starts
    k = int(np.argmax(lengths))
    return int(starts[k]), int(ends[k])


def estimate_plateau(z: np.ndarray, n: np.ndarray, thr_frac: float = 0.85):
    nmax = float(np.max(n))
    if nmax <= 0:
        return None
    mask = n > (thr_frac * nmax)
    seg = longest_true_segment(mask)
    if seg is None:
        return None
    i0, i1 = seg
    n0 = float(np.median(n[i0:i1 + 1]))
    return n0, float(z[i0]), float(z[i1]), i0, i1


def moving_average(y: np.ndarray, win: int):
    win = int(win)
    if win < 3:
        return y.copy()
    if win % 2 == 0:
        win += 1
    kernel = np.ones(win) / win
    return np.convolve(y, kernel, mode="same")


def local_maxima_indices(y: np.ndarray):
    if y.size < 3:
        return np.array([], dtype=int)
    return np.where((y[1:-1] > y[:-2]) & (y[1:-1] > y[2:]))[0] + 1


def pick_pair_consecutive_closest(z, idx, target_dist):
    if idx.size < 2:
        return None
    dz = z[idx[1:]] - z[idx[:-1]]
    k = int(np.argmin(np.abs(dz - target_dist)))
    return int(idx[k]), int(idx[k + 1])


def main():
    ap = argparse.ArgumentParser(
        description="Plot n(z) per sigma variabile + barretta λ_F (Friedel) con override manuali."
    )
    ap.add_argument("files", nargs="*", help="File (sigma*_K*.txt). Se vuoto, glob sigma*_K*.txt.")
    ap.add_argument("--out", default="friedel.pdf")
    ap.add_argument("--title", default=r"$n(z)$ per $\sigma$ variabile")
    ap.add_argument("--xlim", nargs=2, type=float, default=None)
    ap.add_argument("--ylim", nargs=2, type=float, default=None)
    ap.add_argument("--inset-label", default="K")

    # Friedel
    ap.add_argument("--friedel", action="store_true", help="Disegna barretta λ_F per ogni curva.")
    ap.add_argument("--friedel-debug", action="store_true", help="Stampa diagnostica (plateau, picchi, λF).")
    ap.add_argument("--plateau-thr", type=float, default=0.85, help="Plateau: n > thr*max(n).")
    ap.add_argument("--plateau-margin", type=float, default=0.20, help="Escludi bordi del plateau (frazione larghezza).")
    ap.add_argument("--smooth-win", type=int, default=31, help="Finestra moving-average per isolare oscillazioni.")
    ap.add_argument("--bar-offset", type=float, default=0.03, help="Offset verticale barretta in frazione di max(n) GLOBALE.")
    ap.add_argument("--bar-tick", type=float, default=0.015, help="Altezza tacche in frazione di max(n) GLOBALE.")
    ap.add_argument("--bar-label", action="store_true", default=True,
                help="Scrive λ_F vicino alla barretta (default: ON).")

    # Manual overrides
    ap.add_argument(
        "--bar-center",
        nargs=2,
        action="append",
        metavar=("SIGMA", "ZC"),
        help="Override centro barretta per una sigma: es. --bar-center 0.1 -1.2 (ripetibile).",
    )
    ap.add_argument(
        "--bar-y",
        nargs=2,
        action="append",
        metavar=("SIGMA", "Y"),
        help="Override quota y della barretta per una sigma: es. --bar-y 0.1 0.006 (ripetibile).",
    )
    ap.add_argument(
        "--bar-force-center",
        action="store_true",
        help="Se presente, quando --bar-center è dato ignora i massimi trovati e centra SEMPRE a mano.",
    )

    args = ap.parse_args()

    # Manual maps
    manual_centers = {}
    if args.bar_center:
        for s, zc in args.bar_center:
            manual_centers[float(s)] = float(zc)

    manual_y = {}
    if args.bar_y:
        for s, yy in args.bar_y:
            manual_y[float(s)] = float(yy)

    # Files
    if args.files:
        paths = [Path(f) for f in args.files]
    else:
        paths = sorted(Path(".").glob("sigma*_K*.txt"))
    if not paths:
        raise SystemExit("Nessun file trovato (sigma*_K*.txt).")

    curves = []
    for p in paths:
        sigma = parse_from_stem(p.stem, "sigma")
        kfield = parse_from_stem(p.stem, "K")
        z, n = load_zn(p)
        curves.append({"sigma": sigma, "K": kfield, "path": p, "z": z, "n": n})
    curves.sort(key=lambda c: (float("inf") if c["sigma"] is None else c["sigma"]))

    field_val = next((c["K"] for c in curves if c["K"] is not None), None)

    # Global scale for consistent bar aesthetics
    nmax_global = max(float(np.max(c["n"])) for c in curves)

    # Plot
    plt.rcParams.update({"font.size": 12})
    fig, ax = plt.subplots(figsize=(10, 6))

    for c in curves:
        z = c["z"]
        n = c["n"]

        label = c["path"].stem
        if c["sigma"] is not None:
            label = rf"$\sigma={c['sigma']:g}\;a_0^{{-2}}$"

        (line,) = ax.plot(z, n, linewidth=3.0, label=label)
        col = line.get_color()

        est = estimate_plateau(z, n, thr_frac=args.plateau_thr)
        if est is None:
            if args.friedel_debug:
                print(f"[{c['path'].name}] plateau NON trovato")
            continue

        n0, zL, zR, i0, i1 = est
        kF = (3.0 * np.pi**2 * n0) ** (1.0 / 3.0)
        lamF = np.pi / kF

        # plateau interno (escludi bordi)
        width = zR - zL
        innerL = zL + args.plateau_margin * width
        innerR = zR - args.plateau_margin * width
        mask_inner = (z >= innerL) & (z <= innerR)
        idx_inner = np.where(mask_inner)[0]
        if idx_inner.size < 10:
            if args.friedel_debug:
                print(f"[{c['path'].name}] plateau interno troppo corto")
            continue

        # oscillazioni dal residuo
        n_s = moving_average(n, args.smooth_win)
        resid = n - n_s

        max_idx = local_maxima_indices(resid)
        max_idx = max_idx[np.isin(max_idx, idx_inner)]

        if args.friedel_debug:
            print(
                f"[{c['path'].name}] n0={n0:.6g}  kF={kF:.4f}  λF={lamF:.3f} a0  peaks={max_idx.size}"
            )

        sig = c["sigma"]
        sig_key = None if sig is None else float(sig)

        pair = pick_pair_consecutive_closest(z, max_idx, lamF)

        # Decide x1,x2:
        # - se bar-center è fornito e (bar-force-center=True) -> usa sempre centro manuale
        # - altrimenti usa i massimi se trovati
        # - se non trovati -> fallback teorico centrato nel plateau (o nel centro manuale se dato)
        use_manual_center = (sig_key is not None and sig_key in manual_centers)

        if use_manual_center and args.bar_force_center:
            x_center = manual_centers[sig_key]
            x1 = x_center - 0.5 * lamF
            x2 = x_center + 0.5 * lamF
            # quota di base: vicino al plateau
            n_plateau = float(np.median(n[idx_inner]))
            y_base = n_plateau
        else:
            if pair is None:
                # fallback teorico: centro plateau (o override manuale se presente)
                x_center = 0.5 * (innerL + innerR)
                if use_manual_center:
                    x_center = manual_centers[sig_key]
                x1 = x_center - 0.5 * lamF
                x2 = x_center + 0.5 * lamF
                n_plateau = float(np.median(n[idx_inner]))
                y_base = n_plateau
            else:
                # usa i massimi per stimare il centro, ma impone la lunghezza teorica λF
                i, j = pair
                x_center = 0.5 * (float(z[i]) + float(z[j]))
                x1 = x_center - 0.5 * lamF
                x2 = x_center + 0.5 * lamF
                y_base = max(float(n[i]), float(n[j]))

        # Aesthetics CONSISTENTI: scalate con nmax_global
        nmax = nmax_global
        y_bar = y_base + args.bar_offset * nmax
        tick = args.bar_tick * nmax

        # Override manuale quota y (se fornito)
        if sig_key is not None and sig_key in manual_y:
            y_bar = manual_y[sig_key]

        ax.hlines(y_bar, x1, x2, linewidth=4.0, color=col)
        ax.vlines([x1, x2], y_bar - tick, y_bar + tick, linewidth=3.0, color=col)

        if args.bar_label:
            ax.text(
                0.5 * (x1 + x2),
                y_bar + 1.2 * tick,
                rf"$\lambda_F \approx {lamF:.2f}\,a_0$",
                ha="center",
                va="bottom",
                fontsize=15,
                color=col,
            )

    ax.set_xlabel(r"$z\ [a_0]$", fontsize=18)
    ax.set_ylabel(r"$n(z)\ [a_0^{-3}]$", fontsize=18)
    ax.set_xlim(-18, 18)
    ax.tick_params(axis="both", labelsize=16)
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=True, fontsize=14)

    if args.xlim:
        ax.set_xlim(args.xlim)
    if args.ylim:
        ax.set_ylim(args.ylim)

    if field_val is not None:
        ax_in = ax.inset_axes([0.01, 0.80, 0.22, 0.16])
        ax_in.axis("off")
        txt = rf"{args.inset_label} = {field_val:g} Ha/$a_0$"
        ax_in.text(
            0.5,
            0.5,
            txt,
            ha="center",
            va="center",
            fontsize=15,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="black", linewidth=0.8),
        )

    fig.tight_layout()
    fig.savefig(args.out, bbox_inches="tight")
    print(f"Salvato: {args.out}")


if __name__ == "__main__":
    main()
