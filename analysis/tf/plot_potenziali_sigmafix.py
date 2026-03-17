#!/usr/bin/env python3
"""
Plot dei potenziali (V_ext, V_C, V_xc, V_tot) per diversi K a sigma fissata (Thomas-Fermi).

Legge file specifici (sigma01_K0p0001.txt, sigma01_K0p005.txt).
Genera un PDF per ogni file: <stem>_potenziali.pdf
"""
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from pathlib import Path

# File target (cartella corrente)
FILES = ["sigma01_K0p0001.txt", "sigma01_K0p005.txt"]

# ============ Parsing nome file ============

def _p_to_float(s: str) -> float:
    """Converte stringhe tipo '0p0001' -> 0.0001"""
    return float(s.replace("p", "."))

def parse_sigma_K_from_filename(fname: str):
    """
    Atteso: sigma01_K0p0001.txt  oppure sigma0p1_K0p005.txt (se mai)
    - sigma: dopo 'sigma' fino a '_'
    - K: dopo 'K' fino a fine stem
    """
    stem = Path(fname).stem
    m = re.match(r"^sigma(?P<sigma>[^_]+)_K(?P<K>.+)$", stem, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"Nome file non riconosciuto: {fname}")

    s_raw = m.group("sigma")
    K_raw = m.group("K")

    # K: ha sempre p
    K = _p_to_float(K_raw)

    # sigma: può essere "01" (->0.1) oppure "0p1" (->0.1)
    if "p" in s_raw:
        sigma = _p_to_float(s_raw)
    else:
        digits = re.sub(r"\D", "", s_raw)
        if not digits:
            raise ValueError(f"Sigma non riconosciuta in: {fname}")
        n = int(digits)
        if len(digits) == 2:
            sigma = n / 10.0
        elif len(digits) == 3:
            sigma = n / 100.0
        else:
            sigma = float(n)

    return sigma, K

# ============ Lettura dati ============

def load_potentials(path: Path):
    z, vext, vh, vxc, vtot = [], [], [], [], []

    with path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split()
            # attese almeno 8 colonne: z n n_bg V_ext V_H Vxc Vtot n_new
            if len(parts) < 8:
                continue

            try:
                z.append(float(parts[0]))
                vext.append(float(parts[3]))  # col 4
                vh.append(float(parts[4]))    # col 5
                vxc.append(float(parts[5]))   # col 6
                vtot.append(float(parts[6]))  # col 7
            except ValueError:
                continue

    z = np.array(z)
    vext = np.array(vext)
    vh = np.array(vh)
    vxc = np.array(vxc)
    vtot = np.array(vtot)

    if z.size == 0:
        raise RuntimeError(f"Nessun dato letto da {path.name}")

    idx = np.argsort(z)
    return z[idx], vext[idx], vh[idx], vxc[idx], vtot[idx]

# ============ Box info ============

def add_info_box(ax, K, sigma, x=0.83, y=0.10, fontsize=13):
    txt = (
        rf"$K = {K:.6g}\ Ha/a_0$" "\n"
        rf"$\sigma = {sigma:.6g}\ a_0^{{-2}}$"
    )
    ax.text(
        x, y, txt,
        transform=ax.transAxes,
        va="top", ha="left",
        fontsize=fontsize,
        bbox=dict(
            boxstyle="round,pad=0.30",
            facecolor="white",
            edgecolor="black",
            alpha=0.85
        ),
    )

# ============ Panel label (a), (b) ============

def add_panel_label(ax, label, x=0.06, y=0.08, fontsize=14):
    """
    Scrive (a), (b), ... dentro l'axes in coordinate normalizzate (0..1).
    """
    ax.text(
        x, y, label,
        transform=ax.transAxes,
        ha="center", va="center",
        fontsize=fontsize,
        bbox=dict(
            boxstyle="round,pad=0.18",
            facecolor="white",
            edgecolor="black",
            linewidth=0.8
        ),
        zorder=10
    )

# ============ Plot ============

def plot_one(path: Path, legend_kwargs=None, inset_kwargs=None, panel_label=None, panel_kwargs=None):
    legend_kwargs = legend_kwargs or {}
    inset_kwargs  = inset_kwargs  or {}
    panel_kwargs  = panel_kwargs  or {}

    sigma, K = parse_sigma_K_from_filename(path.name)
    z, vext, vh, vxc, vtot = load_potentials(path)

    fig, ax = plt.subplots(figsize=(9, 5))

    ax.set_xlabel(r"$z\ [a_0]$", fontsize=20)
    ax.set_ylabel(r"Potenziale [Ha]", fontsize=20)
    ax.tick_params(axis="both", labelsize=20)
    ax.grid(True, alpha=0.3)

    # --- SOLO AGGIUNTA: label (a)/(b), senza toccare i grafici
    if panel_label is not None:
        add_panel_label(ax, panel_label, **panel_kwargs)

    ax.plot(z, vext, label=r"$V_{\mathrm{ext}}(z)$", linewidth=2.4, zorder=1)
    ax.plot(z, vh,   label=r"$V_C(z)$",             linewidth=2.4, zorder=1)

    ax.plot(z, vxc, label=r"$V_{\mathrm{xc}}(z)$", linewidth=2.6, zorder=3)

    l_vtot, = ax.plot(
        z, vtot,
        label=r"$V_{\mathrm{tot}}(z)$",
        linewidth=4.0,
        linestyle="--",
        zorder=5
    )
    l_vtot.set_path_effects([pe.Stroke(linewidth=3.6, foreground="black"), pe.Normal()])

    # --- Legenda: per-file
    ax.legend(frameon=False, fontsize=14, **legend_kwargs)

    # --- Inset: per-file
    add_info_box(ax, K, sigma, fontsize=15, **inset_kwargs)

    fig.tight_layout()
    out_pdf = path.with_name(f"{path.stem}_potenziali.pdf")
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"✓ Salvato: {out_pdf}")

def main():
    missing = [fn for fn in FILES if not Path(fn).exists()]
    if missing:
        print("⚠ File mancanti nella cartella corrente:")
        for fn in missing:
            print("  -", fn)
        return

    # QUI decidi singolarmente per ogni file dove mettere legenda, inset e (a)/(b)
    PLOT_STYLE = {
        "sigma01_K0p0001.txt": {
            "legend": dict(loc="lower left"),
            "inset":  dict(x=0.4, y=0.5),
            "panel_label": "(a)",
            "panel": dict(x=-0.09, y=-0.13, fontsize=18),
        },
        "sigma01_K0p005.txt": {
            "legend": dict(loc="lower right"),
            "inset":  dict(x=0.4, y=0.5),
            "panel_label": "(b)",
            "panel": dict(x=-0.09, y=-0.13, fontsize=18),
        },
    }

    # default se un file non è nella mappa
    default_legend = dict(loc="best")
    default_inset  = dict(x=0.83, y=0.10)
    default_panel  = dict(x=0.06, y=0.08, fontsize=14)

    for fn in FILES:
        p = Path(fn)
        try:
            st = PLOT_STYLE.get(fn, {})
            plot_one(
                p,
                legend_kwargs=st.get("legend", default_legend),
                inset_kwargs=st.get("inset", default_inset),
                panel_label=st.get("panel_label", None),
                panel_kwargs=st.get("panel", default_panel),
            )
        except Exception as e:
            print(f"⚠ Errore su {p.name}: {e}")

if __name__ == "__main__":
    main()