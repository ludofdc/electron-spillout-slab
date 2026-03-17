#!/usr/bin/env python3
"""
Plot dei potenziali (V_ext, V_C, V_xc, V_tot) per diversi sigma a K fissato (Thomas-Fermi).

Legge file tipo K0p0001_sigma*.txt nella cartella corrente.
Genera un PDF per ogni file: <stem>_potenziali.pdf
"""
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from pathlib import Path

# Pattern file (cartella corrente)
GLOB_PATTERN = "K0p0001_sigma*.txt"

# ============================================================
# STILE / PARAMETRI (una volta per tutti i plot)
# ============================================================

LABEL_FS  = 20
TICK_FS   = 18
LEGEND_FS = 14
INFO_FS   = 15
PANEL_FS  = 18

# Dove mettere box info (coordinate assi 0..1)
INFO_X, INFO_Y = 0.50, 0.08

# Dove mettere pannello (a)/(b) (coordinate assi 0..1)
PANEL_X, PANEL_Y = -0.1, -0.1

# Dove mettere legenda (coordinate manuali)
DEFAULT_LEGEND = dict(loc="lower left")

# ============================================================
# FRECCE z* — modifica qui per posizionarle come vuoi
# ============================================================
# Ogni freccia è: (punta_z, punta_V, coda_z, coda_V)
#   punta = dove tocca la curva
#   coda  = da dove parte la freccia
#
# Per spostarle: cambia i numeri.
# Per ingrandirle: aumenta HEAD_W, HEAD_L, ARROW_LW.
# Per cambiar colore: cambia ARROW_COLOR.

ARROW_COLOR  = "tab:orange"
ARROW_LW     = 4.0
HEAD_W       = 0.4
HEAD_L       = 0.3

ARROWS = {
    "K0p0001_sigma05.txt": [
        # (punta_z, punta_V, coda_z, coda_V)
        (-11.6, -0.01,  -13.0, -0.15),   # freccia sinistra
        ( 11.6, -0.01,   13.0, -0.15),   # freccia destra
    ],
}

def add_arrows(ax, filename):
    """Disegna le frecce definite in ARROWS per il file dato."""
    for (pz, pv, cz, cv) in ARROWS.get(filename, []):
        ax.annotate("",
            xy=(pz, pv),        # punta
            xytext=(cz, cv),    # coda
            arrowprops=dict(
                arrowstyle=f"->,head_width={HEAD_W},head_length={HEAD_L}",
                lw=ARROW_LW,
                color=ARROW_COLOR,
            ),
            zorder=10,
        )

# ============================================================
# Parsing nome file
# ============================================================

def _p_to_float(s: str) -> float:
    return float(s.replace("p", "."))

def parse_K_sigma_from_filename(fname: str):
    stem = Path(fname).stem
    m = re.match(r"^K(?P<K>[^_]+)_sigma(?P<sigma>.+)$", stem)
    if not m:
        raise ValueError(f"Nome file non riconosciuto: {fname}")

    K = _p_to_float(m.group("K"))
    s_raw = m.group("sigma")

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

    return K, sigma

# ============================================================
# Lettura dati
# ============================================================

def load_potentials(path: Path):
    z, vext, vh, vxc, vtot = [], [], [], [], []

    with path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 8:
                continue
            try:
                z.append(float(parts[0]))
                vext.append(float(parts[3]))
                vh.append(float(parts[4]))
                vxc.append(float(parts[5]))
                vtot.append(float(parts[6]))
            except ValueError:
                continue

    z    = np.array(z)
    vext = np.array(vext)
    vh   = np.array(vh)
    vxc  = np.array(vxc)
    vtot = np.array(vtot)

    if z.size == 0:
        raise RuntimeError(f"Nessun dato letto da {path.name}")

    idx = np.argsort(z)
    return z[idx], vext[idx], vh[idx], vxc[idx], vtot[idx]

# ============================================================
# Annotazioni
# ============================================================

def add_info_box(ax, K, sigma, x=INFO_X, y=INFO_Y, fs=INFO_FS):
    txt = (
        rf"$K = {K:.6g}\,\mathrm{{Ha}}/a_0$" "\n"
        rf"$\sigma = {sigma:.6g}\,a_0^{{-2}}$"
    )
    ax.text(x, y, txt, transform=ax.transAxes, va="bottom", ha="center",
            fontsize=fs,
            bbox=dict(boxstyle="round,pad=0.30", facecolor="white",
                      edgecolor="black", alpha=0.85),
            zorder=10)

def add_panel_label(ax, panel="(a)", x=PANEL_X, y=PANEL_Y, fs=PANEL_FS):
    ax.text(x, y, panel, transform=ax.transAxes, ha="left", va="top",
            fontsize=fs,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                      edgecolor="black", alpha=0.85),
            zorder=10)

# ============================================================
# Plot
# ============================================================

def plot_one(path: Path, panel="(a)", legend_kwargs=None, info_kwargs=None, panel_kwargs=None):
    legend_kwargs = legend_kwargs or {}
    info_kwargs   = info_kwargs or {}
    panel_kwargs  = panel_kwargs or {}

    K, sigma = parse_K_sigma_from_filename(path.name)
    z, vext, vh, vxc, vtot = load_potentials(path)

    fig, ax = plt.subplots(figsize=(9, 5))

    ax.set_xlabel(r"$z\ [a_0]$", fontsize=LABEL_FS)
    ax.set_ylabel(r"Potenziale [Ha]", fontsize=LABEL_FS)
    ax.tick_params(axis="both", labelsize=TICK_FS)
    ax.grid(True, alpha=0.3)

    ax.plot(z, vext, label=r"$V_{\mathrm{ext}}(z)$", linewidth=2.4, zorder=1)
    ax.plot(z, vh,   label=r"$V_C(z)$",             linewidth=2.4, zorder=1)
    ax.plot(z, vxc,  label=r"$V_{\mathrm{xc}}(z)$", linewidth=2.4, zorder=3)

    l_vtot, = ax.plot(z, vtot, label=r"$V_{\mathrm{tot}}(z)$",
                      linewidth=4.0, linestyle="--", zorder=5)
    l_vtot.set_path_effects([pe.Stroke(linewidth=3.6, foreground="black"), pe.Normal()])

    # Frecce z*
    add_arrows(ax, path.name)

    ax.legend(frameon=False, fontsize=LEGEND_FS, **legend_kwargs)
    add_info_box(ax, K, sigma, fs=INFO_FS, **info_kwargs)
    add_panel_label(ax, panel=panel, fs=PANEL_FS, **panel_kwargs)

    fig.tight_layout()
    out_pdf = path.with_name(f"{path.stem}_potenziali.pdf")
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"✓ Salvato: {out_pdf}")

# ============================================================
# MAIN
# ============================================================

def main():
    files = sorted(Path(".").glob(GLOB_PATTERN))
    if not files:
        print(f"⚠ Nessun file trovato con pattern: {GLOB_PATTERN}")
        return

    parsed = []
    for p in files:
        try:
            K, sigma = parse_K_sigma_from_filename(p.name)
            parsed.append((sigma, p))
        except Exception as e:
            print(f"⚠ Skip {p.name}: {e}")
    parsed.sort(key=lambda t: t[0])
    files_sorted = [p for _, p in parsed]

    letters = "abcdefghijklmnopqrstuvwxyz"

    PLOT_STYLE = {}

    for i, p in enumerate(files_sorted):
        panel = f"({letters[i]})" if i < len(letters) else f"({i+1})"

        st = PLOT_STYLE.get(p.name, {})
        legend_kwargs = st.get("legend", DEFAULT_LEGEND)
        info_kwargs   = st.get("info",   {})
        panel_kwargs  = st.get("panel",  {})

        try:
            plot_one(p, panel=panel, legend_kwargs=legend_kwargs,
                     info_kwargs=info_kwargs, panel_kwargs=panel_kwargs)
        except Exception as e:
            print(f"⚠ Errore su {p.name}: {e}")

if __name__ == "__main__":
    main()