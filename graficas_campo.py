"""
graficas_campo.py -- F9: tiempo de escape frente al campo a T baja
                     (cambio del nucleo critico)

Lee los CSV que escribe `estudio_campo` en Resultados/
    campo_nfold_L<L>_T<T>_K<K>.csv   (n-fold way)
    campo_L<L>_T<T>_K<K>.csv         (MC estandar)
y hace una figura por CSV en Resultados/figuras/campo_<...>.png

Fisica (regimen de una gota, SD): <tau> ~ A exp(Gamma(H)/T), con
    Gamma(H) = 8 J lc - 2|H| (lc^2 - lc + 1),   lc = ceil(2J/|H|)
lc es el lado del nucleo critico. Cambia en |H| = 2J/n (2, 1, 2/3, ...),
y en cada cambio la pendiente dGamma/d|H| = -2 (lc^2 - lc + 1) salta:
    lc = 1: -2    lc = 2: -6    lc = 3: -14    lc = 4: -26
  Panel de arriba: T ln<tau> frente a |H|  (~ Gamma(H) + T ln A)
  Panel de abajo:  pendiente local T dln<tau>/d|H| entre puntos
                   consecutivos, frente al escalon teorico.

Uso:   python graficas_campo.py
       (desde la carpeta donde esta Resultados/)
"""

import glob
import math
import os
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CARPETA = "Resultados"
SALIDA = os.path.join(CARPETA, "figuras")
J = 1.0
SD_MIN = 0.8            # Dtau/<tau> > SD_MIN -> regimen de una gota (SD)

AZUL = "#257de0"
GRIS = "#555555"
SOMBRA = "#f2f2f2"

plt.rcParams.update({
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#e6e6e6",
    "grid.linewidth": 0.8,
    "lines.linewidth": 2,
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})


def lado_critico(h):
    """lc = ceil(2J/|H|). Se resta un poco para que |H| = 2J/n exacto de lc = n."""
    return np.ceil(2 * J / np.abs(h) - 1e-9).astype(int)


def barrera(h):
    """Gamma(H) en el regimen de una gota."""
    lc = lado_critico(h)
    return 8 * J * lc - 2 * np.abs(h) * (lc**2 - lc + 1)


def pendiente_teorica(h):
    """dGamma/d|H| = -2 (lc^2 - lc + 1)."""
    lc = lado_critico(h)
    return -2 * (lc**2 - lc + 1)


def zonas_nucleo(ax, hmin, hmax, rotulos=True):
    """Zonas con el mismo nucleo critico: lc = n para 2J/n <= |H| < 2J/(n-1)
    (lc = 1 para |H| >= 2J). Linea vertical en cada cambio, zonas
    alternas sombreadas y rotulo lc = n encima de cada zona."""
    n = 1
    while True:
        izq = 2 * J / n                                   # borde izquierdo
        der = 2 * J / (n - 1) if n > 1 else np.inf        # borde derecho
        if der <= hmin:
            break
        a, b = max(izq, hmin), min(der, hmax)
        if a < b:
            if hmin < izq < hmax:
                ax.axvline(izq, color=GRIS, lw=0.8, ls=":", zorder=0)
            if n % 2 == 0:
                ax.axvspan(a, b, color=SOMBRA, zorder=0, lw=0)
            if rotulos and b - a > 0.05 * (hmax - hmin):
                ax.text((a + b) / 2, 1.01, fr"$\ell_c = {n}$",
                        transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=10, color=GRIS)
        n += 1


def figura_campo(f):
    datos = re.search(r"campo_(nfold_)?L(\d+)_T\s*([\d.]+)_K(\d+)", f)
    metodo = "n-fold way" if datos.group(1) else "MC estándar"
    L, T, K = int(datos.group(2)), float(datos.group(3)), int(datos.group(4))

    d = pd.read_csv(f, sep=";", decimal=",", skipinitialspace=True)
    d.columns = ["H", "tau", "err", "dtau", "dtau_tau", "cpu", "cpu_esc"]
    d = d.apply(pd.to_numeric, errors="coerce").dropna()
    d["h"] = d["H"].abs()
    d = d.sort_values("h").reset_index(drop=True)

    y = T * np.log(d["tau"])                  # T ln<tau>
    ey = T * d["err"] / d["tau"]              # su error
    sd = d["dtau_tau"] > SD_MIN               # puntos en regimen de una gota

    if sd.sum() == 0:
        print(f"{os.path.basename(f)}: ningun campo en regimen de una gota "
              f"(Dtau/<tau> > {SD_MIN}); baja T. No se hace figura.")
        return

    # Constante T ln A: media ponderada de (T ln<tau> - Gamma) en los puntos SD
    w = 1 / ey[sd] ** 2
    cte = np.sum(w * (y[sd] - barrera(d["h"][sd]))) / np.sum(w)

    hmin, hmax = d["h"].min() - 0.05, d["h"].max() + 0.05
    fig, (ax, axp) = plt.subplots(2, 1, figsize=(7, 7), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 2], hspace=0.12))

    # --- Panel de arriba: T ln<tau> frente a |H| ---
    zonas_nucleo(ax, hmin, hmax)
    hh = np.linspace(hmin, hmax, 800)
    ax.plot(hh, barrera(hh) + cte, color=GRIS, lw=1.2, ls="--", zorder=1,
            label=fr"$\Gamma(H) + T\ln A$  ($T\ln A$ = {cte:.2f})")
    ax.errorbar(d["h"][sd], y[sd], yerr=ey[sd], ls="none", marker="o", ms=6,
                color=AZUL, capsize=0, label=fr"{metodo}, SD ($\Delta\tau/\langle\tau\rangle > {SD_MIN}$)")
    if (~sd).any():
        ax.errorbar(d["h"][~sd], y[~sd], yerr=ey[~sd], ls="none", marker="o", ms=6,
                    mfc="none", mew=1.5, color=AZUL, capsize=0,
                    label="fuera de SD (no se usan en el ajuste)")
    ax.set_xlim(hmin, hmax)
    ax.set_ylabel(r"$T\,\ln\langle\tau\rangle$")
    ax.set_title(f"Tiempo de escape frente al campo, L = {L}, T = {T:g}, K = {K}", pad=22)
    ax.legend(loc="upper right", frameon=True, facecolor="white",
              edgecolor="#cccccc", framealpha=1, fontsize=10)

    # --- Panel de abajo: pendiente local entre puntos consecutivos ---
    zonas_nucleo(axp, hmin, hmax, rotulos=False)
    hm = (d["h"].values[1:] + d["h"].values[:-1]) / 2
    dh = np.diff(d["h"].values)
    pend = np.diff(y.values) / dh
    epend = np.hypot(ey.values[1:], ey.values[:-1]) / dh
    ambos_sd = sd.values[1:] & sd.values[:-1]
    axp.plot(hh, pendiente_teorica(hh), color=GRIS, lw=1.2, ls="--",
             label=r"teoría: $-2(\ell_c^2 - \ell_c + 1)$")
    axp.errorbar(hm[ambos_sd], pend[ambos_sd], yerr=epend[ambos_sd], ls="none",
                 marker="o", ms=6, color=AZUL, capsize=0, label="simulación")
    if (~ambos_sd).any():
        axp.errorbar(hm[~ambos_sd], pend[~ambos_sd], yerr=epend[~ambos_sd], ls="none",
                     marker="o", ms=6, mfc="none", mew=1.5, color=AZUL, capsize=0)
    axp.set_xlabel(r"$|H|$")
    axp.set_ylabel(r"$T\,\dfrac{d\ln\langle\tau\rangle}{d|H|}$")
    axp.legend(loc="lower right", frameon=True, facecolor="white",
               edgecolor="#cccccc", framealpha=1, fontsize=10)

    os.makedirs(SALIDA, exist_ok=True)
    nombre = os.path.basename(f).replace(".csv", ".png")
    fig.savefig(os.path.join(SALIDA, nombre))
    plt.close(fig)

    # Resumen por pantalla: pendiente media en cada zona frente a la teoria
    print(f"{os.path.basename(f)}   ({sd.sum()} de {len(d)} campos en SD)")
    lc_m = lado_critico(hm)
    for n in sorted(set(lc_m[ambos_sd])):
        sel = ambos_sd & (lc_m == n)
        if sel.sum() == 0:
            continue
        wp = 1 / epend[sel] ** 2
        media = np.sum(wp * pend[sel]) / np.sum(wp)
        print(f"  lc = {n}:  pendiente media = {media:6.2f} +- {1/math.sqrt(np.sum(wp)):.2f}"
              f"   (teoria {-2*(n*n - n + 1)})")


def main():
    ficheros = sorted(glob.glob(os.path.join(CARPETA, "campo_*L*_T*_K*.csv")))
    if not ficheros:
        print("No hay ficheros campo_*.csv en Resultados/. Ejecuta antes ./estudio_campo")
        return
    for f in ficheros:
        figura_campo(f)
    print(f"Figuras guardadas en {SALIDA}/")


if __name__ == "__main__":
    main()
