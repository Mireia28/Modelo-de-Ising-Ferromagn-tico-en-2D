"""
graficas_nfold.py -- Figuras del n-fold way (parte de Lucia)

Lee los CSV que escribe el programa `comparacion` en Resultados/
    comparacion_L<L>_H<H>_K<K>_s<semilla>.csv
y los tau de cada escape
    tau_<metodo>_L<L>_H<H>_T<T>_s<semilla>.dat
y hace, para cada CSV, cuatro figuras en Resultados/figuras/:

  F2+F5  validacion_<...>.png : <tau> frente a 1/T con los tres metodos
         (estandar, n-fold discreto, n-fold continuo) + ajuste de Arrhenius
         ln<tau> = a + Gamma/T en el regimen de una gota (SD). Debajo, la
         diferencia de cada metodo con el n-fold discreto en unidades de su
         error: si los metodos coinciden, los puntos caen entre -2 y +2.
  F4     eficiencia_<...>.png : CPU por escape frente a 1/T, con el ajuste
         CPU ~ exp(Gamma/T) del MC estandar.
  F3     distribucion_<...>.png : fraccion de sistemas que aun no han
         escapado, P_not(t), a la T mas baja con MC estandar, con los dos
         metodos y la exponencial exp(-t/<tau>) esperada en SD.

(Tambien lee los CSV antiguos sin _s<semilla> en el nombre.)

Uso:   python graficas_nfold.py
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

# Mismo color y simbolo para cada metodo en todas las figuras
# (circulo grande hueco, cuadrado pequeno relleno, triangulo hueco: cuando
#  los tres metodos coinciden, los tres simbolos se siguen viendo)
ESTILO = {
    "est": dict(color="#257de0", marker="o", ms=11, label="MC estándar"),
    "nfd": dict(color="#f47230", marker="s", ms=5, label="n-fold way (tiempo discreto)"),
    "nfc": dict(color="#00b894", marker="^", ms=8, label="n-fold way (tiempo continuo)"),
}
RELLENO = {"est": "none", "nfd": None, "nfc": "none"}   # None = relleno del color

plt.rcParams.update({
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#e6e6e6",
    "grid.linewidth": 0.8,
    "lines.linewidth": 2,
    "lines.markersize": 7,
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})


def barrera_teorica(H, J=1.0):
    """Barrera de nucleacion en SD: Gamma = 8 J lc - 2|H| (lc^2 - lc + 1)."""
    lc = math.ceil(2 * J / abs(H))
    return 8 * J * lc - 2 * abs(H) * (lc**2 - lc + 1)


def leer_tau(metodo, L, H, T, sufijo=""):
    """Tau de cada escape (MCSS), del fichero que escribe guardar_tiempos."""
    f = os.path.join(CARPETA, f"tau_{metodo}_L{L}_H{H:5.2f}_T{T:5.3f}{sufijo}.dat")
    return np.loadtxt(f, comments="#") if os.path.exists(f) else None


def ajuste_arrhenius(T, tau, err):
    """Ajuste ponderado de ln<tau> = a + Gamma/T. Devuelve (Gamma, error, a)."""
    x, y, s = 1 / T, np.log(tau), err / tau          # error de ln<tau> = err/<tau>
    (gam, a), cov = np.polyfit(x, y, 1, w=1 / s, cov="unscaled")
    return gam, math.sqrt(cov[0, 0]), a


def figura_validacion(d, L, H, K, nombre):
    tieneEst = d["tau_est"].notna()
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08))

    for m in ("est", "nfd", "nfc"):
        ok = d[f"tau_{m}"].notna()
        ax.errorbar(1 / d["T"][ok], d[f"tau_{m}"][ok], yerr=d[f"err_{m}"][ok],
                    ls="none", mfc=RELLENO[m] or ESTILO[m]["color"],
                    mew=1.5, capsize=0, **ESTILO[m])

    # Ajuste de Arrhenius en el regimen de una gota: Dtau/<tau> ~ 1
    sd = d["Dtau/tau_nfd"] > 0.9
    gam, egam, a = ajuste_arrhenius(d["T"][sd].values, d["tau_nfd"][sd].values,
                                    d["err_nfd"][sd].values)
    x = np.linspace((1 / d["T"][sd]).min(), (1 / d["T"][sd]).max(), 50)
    ax.plot(x, np.exp(a + gam * x), color="#555555", lw=1.2, ls="--", zorder=0,
            label=fr"ajuste SD: $\Gamma$ = {gam:.3f} ± {egam:.3f}"
                  fr"  (teoría {barrera_teorica(H):.0f})")

    ax.set_yscale("log")
    ax.set_ylabel(r"$\langle\tau\rangle$ (MCSS)")
    ax.set_title(f"Tiempo medio de escape, L = {L}, H = {H:g}, K = {K}", loc="left")
    ax.legend(loc="upper left")

    # Panel inferior: (<tau>_metodo - <tau>_discreto) / error combinado
    for m in ("est", "nfc"):
        ok = d[f"tau_{m}"].notna()
        z = (d[f"tau_{m}"] - d["tau_nfd"]) / np.hypot(d[f"err_{m}"], d["err_nfd"])
        axr.plot(1 / d["T"][ok], z[ok], ls="none", mfc=RELLENO[m], mew=1.5,
                 color=ESTILO[m]["color"], marker=ESTILO[m]["marker"], ms=8)
    axr.axhspan(-2, 2, color="#f2f2f2", zorder=0)
    axr.axhline(0, color="#555555", lw=1)
    axr.set_ylim(-4, 4)
    axr.set_ylabel("diferencia\n(en σ)")
    axr.set_xlabel(r"$1/T$")

    fig.savefig(os.path.join(SALIDA, f"validacion_{nombre}.png"))
    plt.close(fig)
    print(f"  F2/F5: Gamma ajustada = {gam:.3f} +- {egam:.3f}  "
          f"(teoria {barrera_teorica(H):.1f}; {sd.sum()} puntos con Dtau/<tau> > 0.9)")
    z = ((d["tau_est"] - d["tau_nfd"]) / np.hypot(d["err_est"], d["err_nfd"]))[tieneEst]
    print(f"         estandar vs n-fold: |diferencia| maxima = {z.abs().max():.1f} sigma "
          f"en {tieneEst.sum()} temperaturas")


def figura_eficiencia(d, L, H, K, nombre):
    fig, ax = plt.subplots(figsize=(7, 4.5))

    # Puntos de simulacion: circulos rellenos, sin lineas que los unan
    for m in ("est", "nfd"):
        ok = d[f"cpu_{m}"].notna()
        ax.plot(1 / d["T"][ok], d[f"cpu_{m}"][ok], ls="none", marker="o", ms=7,
                color=ESTILO[m]["color"], label=ESTILO[m]["label"])

    # Ajuste del MC estandar: CPU ~ <tau> ~ exp(Gamma/T).
    # Solo en el regimen de una gota (SD, Dtau/<tau> > 0.9), como el ajuste
    # de Arrhenius: a T alta (MD) la pendiente es otra y, ademas, el CPU por
    # escape es de microsegundos y cpu_time no lo mide bien.
    ok = d["cpu_est"].notna() & (d["Dtau/tau_nfd"] > 0.9)
    if ok.sum() >= 2:
        x = 1 / d["T"][ok]
        pend, orden = np.polyfit(x, np.log(d["cpu_est"][ok]), 1)
        xx = np.linspace(x.min(), x.max(), 50)
        ax.plot(xx, np.exp(orden + pend * xx), color=ESTILO["est"]["color"],
                lw=1.2, ls="--", zorder=0,
                label=fr"ajuste estándar $\propto e^{{\Gamma/T}}$, $\Gamma$ = {pend:.1f}")
        print(f"  F4: pendiente del coste del estandar = {pend:.2f} "
              f"(deberia parecerse a Gamma)")

    ax.set_yscale("log")
    ax.set_xlabel(r"$1/T$")
    ax.set_ylabel("tiempo de CPU por escape (s)")
    ax.set_title(f"Coste computacional, L = {L}, H = {H:g}")    # centrado

    # Leyenda en un recuadro blanco, arriba a la izquierda. Se amplia el eje y
    # por arriba (x30 en escala log) para dejarle sitio sin tapar ningun punto.
    ymin, ymax = ax.get_ylim()
    ax.set_ylim(ymin, ymax * 30)
    ax.legend(loc="upper left", frameon=True, facecolor="white",
              edgecolor="#cccccc", framealpha=1)

    # Ganancia del n-fold way a la T mas baja con los dos metodos
    ambos = d["cpu_est"].notna()
    fila = d[ambos].iloc[-1]
    ganancia = fila["cpu_est"] / fila["cpu_nfd"]
    ax.annotate(f"×{ganancia:,.0f} más rápido\na T = {fila['T']:.3f}".replace(",", " "),
                xy=(1 / fila["T"], math.sqrt(fila["cpu_est"] * fila["cpu_nfd"])),
                xytext=(10, 0), textcoords="offset points", va="center", fontsize=10)

    fig.savefig(os.path.join(SALIDA, f"eficiencia_{nombre}.png"))
    plt.close(fig)
    print(f"  F4: a T = {fila['T']:.3f} el n-fold way es x{ganancia:.0f} mas rapido")


def figura_distribucion(d, L, H, nombre, sufijo=""):
    ambos = d["tau_est"].notna()
    T = d["T"][ambos].iloc[-1]                   # T mas baja con MC estandar
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for m, metodo in (("est", "estandar"), ("nfd", "nfold")):
        tau = leer_tau(metodo, L, H, T, sufijo)
        if tau is None:
            print(f"  F3: falta el fichero tau_{metodo} para T = {T}")
            plt.close(fig)
            return
        t = np.sort(tau)
        pnot = 1 - np.arange(1, len(t) + 1) / len(t)  # fraccion con tau > t
        ax.step(t, pnot, where="post", color=ESTILO[m]["color"],
                label=ESTILO[m]["label"])
    media = d["tau_nfd"][ambos].iloc[-1]
    x = np.linspace(0, t.max(), 200)
    ax.plot(x, np.exp(-x / media), color="#555555", lw=1.2, ls="--",
            label=r"$e^{-t/\langle\tau\rangle}$ (una gota, SD)")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1.1)
    # Eje t en notacion cientifica: numeros cortos y el factor x10^n al final
    ax.ticklabel_format(axis="x", style="sci", scilimits=(0, 0), useMathText=True)
    ax.set_xlabel("t (MCSS)")
    ax.set_ylabel(r"$P_{\rm not}(t)$")
    ax.set_title(f"Sistemas que aún no han escapado, L = {L}, H = {H:g}, T = {T:.3f}",
                 loc="left")
    ax.legend(loc="lower left")
    fig.savefig(os.path.join(SALIDA, f"distribucion_{nombre}.png"))
    plt.close(fig)
    print(f"  F3: distribucion de tau a T = {T:.3f}")


def main():
    os.makedirs(SALIDA, exist_ok=True)
    ficheros = sorted(glob.glob(os.path.join(CARPETA, "comparacion_L*_H*_K*.csv")))
    if not ficheros:
        print("No hay ficheros comparacion_*.csv en Resultados/. Ejecuta antes ./comparacion")
        return

    for f in ficheros:
        L, H, K, s = re.search(r"_L(\d+)_H\s*(-?[\d.]+)_K(\d+)(?:_s(\d+))?\.csv", f).groups()
        L, H, K = int(L), float(H), int(K)
        sufijo = f"_s{s}" if s else ""           # CSV antiguos: sin semilla
        nombre = f"L{L}_H{H:.2f}_K{K}{sufijo}"
        print(f"{os.path.basename(f)}")

        d = pd.read_csv(f, sep=";", decimal=",", skipinitialspace=True)
        d.columns = ["T", "tau_est", "err_est", "Dtau/tau_est", "cpu_est",
                     "tau_nfd", "err_nfd", "Dtau/tau_nfd", "cpu_nfd",
                     "tau_nfc", "err_nfc", "Dtau/tau_nfc", "cpu_nfc"][:len(d.columns)]
        d = d.apply(pd.to_numeric, errors="coerce").dropna(subset=["T"])

        figura_validacion(d, L, H, K, nombre)
        figura_eficiencia(d, L, H, K, nombre)
        figura_distribucion(d, L, H, nombre, sufijo)

    print(f"Figuras guardadas en {SALIDA}/")


if __name__ == "__main__":
    main()
