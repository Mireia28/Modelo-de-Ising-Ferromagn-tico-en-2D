"""
graficas_eficiencia.py -- Tiempo de CPU relativo entre algoritmos (F4b)

Grafica el cociente

    R = CPU_estandar / CPU_nfold      (para el MISMO error en <tau>)

frente a 1/T. R > 1: el n-fold way es R veces mas rapido.

"Mismo error": el error relativo de <tau> con K escapes es
(Dtau/<tau>)/sqrt(K), asi que para un error dado hacen falta
K ~ (Dtau/<tau>)^2 escapes y la CPU necesaria es
CPU_por_escape * (Dtau/<tau>)^2. Por tanto

    R = [CPU_esc * (Dtau/<tau>)^2]_estandar / [CPU_esc * (Dtau/<tau>)^2]_nfold

(no depende del error elegido). Para el n-fold discreto, que muestrea la
misma distribucion de tau que el estandar, R es practicamente el cociente
de CPU por escape.

Lee todos los Resultados/comparacion_L<L>_H<H>_K<K>_s<semilla>.csv.
Si hay varias semillas con los mismos (L, H, K), dibuja la media y la
desviacion tipica entre semillas como barra de error.

Uso:   python graficas_eficiencia.py     (desde la carpeta de Resultados/)
Salida: Resultados/figuras/cpu_relativa_L<L>_H<H>_K<K>.png
"""

import glob
import os
import re
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CARPETA = "Resultados"
SALIDA = os.path.join(CARPETA, "figuras")

COLUMNAS = ["T", "tau_est", "err_est", "Dtau/tau_est", "cpu_est",
            "tau_nfd", "err_nfd", "Dtau/tau_nfd", "cpu_nfd",
            "tau_nfc", "err_nfc", "Dtau/tau_nfc", "cpu_nfc"]

ESTILO = {
    "nfd": dict(color="#f47230", marker="s", label="estándar / n-fold (tiempo discreto)"),
    "nfc": dict(color="#00b894", marker="^", mfc="none", mew=1.5,
                label="estándar / n-fold (tiempo continuo)"),
}

plt.rcParams.update({
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": "#e6e6e6",
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})


def leer(f):
    d = pd.read_csv(f, sep=";", decimal=",", skipinitialspace=True)
    d.columns = COLUMNAS[:len(d.columns)]
    d = d.apply(pd.to_numeric, errors="coerce").dropna(subset=["T"])
    return d[d["cpu_est"].notna()]                 # solo T con los dos metodos


def cociente(d, m):
    """R = CPU al mismo error del estandar / la del metodo m."""
    coste_est = d["cpu_est"] * d["Dtau/tau_est"] ** 2
    coste_m = d[f"cpu_{m}"] * d[f"Dtau/tau_{m}"] ** 2
    return (coste_est / coste_m).values


def main():
    os.makedirs(SALIDA, exist_ok=True)
    grupos = defaultdict(list)                     # (L, H, K) -> ficheros
    for f in sorted(glob.glob(os.path.join(CARPETA, "comparacion_L*_H*_K*.csv"))):
        L, H, K = re.search(r"_L(\d+)_H\s*(-?[\d.]+)_K(\d+)", f).groups()
        grupos[(int(L), float(H), int(K))].append(f)
    if not grupos:
        print("No hay ficheros comparacion_*.csv en Resultados/")
        return

    for (L, H, K), ficheros in grupos.items():
        datos = [leer(f) for f in ficheros]
        T = datos[0]["T"].values
        if any(len(d) != len(T) or not np.allclose(d["T"].values, T) for d in datos):
            print(f"  L={L} H={H} K={K}: las semillas no tienen las mismas T, se omite")
            continue

        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.axhline(1, color="#555555", lw=1)
        ax.text(1 / T.min(), 0.9, "mismo coste (R = 1)", fontsize=9, color="#555555",
                ha="right", va="top")

        print(f"L = {L}, H = {H}, K = {K}, {len(ficheros)} semilla(s)")
        for m in ("nfd", "nfc"):
            R = np.array([cociente(d, m) for d in datos])      # semillas x T
            media = R.mean(axis=0)
            barra = R.std(axis=0, ddof=1) if len(datos) > 1 else None
            ax.errorbar(1 / T, media, yerr=barra, ls="-", lw=1, ms=6, capsize=2,
                        **ESTILO[m])

        # Cruce (R = 1) y ganancia maxima, con el n-fold discreto
        R = np.mean([cociente(d, "nfd") for d in datos], axis=0)
        mayor = np.where(R > 1)[0]
        if len(mayor) and mayor[0] > 0:
            i = mayor[0]                   # interpolacion lineal en ln R
            x0, x1 = 1 / T[i - 1], 1 / T[i]
            xc = x0 + (x1 - x0) * (-np.log(R[i - 1])) / (np.log(R[i]) - np.log(R[i - 1]))
            ax.axvline(xc, color="#999999", lw=1, ls=":")
            ax.annotate(f"cruce: T ≈ {1 / xc:.2f}", xy=(xc, 1), xytext=(6, -22),
                        textcoords="offset points", fontsize=9, color="#555555")
            print(f"  cruce (R = 1) en T = {1 / xc:.3f}")
        ax.annotate(f"×{R[-1]:,.0f}".replace(",", " "), xy=(1 / T[-1], R[-1]),
                    xytext=(8, 0), textcoords="offset points", va="center", fontsize=10)
        print(f"  a T = {T[-1]:.3f}: el n-fold way es x{R[-1]:.0f} mas rapido")

        # Pendiente de ln R en el regimen de una gota: deberia ser ~ Gamma
        sd = datos[0]["Dtau/tau_nfd"].values > 0.9
        if sd.sum() >= 2:
            pend = np.polyfit(1 / T[sd], np.log(R[sd]), 1)[0]
            print(f"  pendiente de ln R frente a 1/T en SD = {pend:.2f}")

        ax.set_yscale("log")
        ax.set_xlabel(r"$1/T$")
        ax.set_ylabel(r"$R$ = CPU$_{\rm estándar}$ / CPU$_{\rm n\text{-}fold}$")
        ax.set_title(f"Tiempo de CPU relativo para el mismo error, L = {L}, H = {H:g}",
                     loc="left")
        ax.legend(loc="upper left")
        nombre = f"cpu_relativa_L{L}_H{H:.2f}_K{K}.png"
        fig.savefig(os.path.join(SALIDA, nombre))
        plt.close(fig)
        print(f"  -> {SALIDA}/{nombre}")


if __name__ == "__main__":
    main()
