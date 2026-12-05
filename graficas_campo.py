
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

# Localizacion de la carpeta de resultados
carpeta = Path(__file__).resolve().parent / "Resultados"

# Lectura de los resultados
datos = pd.read_csv(
    carpeta / "campo_K1000.csv",
    sep=";",
    decimal=","
)

print(datos.to_string(index=False))

# Extraccion de las variables
H = datos["Campo"]
tau = datos["Tiempo_medio"]
error = datos["Incertidumbre"]
cpu = datos["Tiempo_CPU"]

# Intensidad del campo magnetico
H_abs = np.abs(H)


# GRAFICA 1: TIEMPO MEDIO DE ESCAPE

plt.figure(1, figsize=(8, 6))

plt.errorbar(H_abs, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.xlabel(r"Intensidad del campo magnético $|H|$")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Tiempo medio de escape frente al campo magnético")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(carpeta / "grafica_campo.png", dpi=300)


# GRAFICA 2: ESCALA LOGARITMICA

plt.figure(2, figsize=(8, 6))

plt.errorbar(H_abs, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.yscale("log")

plt.xlabel(r"Intensidad del campo magnético $|H|$")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Tiempo de escape en escala logarítmica")

plt.grid(alpha=0.3, which="both")
plt.tight_layout()

plt.savefig(carpeta / "grafica_campo_log.png", dpi=300)


# GRAFICA 3: COSTE COMPUTACIONAL

plt.figure(3, figsize=(8, 6))

plt.plot(H_abs, cpu, "o",
         color="navy",
         label="Montecarlo convencional")

plt.xlabel(r"Intensidad del campo magnético $|H|$")
plt.ylabel("Tiempo de CPU (s)")
plt.title("Coste computacional frente al campo magnético")

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(carpeta / "grafica_cpu_campo.png", dpi=300)


# Mostrar todas las graficas simultaneamente
print("Graficas guardadas correctamente.")
print("Carpeta de resultados:", carpeta)

plt.show()
