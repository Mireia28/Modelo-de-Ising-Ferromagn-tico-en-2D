
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

# Localizacion de la carpeta de resultados
carpeta = Path(__file__).resolve().parent / "Resultados"

# Lectura de los resultados
datos = pd.read_csv(
    carpeta / "tamano_K1000.csv",
    sep=";",
    decimal=","
)

print(datos.to_string(index=False))

# Extraccion de las variables
L = datos["L"]
N = datos["N"]
tau = datos["Tiempo_medio"]
error = datos["Incertidumbre"]
cpu = datos["Tiempo_CPU"]


# GRAFICA 1: TIEMPO DE ESCAPE FRENTE A L

plt.figure(1, figsize=(8, 6))

plt.errorbar(L, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.xlabel("Tamaño de la red L")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Tiempo medio de escape frente al tamaño de la red")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(carpeta / "grafica_tamano.png", dpi=300)


# GRAFICA 2: TIEMPO DE ESCAPE FRENTE A N

plt.figure(2, figsize=(8, 6))

plt.errorbar(N, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.xlabel(r"Número de espines $N=L^2$")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Tiempo medio de escape frente al número de espines")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(carpeta / "grafica_numero_espines.png", dpi=300)


# GRAFICA 3: ESTUDIO DEL REGIMEN DE NUCLEACION

x = 1.0/L**2

plt.figure(3, figsize=(8, 6))

plt.errorbar(x, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.xlabel(r"$1/L^2$")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Estudio del régimen de nucleación")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(carpeta / "grafica_nucleacion.png", dpi=300)


# GRAFICA 4: COSTE COMPUTACIONAL

plt.figure(4, figsize=(8, 6))

plt.plot(L, cpu, "o",
         color="navy",
         label="Montecarlo convencional")

plt.xlabel("Tamaño de la red L")
plt.ylabel("Tiempo de CPU (s)")
plt.title("Coste computacional frente al tamaño de la red")

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(carpeta / "grafica_cpu_tamano.png", dpi=300)


# Mostrar todas las graficas simultaneamente
print("Graficas guardadas correctamente.")
print("Carpeta de resultados:", carpeta)

plt.show()
 