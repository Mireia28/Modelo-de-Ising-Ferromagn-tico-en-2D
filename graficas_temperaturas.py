import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Lectura de los resultados
datos = pd.read_csv(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/temperatura_K1000.csv",
    sep=";",
    decimal=","
)

print(datos)

T = datos["Temperatura"]
tau = datos["Tiempo_medio"]
error = datos["Incertidumbre"]
cpu = datos["Tiempo_CPU"]



# Grafica del tiempo medio de escape (errores verticales de la incertidumbre estadística)

plt.figure(1, figsize=(8, 6))

plt.errorbar(T, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.xlabel("Temperatura T")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Tiempo medio de escape frente a la temperatura")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/grafica_temperatura.png",
    dpi=300
)



# Grafica en escala logaritmica
plt.figure(2, figsize=(8, 6))

plt.errorbar(T, tau, yerr=error,
             fmt="o", capsize=4,
             color="navy")

plt.yscale("log")

plt.xlabel("Temperatura T")
plt.ylabel("Tiempo medio de escape (MCSS)")
plt.title("Tiempo medio de escape en escala logaritmica")

plt.grid(alpha=0.3, which="both")
plt.tight_layout()

plt.savefig(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/grafica_temperatura_log.png",
    dpi=300
)

# GRAFICA 3: REPRESENTACION DE ARRHENIUS

# Transformacion de las variables
x = 1/T
y = np.log(tau)

# Propagacion de incertidumbres
error_y = error/tau

plt.figure(3, figsize=(8, 6))

plt.errorbar(x, y, yerr=error_y,
             fmt="o", capsize=4,
             color="navy")

plt.xlabel("1/T")
plt.ylabel(r"$\ln\langle\tau\rangle$")
plt.title("Representacion de Arrhenius")

plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/grafica_arrhenius.png",
    dpi=300
)



# Seleccion del intervalo de bajas temperaturas
mascara = T <= 1.0

x_ajuste = x[mascara]
y_ajuste = y[mascara]
error_ajuste = error_y[mascara]

# Ajuste lineal ponderado
parametros, covarianza = np.polyfit(
    x_ajuste, y_ajuste, 1,
    w=1/error_ajuste,
    cov="unscaled"
)

pendiente = parametros[0]
ordenada = parametros[1]

# Incertidumbres de los parametros
error_pendiente = np.sqrt(covarianza[0, 0])
error_ordenada = np.sqrt(covarianza[1, 1])

# Barrera energetica y prefactor
Gamma = pendiente
error_Gamma = error_pendiente

A = np.exp(ordenada)
error_A = A * error_ordenada

print("Barrera energetica:", Gamma)
print("Incertidumbre de Gamma:", error_Gamma)

print("Prefactor A:", A)
print("Incertidumbre de A:", error_A)


# GRAFICA 4: AJUSTE DE ARRHENIUS

plt.figure(4, figsize=(8, 6))

# Datos de las simulaciones
plt.errorbar(x, y, yerr=error_y,
             fmt="o", capsize=4,
             color="navy",
             label="Montecarlo convencional")

# Recta ajustada
x_recta = np.linspace(min(x_ajuste), max(x_ajuste), 200)
y_recta = pendiente*x_recta + ordenada

plt.plot(x_recta, y_recta,
         color="red",
         label="Ajuste lineal ponderado")

plt.xlabel("1/T")
plt.ylabel(r"$\ln\langle\tau\rangle$")
plt.title("Ajuste de Arrhenius")

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/ajuste_arrhenius.png",
    dpi=300
)


# Calidad del ajuste
residuos = y_ajuste - (pendiente*x_ajuste + ordenada)

chi2 = np.sum((residuos/error_ajuste)**2)

grados_libertad = len(x_ajuste) - 2

chi2_reducido = chi2/grados_libertad

print("Chi cuadrado:", chi2)
print("Chi cuadrado reducido:", chi2_reducido)


# COMPARACION CON LA PREDICCION TEORICA

J = 1.0
H = -1.0

lc = np.ceil(2*J/abs(H))

Gamma_teorica = 8*J*lc - 2*abs(H)*(lc**2 - lc + 1)

# Diferencia relativa porcentual
diferencia = abs(Gamma - Gamma_teorica)/Gamma_teorica*100

# Discrepancia en unidades de incertidumbre
compatibilidad = abs(Gamma - Gamma_teorica)/error_Gamma

print("Barrera energetica teorica:", Gamma_teorica)
print("Diferencia relativa (%):", diferencia)
print("Discrepancia en incertidumbres:", compatibilidad)


# ALMACENAMIENTO DE LOS RESULTADOS DEL AJUSTE

with open(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/ajuste_arrhenius.txt",
    "w", encoding="utf-8"
) as archivo:

    archivo.write("RESULTADOS DEL AJUSTE DE ARRHENIUS\n\n")

    archivo.write(f"J = {J}\n")
    archivo.write(f"H = {H}\n")
    archivo.write(f"Intervalo de ajuste: T <= 1.0\n")
    archivo.write(f"Numero de puntos: {len(x_ajuste)}\n\n")

    archivo.write(f"Gamma = {Gamma:.6f}\n")
    archivo.write(f"Incertidumbre de Gamma = {error_Gamma:.6f}\n")

    archivo.write(f"A = {A:.6f}\n")
    archivo.write(f"Incertidumbre de A = {error_A:.6f}\n")

    archivo.write(f"Chi cuadrado = {chi2:.6f}\n")
    archivo.write(f"Chi cuadrado reducido = {chi2_reducido:.6f}\n\n")

    archivo.write(f"Gamma teorica = {Gamma_teorica:.6f}\n")
    archivo.write(f"Diferencia relativa = {diferencia:.4f} %\n")
    archivo.write(f"Discrepancia = {compatibilidad:.4f} sigma\n")



# GRAFICA 5: COSTE COMPUTACIONAL

plt.figure(5, figsize=(8, 6))

plt.plot(T, cpu, "o", color="navy",
         label="Montecarlo convencional")

plt.xlabel("Temperatura T")
plt.ylabel("Tiempo de CPU (s)")
plt.title("Coste computacional frente a la temperatura")

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    "Modelo-de-Ising-Ferromagnetico-en-2D/Resultados/grafica_cpu.png",
    dpi=300
)


plt.show()