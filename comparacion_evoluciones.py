import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.colors import ListedColormap

# Carpeta de resultados
carpeta = Path(__file__).resolve().parent / "Resultados"

# Simulaciones realizadas
experimentos = [
    (32, 1.5),
    (10, 1.5),
    (32, 0.8),
    (10, 0.8)
]

# Diccionario para almacenar los resultados
resultados = {}

for L, T in experimentos:

    identificador = f"L{L}_T{T:.1f}"

    datos = np.loadtxt(
        carpeta / f"evolucion_{identificador}.dat"
    )

    tiempo = datos[:, 0]
    magnetizacion = datos[:, 1]
    espines = datos[:, 2:]

    configuraciones = espines.reshape(-1, L, L)

    tau = tiempo[-1]

    resultados[(L, T)] = {
        "tiempo": tiempo,
        "magnetizacion": magnetizacion,
        "configuraciones": configuraciones,
        "tau": tau
    }

    print(f"L = {L}, T = {T}, tau = {tau:.2f} MCSS")


    # FIGURA 1: COMPARACION DE LAS MAGNETIZACIONES

plt.figure(figsize=(10, 6))

for L, T in experimentos:

    tiempo = resultados[(L, T)]["tiempo"]
    magnetizacion = resultados[(L, T)]["magnetizacion"]

    plt.plot(
        tiempo,
        magnetizacion,
        label=f"L = {L}, T = {T}"
    )

plt.axhline(0, color="black", linestyle="--")

plt.xlabel("Tiempo (MCSS)")
plt.ylabel(r"Magnetizacion por espin $m(t)$")
plt.title("Comparacion de las trayectorias de escape")

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    carpeta / "comparacion_magnetizaciones.png",
    dpi=300
)

# FIGURA 2: COMPARACION CON TIEMPO NORMALIZADO

plt.figure(figsize=(10, 6))

for L, T in experimentos:

    tiempo = resultados[(L, T)]["tiempo"]
    magnetizacion = resultados[(L, T)]["magnetizacion"]
    tau = resultados[(L, T)]["tau"]

    tiempo_normalizado = tiempo / tau

    plt.plot(
        tiempo_normalizado,
        magnetizacion,
        label=f"L = {L}, T = {T}"
    )

plt.axhline(0, color="black", linestyle="--")

plt.xlabel(r"Tiempo normalizado $t/\tau$")
plt.ylabel(r"Magnetizacion por espin $m$")
plt.title("Comparacion de las trayectorias normalizadas")

plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    carpeta / "comparacion_tiempo_normalizado.png",
    dpi=300
)

# FIGURA 3: COMPARACION DE CONFIGURACIONES

objetivos = [1.0, 0.75, 0.5, 0.25, 0.0]

colores = ListedColormap(["royalblue", "firebrick"])

fig, ejes = plt.subplots(
    4, 5,
    figsize=(15, 12)
)

for i, (L, T) in enumerate(experimentos):

    tiempo = resultados[(L, T)]["tiempo"]
    magnetizacion = resultados[(L, T)]["magnetizacion"]
    configuraciones = resultados[(L, T)]["configuraciones"]

    for j, objetivo in enumerate(objetivos):

        # Primera configuracion guardada que alcanza
        # o queda por debajo de la magnetizacion objetivo
        indice = np.where(magnetizacion <= objetivo)[0][0]

        ax = ejes[i, j]

        ax.imshow(
            configuraciones[indice],
            cmap=colores,
            vmin=-1,
            vmax=1,
            interpolation="nearest"
        )

        ax.set_title(
            f"m = {magnetizacion[indice]:.3f}\n"
            f"t = {tiempo[indice]:.2f}"
        )

        ax.set_xticks([])
        ax.set_yticks([])

        if j == 0:
            ax.set_ylabel(
                f"L = {L}\nT = {T}",
                fontsize=12
            )

fig.suptitle(
    "Comparacion de los mecanismos de nucleacion",
    fontsize=16
)

plt.tight_layout()

plt.savefig(
    carpeta / "comparacion_configuraciones.png",
    dpi=300
)

plt.close("all")

print("Comparaciones guardadas correctamente.")