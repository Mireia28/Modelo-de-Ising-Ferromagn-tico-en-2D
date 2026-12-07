
import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import ListedColormap


# Localizacion de la carpeta de resultados
carpeta = Path(__file__).resolve().parent / "Resultados"

L = 10
T = 0.8

identificador = f"L{L}_T{T:.1f}"

# Lectura de los datos de Fortran
datos = np.loadtxt(
    carpeta / f"evolucion_{identificador}.dat"
)

# Extraccion de las variables
tiempo = datos[:, 0]
magnetizacion = datos[:, 1]
espines = datos[:, 2:]

# Determinacion del tamano de la red
N = espines.shape[1]
L = int(np.sqrt(N))

# Reconstruccion de las matrices
configuraciones = espines.reshape(-1, L, L)

# Tiempo de escape
tau = tiempo[-1]

print("Tamano de la red:", L)
print("Numero de configuraciones:", len(tiempo))
print("Tiempo de escape:", tau, "MCSS")


# GRAFICA 1: EVOLUCION DE LA MAGNETIZACION

plt.figure(1, figsize=(8, 6))

plt.plot(tiempo, magnetizacion,
         color="navy",
         label="Magnetizacion normalizada")

plt.axhline(0, color="black", linestyle="--")

plt.axvline(tau, color="red",
            linestyle="--",
            label=f"Escape: {tau:.2f} MCSS")

plt.xlabel("Tiempo (MCSS)")
plt.ylabel(r"Magnetizacion normalizada $m(t)$")
plt.title("Evolucion temporal de la magnetizacion")

plt.ylim(-0.05, 1.05)
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    carpeta / f"magnetizacion_{identificador}.png",
    dpi=300
)

# GRAFICA 2: ANIMACION DE LOS ESPINES

fig, ax = plt.subplots(figsize=(7, 7))

# Azul para -1 y rojo para +1
colores = ListedColormap(["royalblue", "firebrick"])

imagen = ax.imshow(
    configuraciones[0],
    cmap=colores,
    vmin=-1,
    vmax=1,
    interpolation="nearest"
)

barra = fig.colorbar(
    imagen,
    ax=ax,
    ticks=[-1, 1],
    shrink=0.8
)

barra.set_label("Orientacion del espin")

ax.set_xlabel("Posicion en la red")
ax.set_ylabel("Posicion en la red")

titulo = ax.set_title(
    "Tiempo = 0.00 MCSS | m = 1.000"
)


# Funcion que actualiza cada fotograma
def actualizar(frame):

    imagen.set_data(configuraciones[frame])

    titulo.set_text(
        f"Tiempo = {tiempo[frame]:.2f} MCSS"
        f" | m = {magnetizacion[frame]:.3f}"
    )

    return imagen, titulo


# Creacion de la animacion
animacion = FuncAnimation(
    fig,
    actualizar,
    frames=len(tiempo),
    interval=125,
    repeat=True
)

# Almacenamiento de la animacion
animacion.save(
    carpeta / f"espines_{identificador}.gif",
    writer=PillowWriter(fps=8),
    dpi=100
)

print("Grafica y animacion guardadas correctamente.")
print("Carpeta de resultados:", carpeta)

plt.close("all")
