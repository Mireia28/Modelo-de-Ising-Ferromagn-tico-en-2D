# Compilacion
#   make          -> todos los programas, version de depuracion
#   make rapido   -> todos los programas, version optimizada (produccion)
#   make clean    -> borra objetos, modulos y ejecutables
#
# Programas (todos usan los mismos modulos):
#   ising_convencional   : una sola (T, H, L), K escapes
#   estudio_temperatura  : barrido en T
#   estudio_campo        : barrido en H
#   estudio_tamano       : barrido en L
#   evolucion_temporal   : una trayectoria M(t) + configuraciones (F1)
#
# Sin make (por ejemplo en Windows): primero los modulos, en este orden,
# y al final el programa que se quiera, p. ej.
#   gfortran -O2 parametros.f90 red.f90 utilidades.f90 mc_estandar.f90 estudio_campo.f90 -o estudio_campo

FC       = gfortran
FFLAGS   = -O2 -Wall -fcheck=all
COMUN    = parametros.o red.o utilidades.o mc_estandar.o
PROGRAMAS = ising_convencional estudio_temperatura estudio_campo estudio_tamano \
            evolucion_temporal

all: $(PROGRAMAS)

$(PROGRAMAS): %: $(COMUN) %.o
	$(FC) $(FFLAGS) -o $@ $^

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

# dependencias entre modulos (orden de compilacion)
red.o: parametros.o
utilidades.o: parametros.o
mc_estandar.o: parametros.o red.o
$(addsuffix .o, $(PROGRAMAS)): $(COMUN)

rapido:
	$(MAKE) clean
	$(MAKE) FFLAGS="-O3"

clean:
	rm -f *.o *.mod *.exe $(PROGRAMAS)
