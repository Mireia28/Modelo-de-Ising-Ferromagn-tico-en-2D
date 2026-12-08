# Compilacion
#   make          -> todos los programas, version de depuracion
#   make rapido   -> todos los programas, version optimizada (produccion)
#   make clean    -> borra objetos, modulos y ejecutables
#
# Programas (todos usan los mismos modulos):
#   ising_convencional   : una sola (T, H, L), K escapes
#   estudio_temperatura  : barrido en T
#   estudio_campo        : barrido en H (MC estandar o n-fold way)
#   estudio_tamano       : barrido en L
#   evolucion_temporal   : una trayectoria M(t) + configuraciones (F1)
#   test_clases          : n-fold way, fases 2-3 (clases de espin, listas + test)
#   comparacion          : MC estandar frente a n-fold way (validacion, eficiencia)
#
# Sin make (por ejemplo en Windows): primero los modulos, en este orden,
# y al final el programa que se quiera, p. ej.
#   gfortran -O2 parametros.f90 red.f90 utilidades.f90 mc_estandar.f90 estudio_tamano.f90 -o estudio_tamano
# Los programas que usan el n-fold way necesitan ademas clases.f90 y nfold.f90 (en ese orden):
#   gfortran -O2 parametros.f90 red.f90 utilidades.f90 mc_estandar.f90 clases.f90 nfold.f90 comparacion.f90 -o comparacion

FC       = gfortran
FFLAGS   = -O2 -Wall -fcheck=all
COMUN    = parametros.o red.o utilidades.o mc_estandar.o
PROGRAMAS = ising_convencional estudio_temperatura estudio_tamano \
            evolucion_temporal
NFOLD    = clases.o nfold.o
PROGRAMAS_NFOLD = test_clases comparacion estudio_campo

all: $(PROGRAMAS) $(PROGRAMAS_NFOLD)

$(PROGRAMAS): %: $(COMUN) %.o
	$(FC) $(FFLAGS) -o $@ $^

$(PROGRAMAS_NFOLD): %: $(COMUN) $(NFOLD) %.o
	$(FC) $(FFLAGS) -o $@ $^

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

# dependencias entre modulos (orden de compilacion)
red.o: parametros.o
utilidades.o: parametros.o
mc_estandar.o: parametros.o red.o
clases.o: parametros.o red.o mc_estandar.o
nfold.o: parametros.o red.o clases.o
$(addsuffix .o, $(PROGRAMAS)): $(COMUN)
$(addsuffix .o, $(PROGRAMAS_NFOLD)): $(COMUN) $(NFOLD)

rapido:
	$(MAKE) clean
	$(MAKE) FFLAGS="-O3"

clean:
	rm -f *.o *.mod *.exe $(PROGRAMAS) $(PROGRAMAS_NFOLD)
