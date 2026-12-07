
program evolucion_temporal

    implicit none
    ! distintos archivos
    character(len=100) :: nombre_archivo

    ! Parametros del modelo
    integer, parameter :: L = 10
    integer, parameter :: N = L*L
    real(8), parameter :: J = 1.0d0
    real(8), parameter :: H = -1.0d0
    real(8), parameter :: T = 0.8d0

    ! Variables del sistema
    integer :: spin(L,L)
    integer :: M
    integer :: ix, iy
    integer :: ixp, ixm, iyp, iym
    integer :: vecinos

    ! Variables reales
    real(8) :: rx, ry, r
    real(8) :: deltaE, P

    ! Variables temporales
    integer(8) :: intentos
    real(8) :: tau

    ! Frecuencias de almacenamiento adaptativo
    integer(8), parameter :: paso_lento = 10_8*N
    integer(8), parameter :: paso_rapido = N/4
    integer(8) :: paso_guardado

    ! Inicializacion del sistema
    spin = 1
    M = sum(spin)
    intentos = 0

    ! Inicializacion del generador aleatorio
    call random_seed()

    ! Apertura del archivo de evolucion
    write(nombre_archivo,'(A,I0,A,F3.1,A)') &
        'Resultados/evolucion_L', L, '_T', T, '.dat'

    open(unit=10, file=trim(nombre_archivo), &
        status='replace', action='write')

    ! Cabecera del archivo
    write(10,'(A)') '# Tiempo Magnetizacion_normalizada Espines'

    ! Guardar la configuracion inicial
    call guardar_estado()

    ! Evolucion del sistema
    do while (M > 0)

        ! Seleccion aleatoria de un espin
        call random_number(rx)
        call random_number(ry)

        ix = int(rx*L) + 1
        iy = int(ry*L) + 1

        ! Condiciones periodicas de contorno
        ixp = modulo(ix,L) + 1
        ixm = modulo(ix-2,L) + 1

        iyp = modulo(iy,L) + 1
        iym = modulo(iy-2,L) + 1

        ! Suma de los primeros vecinos
        vecinos = spin(ixp,iy) + spin(ixm,iy) + &
                  spin(ix,iyp) + spin(ix,iym)

        ! Variacion de energia
        deltaE = 2.0d0*spin(ix,iy)*(J*vecinos + H)

        ! Probabilidad de Glauber
        P = 1.0d0/(1.0d0 + exp(deltaE/T))

        ! Aceptacion o rechazo
        call random_number(r)

        if (r < P) then

            M = M - 2*spin(ix,iy)
            spin(ix,iy) = -spin(ix,iy)

        end if

        ! Actualizacion del tiempo
        intentos = intentos + 1
    
        ! Seleccion de la frecuencia de almacenamiento
        if (real(M,8)/N > 0.9d0) then

            paso_guardado = paso_lento

        else

            paso_guardado = paso_rapido

        end if

        ! Guardado adaptativo de las configuraciones
        if (modulo(intentos, paso_guardado) == 0 &
            .or. M == 0) then

            call guardar_estado()

        end if

    end do

    ! Tiempo de escape
    tau = real(intentos,8)/N

    ! Cerrar archivo
    close(10)

    ! Resultados finales
    print *, "Tamano de la red:", L
    print *, "Temperatura:", T
    print *, "Campo magnetico:", H
    print *, "Magnetizacion final:", M
    print *, "Numero de intentos:", intentos
    print *, "Tiempo de escape:", tau, "MCSS"

    print *, "Evolucion almacenada correctamente"

contains

    ! Subrutina para guardar el estado del sistema

    subroutine guardar_estado()

        implicit none

        integer :: fila, columna
        real(8) :: tiempo, magnetizacion

        ! Tiempo en MCSS
        tiempo = real(intentos,8)/N

        ! Magnetizacion normalizada
        magnetizacion = real(M,8)/N

        ! Almacenamiento del estado completo
        write(10,'(F16.8,1X,F16.8,*(1X,I2))') &
            tiempo, magnetizacion, &
            ((spin(fila,columna), columna=1,L), fila=1,L)

    end subroutine guardar_estado

end program evolucion_temporal
