program ising_convencional

    implicit none

    ! Parametros del modelo
    integer, parameter :: L = 10
    integer, parameter :: N = L*L
    real(8), parameter :: J = 1.0d0
    real(8) :: H, T

    ! Variables del sistema
    integer :: spin(L,L)
    integer :: M
    integer :: ix, iy
    real(8) :: rx, ry
    integer :: ixp, ixm, iyp, iym
    integer :: vecinos
    real(8) :: deltaE, P, r 

    ! Valores iniciales
    H = -1.0d0
    T = 1.5d0

    ! Inicializacion de la red
    spin = 1

    ! Magnetizacion inicial
    M = sum(spin)

    print *, "Magnetizacion inicial:", M


    ! Inicializacion del generador de numeros aleatorios
    call random_seed()

    ! Generacion de numeros aleatorios
    call random_number(rx)
    call random_number(ry)

    ! Seleccion aleatoria de un espin
    ix = int(rx*L) + 1
    iy = int(ry*L) + 1

    print *, "Espin seleccionado:", ix, iy
    print *, "Valor del espin:", spin(ix,iy)

    ! Condiciones periodicas de contorno
    ixp = modulo(ix,L) + 1
    ixm = modulo(ix-2,L) + 1

    iyp = modulo(iy,L) + 1
    iym = modulo(iy-2,L) + 1

    ! Suma de los cuatro primeros vecinos
    vecinos = spin(ixp,iy) + spin(ixm,iy) + &
            spin(ix,iyp) + spin(ix,iym)

    print *, "Suma de los vecinos:", vecinos

    ! Cálculo de la variación de energía (invertir spin aleatorio)
    deltaE= 2.0d0 *spin(ix,iy)*(J*vecinos +H)
    print *, "Variación de energía:", deltaE

    ! Probabilidad de inversion de Glauber
    P = 1.0d0 / (1.0d0 + exp(deltaE/T))

    print *, "Probabilidad de inversion:", P


    ! Numero aleatorio para aceptar o rechazar
    call random_number(r)

    if (r < P) then

    M = M - 2*spin(ix,iy)
    spin(ix,iy) = -spin(ix,iy)

    print *, "Cambio aceptado"

    else

        print *, "Cambio rechazado"

    end if

    print *, "Valor final del espin:", spin(ix,iy)
    print *, "Magnetizacion final:", M

end program ising_convencional