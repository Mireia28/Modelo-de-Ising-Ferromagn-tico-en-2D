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
    real(8) :: deltaE, P, r, tau
    integer(8):: intentos

  

    ! Valores iniciales
    H = -1.0d0
    T = 1.5d0

    ! Inicializacion de la red
    spin = 1

    ! Magnetizacion inicial
    M = sum(spin)

    print *, "Magnetizacion inicial:", M

    intentos = 0
  

    !BUCLE HASTA QUE LA MAGNETIZACIÓN SEA CERO

    do while (M>0)

    ! Inicializacion del generador de numeros aleatorios
    call random_seed()

    ! Generacion de numeros aleatorios
    call random_number(rx)
    call random_number(ry)

    ! Seleccion aleatoria de un espin
    ix = int(rx*L) + 1
    iy = int(ry*L) + 1

    ! Condiciones periodicas de contorno
    ixp = modulo(ix,L) + 1
    ixm = modulo(ix-2,L) + 1

    iyp = modulo(iy,L) + 1
    iym = modulo(iy-2,L) + 1

    ! Suma de los cuatro primeros vecinos
    vecinos = spin(ixp,iy) + spin(ixm,iy) + &
            spin(ix,iyp) + spin(ix,iym)


    ! Cálculo de la variación de energía (invertir spin aleatorio)
    deltaE= 2.0d0 *spin(ix,iy)*(J*vecinos +H)
  

    ! Probabilidad de inversion de Glauber
    P = 1.0d0 / (1.0d0 + exp(deltaE/T))


    ! Numero aleatorio para aceptar o rechazar
    call random_number(r)

    if (r < P) then

    M = M - 2*spin(ix,iy)
    spin(ix,iy) = -spin(ix,iy)

    end if
    
    
    intentos= intentos +1
    end do
    tau = real(intentos,8)/N !tiempo de escape (unidades MCSS pasos de montecarlo por espin)

    print *, "Valor final del espin:", spin(ix,iy)
    print *, "Magnetizacion final:", M
    print *, "Numero de intentos:", intentos
    print *, "Tiempo de escape:", tau , "MCSS"
    
end program ising_convencional