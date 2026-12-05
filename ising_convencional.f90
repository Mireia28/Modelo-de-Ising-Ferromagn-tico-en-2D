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

    ! Valores iniciales
    H = -1.0d0
    T = 1.5d0

    ! Inicializacion de la red
    spin = 1

    ! Magnetizacion inicial
    M = sum(spin)

    print *, "Magnetizacion inicial:", M

end program ising_convencional