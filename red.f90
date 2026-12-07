!=======================================================================
! Modulo RED
!   Red cuadrada L x L con condiciones de contorno periodicas, guardada
!   como un vector 1D de N espines (como en cond-mat/0109182):
!       i = x + (y-1)*L ,   x, y = 1..L
!   La tabla vec(4,N) guarda los 4 primeros vecinos de cada espin. Se
!   calcula una sola vez, asi no hay que aplicar condiciones periodicas
!   en cada paso de Montecarlo.
!   Este modulo es comun al Montecarlo estandar y al n-fold way.
!=======================================================================
module red
    use parametros
    implicit none

    integer, allocatable :: spin(:)      ! spin(i) = +1 o -1
    integer, allocatable :: vec(:,:)     ! vec(1:4, i) = vecinos de i

contains

    !-------------------------------------------------------------------
    ! Indice 1D del espin en la posicion (x, y)
    !-------------------------------------------------------------------
    pure integer function indice(x, y)
        integer, intent(in) :: x, y
        indice = x + (y - 1)*L
    end function indice

    !-------------------------------------------------------------------
    ! Reserva memoria y construye la tabla de vecinos (periodica)
    !-------------------------------------------------------------------
    subroutine crear_red()
        integer :: x, y, i

        if (L < 3) stop 'ERROR: hace falta L >= 3 para tener 4 vecinos distintos'

        if (allocated(spin)) deallocate(spin, vec)
        allocate(spin(N), vec(4, N))

        do y = 1, L
            do x = 1, L
                i = indice(x, y)
                vec(1, i) = indice(modulo(x, L) + 1, y)      ! derecha
                vec(2, i) = indice(modulo(x - 2, L) + 1, y)  ! izquierda
                vec(3, i) = indice(x, modulo(y, L) + 1)      ! arriba
                vec(4, i) = indice(x, modulo(y - 2, L) + 1)  ! abajo
            end do
        end do
    end subroutine crear_red

    !-------------------------------------------------------------------
    ! Suma de los 4 primeros vecinos del espin i (vale -4,-2,0,2,4)
    !-------------------------------------------------------------------
    integer function suma_vecinos(i)
        integer, intent(in) :: i
        suma_vecinos = spin(vec(1, i)) + spin(vec(2, i)) &
                     + spin(vec(3, i)) + spin(vec(4, i))
    end function suma_vecinos

    !-------------------------------------------------------------------
    ! Test de la tabla de vecinos:
    !   - cada espin tiene 4 vecinos distintos y distintos de el mismo
    !   - la relacion es simetrica: si j es vecino de i, i es vecino de j
    !-------------------------------------------------------------------
    subroutine test_vecinos()
        integer :: i, a, b
        logical :: ok

        ok = .true.
        do i = 1, N
            do a = 1, 4
                if (vec(a, i) == i) ok = .false.
                do b = a + 1, 4
                    if (vec(a, i) == vec(b, i)) ok = .false.
                end do
                if (count(vec(:, vec(a, i)) == i) /= 1) ok = .false.
            end do
        end do

        if (.not. ok) stop 'ERROR: la tabla de vecinos esta mal construida'
    end subroutine test_vecinos

end module red
