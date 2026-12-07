module parametros
    implicit none

    integer, parameter :: dp = kind(1.d0)      ! doble precision

    real(dp), parameter :: J = 1.0_dp          ! acoplamiento ferromagnetico

    integer  :: L = 10                         ! lado de la red
    integer  :: N = 100                        ! numero de espines, N = L*L
    real(dp) :: H = -3.0_dp                    ! campo externo (H < 0)
    real(dp) :: T = 0.2_dp                     ! temperatura (T < Tc = 2.269)
    integer  :: K = 1000                       ! numero de escapes independientes
    integer  :: semilla = 12345                ! semilla del generador aleatorio
    character(len=10) :: dinamica = 'glauber'  ! 'glauber' o 'metropolis'

end module parametros
