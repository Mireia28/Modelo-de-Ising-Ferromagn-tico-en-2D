!=======================================================================
! Modulo MC_ESTANDAR
!   Montecarlo estandar (cond-mat/0109182, sec. 5.1) para el escape del
!   estado metaestable:
!     1. se parte de todos los espines +1 (M = N) con H < 0;
!     2. en cada paso se elige un espin AL AZAR y se voltea con la
!        probabilidad de Glauber o de Metropolis;
!     3. se para la primera vez que M <= 0.
!   tau = (numero de pasos) / N, en MCSS.
!
!   Contenido:
!     tabla_probabilidades : prob(s, nv) para los T, H y dinamica actuales
!     paso_mc              : UN intento de volteo (el unico sitio donde
!                            esta la regla de Montecarlo)
!     escape               : un escape completo, devuelve tau
!     serie_escapes        : K escapes, devuelve los K tau y la CPU
!=======================================================================
module mc_estandar
    use parametros
    use red
    implicit none

    ! prob(s, nv): probabilidad de voltear un espin de valor s cuya suma
    ! de vecinos es nv. Solo hay 2 x 5 = 10 casos posibles (son las 10
    ! clases del n-fold way), asi que se calculan una sola vez.
    real(dp) :: prob(-1:1, -4:4)

contains

    !-------------------------------------------------------------------
    ! Tabla de probabilidades de volteo para los T, H y dinamica actuales
    !   Energia: E = -J sum_<ij> s_i s_j - H sum_i s_i
    !   Voltear s_i:  dE = 2 s_i (J nv + H)
    !-------------------------------------------------------------------
    subroutine tabla_probabilidades()
        integer  :: s, nv
        real(dp) :: x, e

        prob = 0.0_dp
        do s = -1, 1, 2
            do nv = -4, 4, 2
                x = 2.0_dp*s*(J*nv + H)/T           ! dE / T

                select case (trim(dinamica))
                case ('glauber')
                    ! p = 1/(1+e^x), escrito de forma que no desborde
                    ! cuando x es muy grande (T muy baja)
                    if (x > 0.0_dp) then
                        e = exp(-x)
                        prob(s, nv) = e/(1.0_dp + e)
                    else
                        prob(s, nv) = 1.0_dp/(1.0_dp + exp(x))
                    end if
                case ('metropolis')
                    prob(s, nv) = min(1.0_dp, exp(-x))
                case default
                    stop 'ERROR: dinamica desconocida (glauber o metropolis)'
                end select
            end do
        end do
    end subroutine tabla_probabilidades

    !-------------------------------------------------------------------
    ! Un paso de Montecarlo: se elige un espin al azar y se intenta
    ! voltear. Si se voltea, se actualiza la magnetizacion M.
    ! Lo usan escape (aqui) y evolucion_temporal (trayectorias M(t)).
    !-------------------------------------------------------------------
    subroutine paso_mc(M)
        integer, intent(inout) :: M
        integer  :: i
        real(dp) :: r

        ! espin elegido al azar (random_number da r en [0,1))
        call random_number(r)
        i = int(r*N) + 1

        ! aceptar o rechazar el volteo
        call random_number(r)
        if (r < prob(spin(i), suma_vecinos(i))) then
            spin(i) = -spin(i)
            M = M + 2*spin(i)
        end if
    end subroutine paso_mc

    !-------------------------------------------------------------------
    ! Un escape: desde todos +1 hasta M <= 0. Devuelve tau en MCSS.
    !-------------------------------------------------------------------
    subroutine escape(tau)
        real(dp), intent(out) :: tau
        integer(8) :: pasos
        integer    :: M

        spin  = 1
        M     = N
        pasos = 0

        do while (M > 0)
            call paso_mc(M)
            pasos = pasos + 1
        end do

        tau = real(pasos, dp)/N
    end subroutine escape

    !-------------------------------------------------------------------
    ! Serie de K escapes independientes con los T, H, L actuales.
    ! Recalcula antes la tabla de probabilidades (dependen de T y H),
    ! asi ningun estudio puede olvidarse de hacerlo.
    ! Devuelve los K tiempos de escape y el tiempo de CPU total (s).
    !-------------------------------------------------------------------
    subroutine serie_escapes(tiempos, tiempo_cpu)
        real(dp), intent(out) :: tiempos(:)
        real(dp), intent(out) :: tiempo_cpu
        real(dp) :: t0, t1
        integer  :: n_esc

        call tabla_probabilidades()

        call cpu_time(t0)
        do n_esc = 1, size(tiempos)
            call escape(tiempos(n_esc))
        end do
        call cpu_time(t1)
        tiempo_cpu = t1 - t0
    end subroutine serie_escapes

end module mc_estandar
