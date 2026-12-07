!=======================================================================
! Modulo NFOLD
!   n-fold way (Bortz, Kalos y Lebowitz, 1975) para el escape del estado
!   metaestable (cond-mat/0109182, sec. 5.2, eqs. 42-49).
!
!   Idea: a T baja el MC estandar rechaza casi todos los intentos de
!   volteo. El n-fold way no hace los intentos rechazados: en cada paso
!     1. decide CUAL es el proximo espin que se voltea (con la
!        probabilidad correcta) y lo voltea siempre;
!     2. calcula CUANTOS intentos del MC estandar habria costado llegar
!        a ese volteo, y los suma al reloj.
!   La dinamica es la misma que la del MC estandar (mismos <tau>), pero
!   cada paso del programa es un volteo real.
!
!   Un paso, con n_c espines en la clase c y probabilidades p_c:
!     - Q_c = (1/N) sum_{c'=1..c} n_c' p_c'                       (eq. 42)
!       Q10 = probabilidad de que un intento del MC estandar voltee
!             algun espin.
!     - Tiempo hasta el volteo, en intentos (mcs). Dos versiones:
!         discreto  (exacto):  m  = floor( ln(r) / ln(1 - Q10) ) + 1  (eq. 44)
!         continuo  (aprox.):  dt = -ln(r) / Q10                      (eq. 49)
!       Son iguales cuando Q10 << 1 (T baja). En MCSS: dividir entre N.
!     - Clase del volteo: la c con Q_{c-1} <= r' Q10 < Q_c          (eq. 45)
!       (la clase c sale con probabilidad n_c p_c / sum n p)
!     - Espin: uno al azar de la clase c (elegir_espin) y se voltea.
!
!   Contenido:
!     tiempo_nfold        : 'discreto' (por defecto) o 'continuo'
!     escape_nfold        : un escape, devuelve tau en MCSS
!     serie_escapes_nfold : K escapes, devuelve los K tau y la CPU
!=======================================================================
module nfold
    use parametros
    use red
    use clases
    implicit none

    character(len=10) :: tiempo_nfold = 'discreto'   ! 'discreto' o 'continuo'

contains

    !-------------------------------------------------------------------
    ! Un escape con el n-fold way: desde todos +1 hasta M <= 0.
    ! Devuelve tau en MCSS (misma unidad que el MC estandar).
    !-------------------------------------------------------------------
    subroutine escape_nfold(tau)
        real(dp), intent(out) :: tau
        real(dp) :: Q(0:nclases), Q10, t, r, ln1mQ
        integer  :: M, c, i

        spin = 1
        M    = N
        call iniciar_clases()             ! n_1 = N, resto 0
        t    = 0.0_dp                     ! tiempo en intentos (mcs), real:
                                          ! a T baja no cabe en un entero

        do while (M > 0)
            ! Q_c acumuladas (eq. 42)
            Q(0) = 0.0_dp
            do c = 1, nclases
                Q(c) = Q(c-1) + n_clase(c)*p(c)/N
            end do
            Q10 = Q(nclases)
            if (Q10 <= 0.0_dp) stop 'ERROR escape_nfold: Q10 = 0 (T demasiado baja)'

            ! Tiempo hasta el proximo volteo. r en (0,1] para el logaritmo.
            call random_number(r)
            r = 1.0_dp - r
            select case (trim(tiempo_nfold))
            case ('discreto')                                 ! eq. 44
                if (Q10 >= 1.0_dp) then
                    t = t + 1.0_dp                            ! se voltea seguro
                else
                    ! ln(1 - Q10): si Q10 es diminuto, 1 - Q10 = 1 en doble
                    ! precision y el logaritmo daria 0. Se usa la serie.
                    if (Q10 < 1.0e-8_dp) then
                        ln1mQ = -Q10 - 0.5_dp*Q10**2
                    else
                        ln1mQ = log(1.0_dp - Q10)
                    end if
                    t = t + aint(log(r)/ln1mQ) + 1.0_dp       ! aint = parte entera
                end if
            case ('continuo')                                 ! eq. 49
                t = t - log(r)/Q10
            case default
                stop 'ERROR: tiempo_nfold desconocido (discreto o continuo)'
            end select

            ! Clase del volteo (eq. 45): la c con Q(c-1) <= r*Q10 < Q(c)
            call random_number(r)
            r = r*Q10
            do c = 1, nclases
                if (r < Q(c)) exit
            end do
            if (c > nclases) c = nclases      ! solo por redondeo, por si acaso
            do while (n_clase(c) == 0)        ! (idem: nunca una clase vacia)
                c = c - 1
            end do

            ! Se voltea uno de sus espines, elegido al azar
            i = elegir_espin(c)
            call voltear(i, M)
        end do

        tau = t/N                         ! intentos -> MCSS
    end subroutine escape_nfold

    !-------------------------------------------------------------------
    ! Serie de K escapes con los T, H, L actuales (misma interfaz que
    ! serie_escapes del MC estandar). Recalcula antes las p_c.
    !-------------------------------------------------------------------
    subroutine serie_escapes_nfold(tiempos, tiempo_cpu)
        real(dp), intent(out) :: tiempos(:)
        real(dp), intent(out) :: tiempo_cpu
        real(dp) :: t0, t1
        integer  :: n_esc

        call tabla_clases()

        call cpu_time(t0)
        do n_esc = 1, size(tiempos)
            call escape_nfold(tiempos(n_esc))
        end do
        call cpu_time(t1)
        tiempo_cpu = t1 - t0
    end subroutine serie_escapes_nfold

end module nfold
