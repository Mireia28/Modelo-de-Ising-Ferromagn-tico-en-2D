!=======================================================================
! Programa ISING_CONVENCIONAL
!   Tiempo de escape del estado metaestable para UNA sola combinacion
!   (T, H, L): K escapes con el Montecarlo estandar.
!   Sirve para pruebas rapidas; los barridos estan en estudio_*.f90.
!
! Uso:   ising_convencional [T] [H] [L] [K] [dinamica] [semilla]
!   ej.  ising_convencional 1.5 -1 10 1000 glauber 12345
! Sin argumentos usa los valores originales de Mireia:
!   T = 1.5, H = -1, L = 10, K = 1000, Glauber.
!
! Salida: resumen por pantalla y el tau de cada escape en
!   Resultados/tau_<dinamica>_L<L>_H<H>_T<T>.dat
!=======================================================================
program ising_convencional
    use parametros
    use red
    use mc_estandar
    use utilidades
    implicit none

    real(dp), allocatable :: tiempos(:)
    real(dp) :: tiempo_cpu, media, desv, error

    ! Valores por defecto (los originales de Mireia)
    T = 1.5_dp;  H = -1.0_dp;  L = 10;  K = 1000
    call leer_argumentos()
    N = L*L

    call iniciar_aleatorios(semilla)
    call crear_red()
    call test_vecinos()

    allocate(tiempos(K))
    call serie_escapes(tiempos, tiempo_cpu)
    call estadistica(tiempos, media, desv, error)
    call guardar_tiempos(dinamica, tiempos)

    print '(a)',          '------------------------------------------------'
    print '(a,i0,a,i0)',  ' Red: ', L, ' x ', L
    print '(a,f8.3)',     ' Campo H        : ', H
    print '(a,f8.4)',     ' Temperatura T  : ', T
    print '(a,a)',        ' Dinamica       : ', trim(dinamica)
    print '(a,i0)',       ' Escapes K      : ', K
    print '(a,es12.4,a,es10.2)', ' <tau> (MCSS)   : ', media, ' +- ', error
    print '(a,f8.3)',     ' Delta_tau/<tau>: ', desv/media
    print '(a,f10.4,a)',  ' CPU total      : ', tiempo_cpu, ' s'
    print '(a,es12.4,a)', ' CPU por escape : ', tiempo_cpu/K, ' s'
    ! Para 2 < |H| < 4 el nucleo critico es un solo espin volteado; en el
    ! regimen de una gota (SD) se espera <tau> ~ 1/(N * p1), con p1 la
    ! probabilidad de voltear un espin + rodeado de 4 vecinos +.
    if (abs(H) > 2.0_dp .and. abs(H) < 4.0_dp) &
        print '(a,es12.4)', ' Estimacion SD 1/(N p1): ', 1.0_dp/(N*prob(1, 4))
    print '(a)',          '------------------------------------------------'

contains

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) T;       end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) H;       end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) L;       end if
        if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) K;       end if
        if (nargs >= 5) then; call get_command_argument(5, dinamica);                  end if
        if (nargs >= 6) then; call get_command_argument(6, arg); read(arg, *) semilla; end if

        if (K < 2) stop 'ERROR: hace falta K >= 2 para la estadistica'
    end subroutine leer_argumentos

end program ising_convencional
