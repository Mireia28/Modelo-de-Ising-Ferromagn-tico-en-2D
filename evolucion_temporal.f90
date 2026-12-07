!=======================================================================
! Programa EVOLUCION_TEMPORAL
!   UNA realizacion del escape con el Montecarlo estandar, guardando la
!   magnetizacion M(t)/N y la configuracion completa de espines a lo
!   largo del tiempo (figura F1: trayectorias e instantaneas).
!
! Uso:   evolucion_temporal [T] [H] [L] [dinamica] [semilla]
!   ej.  evolucion_temporal 0.8 -1 10 glauber 12345   (valores por defecto)
! Para tener varias realizaciones con los mismos (T, H, L) basta con
! cambiar la semilla.
!
! Salida: Resultados/evolucion_L<L>_H<H>_T<T>_s<semilla>.dat
!   cada fila:  tiempo (MCSS)   M/N   espines s(x,y) (y rapido, x lento)
!
! Guardado adaptativo: mientras M/N > 0.9 (plateau metaestable) se
! guarda cada 10 MCSS; cuando empieza a caer, cada 1/4 de MCSS, para
! ver bien como crece la gota. Siempre se guarda el estado final.
!
! Que se espera ver:
!   - T baja (SD, una gota): plateau largo y caida brusca; en las
!     instantaneas aparece una sola gota que crece hasta llenar la red
!   - T alta (MD, muchas gotas): caida suave, muchas gotas a la vez
!=======================================================================
program evolucion_temporal
    use parametros
    use red
    use mc_estandar
    use utilidades
    implicit none

    integer(8) :: intentos, paso_lento, paso_rapido, paso_guardado
    integer    :: M, u, ios
    character(len=150) :: nombre_archivo

    ! Valores por defecto (los originales de Mireia)
    T = 0.8_dp;  H = -1.0_dp;  L = 10
    call leer_argumentos()
    N = L*L

    call iniciar_aleatorios(semilla)
    call crear_red()
    call test_vecinos()
    call tabla_probabilidades()

    ! Frecuencias de guardado (en intentos de volteo)
    paso_lento  = 10_8*N              ! cada 10 MCSS
    paso_rapido = max(1, N/4)         ! cada 1/4 MCSS

    write(nombre_archivo, '(a,"evolucion_L",i0,"_H",f5.2,"_T",f5.3,"_s",i0,".dat")') &
          carpeta, L, H, T, semilla
    open(newunit=u, file=trim(nombre_archivo), status='replace', &
         action='write', iostat=ios)
    if (ios /= 0) stop 'ERROR: no se puede escribir. Crea la carpeta Resultados/'

    write(u, '(a,i0,a,f6.3,a,f7.4,a,a,a,i0)') '# L=', L, '  H=', H, '  T=', T, &
          '  dinamica=', trim(dinamica), '  semilla=', semilla
    write(u, '(a)') '# Tiempo Magnetizacion_normalizada Espines'

    ! Estado inicial: todos +1
    spin     = 1
    M        = N
    intentos = 0
    call guardar_estado()

    ! Evolucion hasta que la magnetizacion se anula
    do while (M > 0)
        call paso_mc(M)
        intentos = intentos + 1

        if (real(M, dp)/N > 0.9_dp) then
            paso_guardado = paso_lento
        else
            paso_guardado = paso_rapido
        end if

        ! M <= 0 (y no M == 0) por si N es impar
        if (modulo(intentos, paso_guardado) == 0 .or. M <= 0) call guardar_estado()
    end do

    close(u)

    print '(a,i0,a,i0)',  ' Red             : ', L, ' x ', L
    print '(a,f8.4)',     ' Temperatura     : ', T
    print '(a,f8.3)',     ' Campo magnetico : ', H
    print '(a,i0)',       ' Magnetizacion final: ', M
    print '(a,i0)',       ' Numero de intentos : ', intentos
    print '(a,f14.4,a)',  ' Tiempo de escape   : ', real(intentos, dp)/N, ' MCSS'
    print '(a,a)',        ' Evolucion guardada en ', trim(nombre_archivo)

contains

    !-------------------------------------------------------------------
    ! Escribe una fila: tiempo (MCSS), M/N y los N espines.
    ! Mismo orden que el programa original: fila = x, columna = y.
    !-------------------------------------------------------------------
    subroutine guardar_estado()
        integer :: x, y

        write(u, '(f16.8,1x,f16.8,*(1x,i2))') &
              real(intentos, dp)/N, real(M, dp)/N, &
              ((spin(indice(x, y)), y = 1, L), x = 1, L)
    end subroutine guardar_estado

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) T;       end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) H;       end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) L;       end if
        if (nargs >= 4) then; call get_command_argument(4, dinamica);                  end if
        if (nargs >= 5) then; call get_command_argument(5, arg); read(arg, *) semilla; end if

        if (H >= 0.0_dp) stop 'ERROR: el campo tiene que ser negativo'
    end subroutine leer_argumentos

end program evolucion_temporal
