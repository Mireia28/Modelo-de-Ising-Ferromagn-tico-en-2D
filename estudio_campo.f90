program estudio_campo
    use parametros
    use red
    use mc_estandar
    use utilidades
    implicit none

    real(dp), allocatable :: tiempos(:), campos(:)
    real(dp) :: Hmin, Hmax, tiempo_cpu, media, desv, error
    integer  :: nH, ih, u
    character(len=100) :: nombre

    ! Valores por defecto (los del estudio original de Mireia)
    T = 1.5_dp;  L = 10;  K = 1000
    nH = 0                          ! 0 = usar la lista de Mireia
    call leer_argumentos()
    N = L*L

    if (nH == 0) then
        campos = [-3.0_dp, -2.5_dp, -2.25_dp, -2.0_dp, -1.75_dp, &
                  -1.5_dp, -1.25_dp, -1.0_dp, -0.75_dp, -0.5_dp]
    else if (nH == 1) then
        campos = [Hmin]
    else
        campos = [(Hmin + (ih - 1)*(Hmax - Hmin)/(nH - 1), ih = 1, nH)]
    end if

    call iniciar_aleatorios(semilla)
    call crear_red()
    call test_vecinos()
    allocate(tiempos(K))

    write(nombre, '("campo_L",i0,"_T",f5.3,"_K",i0,".csv")') L, T, K
    call abrir_csv(nombre, 'Campo;Tiempo_medio;Incertidumbre;Delta_tau;' // &
                   'Delta_tau/Tiempo_medio;Tiempo_CPU;CPU_por_escape', u)

    print '(a,f6.3,a,i0,a,i0)', ' Barrido en H con T = ', T, ', L = ', L, ', K = ', K

    do ih = 1, size(campos)
        H = campos(ih)
        if (H >= 0.0_dp) stop 'ERROR: el campo tiene que ser negativo'

        call serie_escapes(tiempos, tiempo_cpu)
        call estadistica(tiempos, media, desv, error)
        call guardar_tiempos('estandar', tiempos)

        write(u, '(es16.8,6(";",es16.8))') &
              H, media, error, desv, desv/media, tiempo_cpu, tiempo_cpu/K
        flush(u)

        print '(a,f6.2,a,es11.4,a,es9.2,a,f6.3,a,f8.3,a)', &
              ' H =', H, '   <tau> =', media, ' +-', error, &
              '   Dtau/<tau> =', desv/media, '   CPU =', tiempo_cpu, ' s'
    end do

    close(u)
    print '(a)', ' Simulaciones finalizadas correctamente'

contains

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) T;    end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) L;    end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) K;    end if
        if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) Hmin; end if
        if (nargs >= 5) then; call get_command_argument(5, arg); read(arg, *) Hmax; end if
        if (nargs >= 6) then; call get_command_argument(6, arg); read(arg, *) nH;   end if

        if (K < 2) stop 'ERROR: hace falta K >= 2 para la estadistica'
        if (nargs >= 4 .and. nargs < 6) &
            stop 'ERROR: si das Hmin, da tambien Hmax y nH'
        if (nargs >= 6 .and. nH < 1) stop 'ERROR: hace falta nH >= 1'
    end subroutine leer_argumentos

end program estudio_campo
