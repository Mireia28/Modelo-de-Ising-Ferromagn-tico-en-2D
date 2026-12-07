program estudio_tamano
    use parametros
    use red
    use mc_estandar
    use utilidades
    implicit none

    real(dp), allocatable :: tiempos(:)
    integer,  allocatable :: tamanos(:)
    real(dp) :: tiempo_cpu, media, desv, error
    integer  :: il, u
    character(len=100) :: nombre

    ! Valores por defecto (los del estudio original de Mireia)
    T = 1.5_dp;  H = -1.0_dp;  K = 1000
    tamanos = [4, 6, 8, 10, 12, 16, 20, 24, 32]
    call leer_argumentos()

    call iniciar_aleatorios(semilla)
    allocate(tiempos(K))

    write(nombre, '("tamano_H",f5.2,"_T",f5.3,"_K",i0,".csv")') H, T, K
    call abrir_csv(nombre, 'L;N;Tiempo_medio;Incertidumbre;Delta_tau;' // &
                   'Delta_tau/Tiempo_medio;Tiempo_CPU;CPU_por_escape', u)

    print '(a,f6.3,a,f6.2,a,i0)', ' Barrido en L con T = ', T, ', H = ', H, ', K = ', K

    do il = 1, size(tamanos)
        ! nueva red: hay que rehacer la tabla de vecinos
        L = tamanos(il)
        N = L*L
        call crear_red()
        call test_vecinos()

        call serie_escapes(tiempos, tiempo_cpu)
        call estadistica(tiempos, media, desv, error)
        call guardar_tiempos('estandar', tiempos)

        write(u, '(i0,";",i0,6(";",es16.8))') &
              L, N, media, error, desv, desv/media, tiempo_cpu, tiempo_cpu/K
        flush(u)

        print '(a,i4,a,es11.4,a,es9.2,a,f6.3,a,f8.3,a)', &
              ' L =', L, '   <tau> =', media, ' +-', error, &
              '   Dtau/<tau> =', desv/media, '   CPU =', tiempo_cpu, ' s'
    end do

    close(u)
    print '(a)', ' Simulaciones finalizadas correctamente'

contains

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs, i

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) T; end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) H; end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) K; end if
        if (nargs >= 4) then
            deallocate(tamanos)
            allocate(tamanos(nargs - 3))
            do i = 4, nargs
                call get_command_argument(i, arg)
                read(arg, *) tamanos(i - 3)
            end do
        end if

        if (K < 2) stop 'ERROR: hace falta K >= 2 para la estadistica'
    end subroutine leer_argumentos

end program estudio_tamano
