!=======================================================================
! Programa ESTUDIO_TEMPERATURA
!   Tiempo de escape <tau> en funcion de la temperatura T, con H y L
!   fijos. Montecarlo estandar (Glauber). K escapes para cada T.
!
! Uso:   estudio_temperatura [H] [L] [K] [Tmax] [Tmin] [nT]
!   ej.  estudio_temperatura -1 10 1000 2.2 0.8 15   (valores por defecto)
! Las temperaturas van de Tmax a Tmin en nT pasos iguales.
!
! Salida (en la carpeta Resultados/, que hay que crear antes):
!   temperatura_L<L>_H<H>_K<K>.csv  -> una fila por temperatura
!   tau_estandar_L<L>_H<H>_T<T>.dat -> tau de cada escape
!
! Que se espera ver (ver planning):
!   - T baja (regimen de una gota, SD): ln<tau> recta frente a 1/T con
!     pendiente Gamma (= 10 para H = -1) y Delta_tau/<tau> ~ 1
!   - T alta (muchas gotas, MD): pendiente ~ Gamma/3, Delta_tau/<tau> << 1
!   - cambio de regimen cerca del spinodal dinamico T_DSp(L)
!=======================================================================
program estudio_temperatura
    use parametros
    use red
    use mc_estandar
    use utilidades
    implicit none

    real(dp), allocatable :: tiempos(:)
    real(dp) :: Tmax, Tmin, tiempo_cpu, media, desv, error
    integer  :: nT, it, u
    character(len=100) :: nombre

    ! Valores por defecto (los del estudio original de Mireia)
    H = -1.0_dp;  L = 10;  K = 1000
    Tmax = 2.2_dp;  Tmin = 0.8_dp;  nT = 15
    call leer_argumentos()
    N = L*L

    call iniciar_aleatorios(semilla)
    call crear_red()
    call test_vecinos()
    allocate(tiempos(K))

    write(nombre, '("temperatura_L",i0,"_H",f5.2,"_K",i0,".csv")') L, H, K
    call abrir_csv(nombre, 'Temperatura;Tiempo_medio;Incertidumbre;Delta_tau;' // &
                   'Delta_tau/Tiempo_medio;Tiempo_CPU;CPU_por_escape', u)

    print '(a,f6.2,a,i0,a,i0)', ' Barrido en T con H = ', H, ', L = ', L, ', K = ', K

    do it = 1, nT
        if (nT > 1) then
            T = Tmax - (it - 1)*(Tmax - Tmin)/(nT - 1)
        else
            T = Tmax
        end if

        call serie_escapes(tiempos, tiempo_cpu)
        call estadistica(tiempos, media, desv, error)
        call guardar_tiempos('estandar', tiempos)

        write(u, '(es16.8,6(";",es16.8))') &
              T, media, error, desv, desv/media, tiempo_cpu, tiempo_cpu/K
        flush(u)

        print '(a,f6.3,a,es11.4,a,es9.2,a,f6.3,a,f8.3,a)', &
              ' T =', T, '   <tau> =', media, ' +-', error, &
              '   Dtau/<tau> =', desv/media, '   CPU =', tiempo_cpu, ' s'
    end do

    close(u)
    print '(a)', ' Simulaciones finalizadas correctamente'

contains

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) H;    end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) L;    end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) K;    end if
        if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) Tmax; end if
        if (nargs >= 5) then; call get_command_argument(5, arg); read(arg, *) Tmin; end if
        if (nargs >= 6) then; call get_command_argument(6, arg); read(arg, *) nT;   end if

        if (K < 2)  stop 'ERROR: hace falta K >= 2 para la estadistica'
        if (nT < 1) stop 'ERROR: hace falta nT >= 1'
    end subroutine leer_argumentos

end program estudio_temperatura
