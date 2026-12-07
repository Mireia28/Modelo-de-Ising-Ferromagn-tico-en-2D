!=======================================================================
! Programa COMPARACION
!   Barrido en temperatura con los TRES metodos y los mismos (H, L, K):
!     - MC estandar                (mc_estandar, el de Mireia)
!     - n-fold way, tiempo discreto  (eq. 44, exacto)
!     - n-fold way, tiempo continuo  (eq. 49, aproximado)
!   Sirve para:
!     F2  validacion: <tau> de los tres metodos deben coincidir
!     F4  eficiencia: CPU por escape de cada metodo frente a 1/T
!     F5  Arrhenius a T baja (solo n-fold way, donde el estandar no llega)
!     F11 tiempo discreto frente a continuo
!
! Uso:   comparacion [H] [L] [K] [Tmax] [Tmin] [nT] [Tmin_estandar]
!   ej.  comparacion -3 10 1000 0.35 0.15 9 0.15   (valores por defecto)
! Las temperaturas van de Tmax a Tmin en nT pasos iguales.
! El MC estandar solo se ejecuta para T >= Tmin_estandar (a T menor
! tardaria demasiado); por debajo solo se usa el n-fold way.
! Orden de magnitud del coste del estandar con H = -3, L = 10:
!   <tau> ~ e^{2/T}/N MCSS  ->  T = 0.15: segundos; T = 0.1: horas.
!
! Salida (en la carpeta Resultados/, que hay que crear antes):
!   comparacion_L<L>_H<H>_K<K>.csv  -> una fila por temperatura
!   tau_<metodo>_L<L>_H<H>_T<T>.dat -> tau de cada escape, con
!       metodo = estandar, nfold, nfold_continuo
!=======================================================================
program comparacion
    use parametros
    use red
    use mc_estandar
    use clases
    use nfold
    use utilidades
    implicit none

    real(dp), allocatable :: tiempos(:)
    real(dp) :: Tmax, Tmin, Tmin_estandar, cpu, media, desv, error
    integer  :: nT, it, u
    character(len=100) :: nombre

    H = -3.0_dp;  L = 10;  K = 1000
    Tmax = 0.35_dp;  Tmin = 0.15_dp;  nT = 9;  Tmin_estandar = 0.15_dp
    call leer_argumentos()
    N = L*L

    call iniciar_aleatorios(semilla)
    call crear_red()
    call test_vecinos()
    allocate(tiempos(K))

    write(nombre, '("comparacion_L",i0,"_H",f5.2,"_K",i0,".csv")') L, H, K
    call abrir_csv(nombre, 'Temperatura;' // &
        'tau_est;err_est;Dtau/tau_est;CPU_esc_est;' // &
        'tau_nfd;err_nfd;Dtau/tau_nfd;CPU_esc_nfd;' // &
        'tau_nfc;err_nfc;Dtau/tau_nfc;CPU_esc_nfc', u)

    print '(a,f6.2,a,i0,a,i0)', ' Comparacion de metodos con H = ', H, ', L = ', L, ', K = ', K
    print '(a)', '                       <tau> (MCSS)      error   Dtau/<tau>  CPU/escape (s)'

    do it = 1, nT
        if (nT > 1) then
            T = Tmax - (it - 1)*(Tmax - Tmin)/(nT - 1)
        else
            T = Tmax
        end if
        print '(a,f6.3)', ' T =', T
        write(u, '(es16.8)', advance='no') T

        ! MC estandar (solo si no es demasiado lento)
        if (T >= Tmin_estandar - 1.0e-9_dp) then
            call serie_escapes(tiempos, cpu)
            call una_linea('   estandar        ', 'estandar')
        else
            write(u, '(a)', advance='no') ';;;;'
            print '(a)', '   estandar          (no se ejecuta: T < Tmin_estandar)'
        end if

        ! n-fold way, tiempo discreto
        tiempo_nfold = 'discreto'
        call serie_escapes_nfold(tiempos, cpu)
        call una_linea('   n-fold discreto ', 'nfold')

        ! n-fold way, tiempo continuo
        tiempo_nfold = 'continuo'
        call serie_escapes_nfold(tiempos, cpu)
        call una_linea('   n-fold continuo ', 'nfold_continuo')

        write(u, *)
        flush(u)
    end do

    close(u)
    print '(a)', ' Simulaciones finalizadas correctamente'

contains

    !-------------------------------------------------------------------
    ! Estadistica de la serie que acaba de terminar: la escribe en
    ! pantalla y en el CSV, y guarda los tau de cada escape.
    !-------------------------------------------------------------------
    subroutine una_linea(etiqueta, metodo)
        character(len=*), intent(in) :: etiqueta, metodo

        call estadistica(tiempos, media, desv, error)
        call guardar_tiempos(metodo, tiempos)
        write(u, '(4(";",es16.8))', advance='no') media, error, desv/media, cpu/K
        print '(a,es12.4,a,es9.2,f10.3,es14.3)', etiqueta, media, ' +-', error, &
              desv/media, cpu/K
    end subroutine una_linea

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) H;             end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) L;             end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) K;             end if
        if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) Tmax;          end if
        if (nargs >= 5) then; call get_command_argument(5, arg); read(arg, *) Tmin;          end if
        if (nargs >= 6) then; call get_command_argument(6, arg); read(arg, *) nT;            end if
        if (nargs >= 7) then; call get_command_argument(7, arg); read(arg, *) Tmin_estandar; end if

        if (K < 2)  stop 'ERROR: hace falta K >= 2 para la estadistica'
        if (nT < 1) stop 'ERROR: hace falta nT >= 1'
        if (H >= 0.0_dp) stop 'ERROR: el campo tiene que ser negativo'
    end subroutine leer_argumentos

end program comparacion
