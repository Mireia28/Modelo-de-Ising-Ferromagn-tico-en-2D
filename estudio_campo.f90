!=======================================================================
! Programa ESTUDIO_CAMPO
!   Tiempo de escape <tau> en funcion del campo H, con T y L fijos.
!   K escapes para cada campo, con el MC estandar (Glauber) o con el
!   n-fold way (tiempo discreto). Los dos dan el mismo <tau>; el n-fold
!   way hace falta a T baja, donde el estandar tardaria demasiado.
!
! Uso:   estudio_campo [T] [L] [K] [Hmin] [Hmax] [nH] [metodo]
!   ej.  estudio_campo 1.5 10 1000 -3 -0.5 11              (MC estandar)
!        estudio_campo 0.4 10 1000 -2.8 -0.9 20 nfold      (F9, T baja)
! Los campos van de Hmin a Hmax en nH pasos iguales.
! metodo = estandar (por defecto) o nfold.
! Sin argumentos usa la lista original de Mireia (T = 1.5, L = 10):
!   H = -3, -2.5, -2.25, -2, -1.75, -1.5, -1.25, -1, -0.75, -0.5
!
! Salida (en la carpeta Resultados/, que hay que crear antes):
!   campo_L<L>_T<T>_K<K>.csv         -> una fila por campo (estandar)
!   campo_nfold_L<L>_T<T>_K<K>.csv   -> una fila por campo (n-fold way)
!   tau_<metodo>_L<L>_H<H>_T<T>.dat  -> tau de cada escape
!
! Que se espera ver:
!   - <tau> crece muy deprisa al bajar |H| (la barrera crece)
!   - en el regimen de una gota (SD), <tau> ~ exp(Gamma(H)/T) con
!       Gamma(H) = 8 J lc - 2|H| (lc^2 - lc + 1),   lc = ceil(2J/|H|)
!     El nucleo critico (lado lc) cambia en |H| = 2J/n (2, 1, 2/3, ...),
!     y ahi cambia la pendiente de T ln<tau> frente a |H|.
!   - esto solo se ve por debajo del spinodal dinamico
!     T_DSp = (4 - |H|)/(1.5 ln L - 0.82). Con L = 10 y T = 1.5 todos
!     los campos estan por encima (regimen MD / campo fuerte): por eso
!     para verlo hace falta T ~ 0.4 y el n-fold way.
!=======================================================================
program estudio_campo
    use parametros
    use red
    use mc_estandar
    use clases
    use nfold
    use utilidades
    implicit none

    real(dp), allocatable :: tiempos(:), campos(:)
    real(dp) :: Hmin, Hmax, tiempo_cpu, media, desv, error
    integer  :: nH, ih, u
    character(len=100) :: nombre
    character(len=10)  :: metodo

    ! Valores por defecto (los del estudio original de Mireia)
    T = 1.5_dp;  L = 10;  K = 1000
    nH = 0                          ! 0 = usar la lista de Mireia
    metodo = 'estandar'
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

    if (metodo == 'estandar') then
        write(nombre, '("campo_L",i0,"_T",f5.3,"_K",i0,".csv")') L, T, K
    else
        write(nombre, '("campo_nfold_L",i0,"_T",f5.3,"_K",i0,".csv")') L, T, K
        tiempo_nfold = 'discreto'
    end if
    call abrir_csv(nombre, 'Campo;Tiempo_medio;Incertidumbre;Delta_tau;' // &
                   'Delta_tau/Tiempo_medio;Tiempo_CPU;CPU_por_escape', u)

    print '(a,a,a,f6.3,a,i0,a,i0)', ' Barrido en H (', trim(metodo), ') con T = ', T, &
          ', L = ', L, ', K = ', K

    do ih = 1, size(campos)
        H = campos(ih)
        if (H >= 0.0_dp) stop 'ERROR: el campo tiene que ser negativo'

        if (metodo == 'estandar') then
            call serie_escapes(tiempos, tiempo_cpu)
        else
            call serie_escapes_nfold(tiempos, tiempo_cpu)
        end if
        call estadistica(tiempos, media, desv, error)
        call guardar_tiempos(trim(metodo), tiempos)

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
        if (nargs >= 7) then; call get_command_argument(7, metodo);                 end if

        if (K < 2) stop 'ERROR: hace falta K >= 2 para la estadistica'
        if (nargs >= 4 .and. nargs < 6) &
            stop 'ERROR: si das Hmin, da tambien Hmax y nH'
        if (nargs >= 6 .and. nH < 1) stop 'ERROR: hace falta nH >= 1'
        if (metodo /= 'estandar' .and. metodo /= 'nfold') &
            stop 'ERROR: metodo tiene que ser estandar o nfold'
    end subroutine leer_argumentos

end program estudio_campo
