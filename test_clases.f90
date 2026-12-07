!=======================================================================
! Programa TEST_CLASES  (fases 2 y 3 del n-fold way)
!   Comprueba el modulo clases y muestra que contiene.
!
! Uso:   test_clases [T] [H] [L] [nvolteos]
!   ej.  test_clases 0.2 -3 10 5000   (valores por defecto)
!
! Escribe por pantalla:
!   1. la tabla de las 10 clases con su probabilidad de volteo p_c
!   2. el resultado del test (incremental = recalculado, sum n_c = N,
!      LOC(LOOK(i), LOOC(i)) = i)
!   3. las poblaciones n_c tras unos volteos de ejemplo y las listas
!      LOC de las clases ocupadas, con la posicion (x, y) de cada espin
!   4. que elegir_espin elige todos los espines de una clase con la
!      misma probabilidad
!   5. Q10 = (1/N) sum n_c p_c para la red llena de +1 y el tiempo
!      medio de espera hasta el primer volteo que se deduce de el
! Para guardarlo en un fichero:  ./test_clases > Resultados/test_clases.txt
!=======================================================================
program test_clases
    use parametros
    use red
    use utilidades
    use clases
    implicit none

    integer, parameter :: nsorteos = 100000
    integer  :: nvolteos, c, M, v, i, jl, cmax
    integer, allocatable :: veces(:)
    real(dp) :: r, Q10
    character(len=2) :: flecha

    T = 0.2_dp;  H = -3.0_dp;  L = 10;  nvolteos = 5000
    call leer_argumentos()
    N = L*L

    call iniciar_aleatorios(semilla)
    call crear_red()
    call test_vecinos()
    call tabla_clases()

    ! 1. Tabla de clases ------------------------------------------------
    print '(a,f6.3,a,f6.2,a,i0,a,a)', ' T = ', T, '   H = ', H, '   L = ', L, &
          '   dinamica = ', trim(dinamica)
    print '(a)', ' clase  espin  vecinos+   p_c (prob. de volteo)'
    do c = 1, nclases
        if (c <= 5) then
            flecha = '+1'
            print '(i5,5x,a,i8,6x,es12.4)', c, flecha, 5 - c, p(c)
        else
            flecha = '-1'
            print '(i5,5x,a,i8,6x,es12.4)', c, flecha, 10 - c, p(c)
        end if
    end do

    ! 2. Test --------------------------------------------------------
    call comprobar_clases(nvolteos)
    print '(/,a,i0,a)', ' Test superado: ', nvolteos, ' volteos al azar'
    print '(a)', '   - clases incrementales = recalculadas, sum(n_c) = N'
    print '(a)', '   - LOC(LOOK(i), LOOC(i)) = i para todos los espines'

    ! 3. Ejemplo de poblaciones y listas -----------------------------------
    spin = 1;  M = N
    call iniciar_clases()
    print '(/,a)', ' Poblaciones n_c (clases 1..10):'
    print '(a,10i5,a,i0)', '  todos +1          :', n_clase, '   M = ', M
    do v = 1, 3
        call random_number(r)
        i = int(r*N) + 1
        call voltear(i, M)
        print '(a,i0,a,10i5,a,i0)', '  tras voltear ', v, ' esp.:', n_clase, '   M = ', M
    end do

    print '(/,a)', ' Listas LOC de las clases ocupadas (salvo la 1), espin i = (x,y):'
    do c = 2, nclases
        if (n_clase(c) == 0) cycle
        write(*, '(a,i2,a)', advance='no') '  clase ', c, ':'
        do jl = 1, n_clase(c)
            i = loc(jl, c)
            write(*, '(a,i0,a,i0,a)', advance='no') ' (', modulo(i - 1, L) + 1, ',', (i - 1)/L + 1, ')'
        end do
        print *
    end do

    ! 4. elegir_espin es uniforme dentro de una clase ----------------------
    cmax = maxloc(n_clase(2:), 1) + 1          ! la clase mas poblada salvo la 1
    allocate(veces(n_clase(cmax)))
    veces = 0
    do v = 1, nsorteos
        i = elegir_espin(cmax)
        veces(look(i)) = veces(look(i)) + 1
    end do
    print '(/,a,i0,a,i0,a,i0,a)', ' elegir_espin(', cmax, ') ', nsorteos, &
          ' veces entre sus ', n_clase(cmax), ' espines:'
    print '(a,*(i7))', '  veces elegido:', veces
    print '(a,f9.1,a,f7.1,a)', '  esperado     : ', real(nsorteos, dp)/n_clase(cmax), &
          ' cada uno (+- ', sqrt(real(nsorteos, dp)/n_clase(cmax)), ' de ruido)'

    ! 5. Q10 con la red llena de +1 --------------------------------------
    spin = 1;  M = N
    call iniciar_clases()
    Q10 = sum(n_clase*p)/N
    print '(/,a,es12.4)', ' Q10 = (1/N) sum n_c p_c (todos +1) = ', Q10
    print '(a,es12.4,a)', ' Espera media hasta el 1er volteo: 1/(N Q10) = ', &
          1.0_dp/(N*Q10), ' MCSS'

contains

    subroutine leer_argumentos()
        character(len=32) :: arg
        integer :: nargs

        nargs = command_argument_count()
        if (nargs >= 1) then; call get_command_argument(1, arg); read(arg, *) T;        end if
        if (nargs >= 2) then; call get_command_argument(2, arg); read(arg, *) H;        end if
        if (nargs >= 3) then; call get_command_argument(3, arg); read(arg, *) L;        end if
        if (nargs >= 4) then; call get_command_argument(4, arg); read(arg, *) nvolteos; end if
    end subroutine leer_argumentos

end program test_clases
