
program estudio_tamano

    implicit none

    ! Parametros del modelo
    integer :: L, N   !ahora no es un parametro, sino una variable
    real(8), parameter :: J = 1.0d0
    real(8) :: H, T

    ! Variables del sistema
    integer, allocatable :: spin(:,:)
    integer :: M
    integer :: ix, iy
    integer :: ixp, ixm, iyp, iym
    integer :: vecinos

    ! Variables reales
    real(8) :: rx, ry, r
    real(8) :: deltaE, P

    ! Variables temporales
    integer(8) :: intentos
    real(8) :: tau

    ! Variables estadisticas
    integer, parameter :: K = 1000
    integer :: simulacion
    real(8) :: tiempos(K)
    real(8) :: tau_media
    real(8) :: desviacion, incertidumbre

    ! Tamanos de la red
    integer, parameter :: NL = 9
    integer :: il

    integer :: tamanos(NL) = (/ &
        4, 6, 8, 10, 12, 16, 20, 24, 32 /)

    ! Tiempo de CPU
    real(8) :: cpu_inicio, cpu_final, tiempo_cpu

    ! Temperatura y campo magnetico fijos
    T = 1.5d0
    H = -1.0d0

    ! Inicializacion del generador aleatorio
    call random_seed()

    ! Apertura del archivo de resultados
    open(unit=10, file='Resultados/tamano_K1000.csv', &
         status='replace', action='write', decimal='comma')

    ! Cabecera del archivo
    write(10,'(A)') 'L;N;Tiempo_medio;Incertidumbre;Tiempo_CPU'

    ! Bucle de tamanos de la red
    do il = 1, NL

        L = tamanos(il)
        N = L*L

        ! Reserva de memoria
        allocate(spin(L,L))

        print *, "Simulando red de tamano:", L, "x", L

        call cpu_time(cpu_inicio)

        ! Bucle de simulaciones
        do simulacion = 1, K

            ! Inicializacion del sistema
            spin = 1
            M = sum(spin)
            intentos = 0

            ! Evolucion del sistema
            do while (M > 0)

                ! Seleccion aleatoria de un espin
                call random_number(rx)
                call random_number(ry)

                ix = int(rx*L) + 1
                iy = int(ry*L) + 1

                ! Condiciones periodicas
                ixp = modulo(ix,L) + 1
                ixm = modulo(ix-2,L) + 1

                iyp = modulo(iy,L) + 1
                iym = modulo(iy-2,L) + 1

                ! Suma de los primeros vecinos
                vecinos = spin(ixp,iy) + spin(ixm,iy) + &
                          spin(ix,iyp) + spin(ix,iym)

                ! Variacion de energia
                deltaE = 2.0d0*spin(ix,iy)*(J*vecinos + H)

                ! Probabilidad de Glauber
                P = 1.0d0/(1.0d0 + exp(deltaE/T))

                ! Aceptacion o rechazo
                call random_number(r)

                if (r < P) then

                    M = M - 2*spin(ix,iy)
                    spin(ix,iy) = -spin(ix,iy)

                end if

                ! Actualizacion del tiempo
                intentos = intentos + 1

            end do

            ! Tiempo de escape en MCSS
            tau = real(intentos,8)/N

            tiempos(simulacion) = tau

        end do

        ! Tiempo de CPU
        call cpu_time(cpu_final)
        tiempo_cpu = cpu_final - cpu_inicio

        ! Calculos estadisticos
        tau_media = sum(tiempos)/K

        desviacion = sqrt(sum((tiempos-tau_media)**2)/(K-1))

        incertidumbre = desviacion/sqrt(real(K,8))

        ! Guardar resultados
        write(10,'(I6,";",I8,";",ES16.8,";",ES16.8,";",ES16.8)') &
            L, N, tau_media, incertidumbre, tiempo_cpu

        flush(10)

        ! Liberacion de memoria
        deallocate(spin)

    end do

    close(10)

    print *, "Simulaciones finalizadas correctamente"

end program estudio_tamano
