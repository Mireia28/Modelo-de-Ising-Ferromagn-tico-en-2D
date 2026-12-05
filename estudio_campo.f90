
program estudio_campo

    implicit none

    ! Parametros del modelo
    integer, parameter :: L = 10
    integer, parameter :: N = L*L
    real(8), parameter :: J = 1.0d0
    real(8) :: H, T

    ! Variables del sistema
    integer :: spin(L,L)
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

    ! Campos magneticos del estudio
    integer, parameter :: NH = 10
    integer :: ih

    real(8) :: campos(NH) = (/ &
        -3.0d0, -2.5d0, -2.25d0, -2.0d0, -1.75d0, &
        -1.5d0, -1.25d0, -1.0d0, -0.75d0, -0.5d0 /)

    ! Tiempo de CPU
    real(8) :: cpu_inicio, cpu_final, tiempo_cpu

    ! Temperatura fija
    T = 1.5d0

    ! Inicializacion del generador aleatorio
    call random_seed()

    ! Apertura del archivo de resultados
    open(unit=10, file='Resultados/campo_K1000.csv', &
         status='replace', action='write', decimal='comma')

    ! Cabecera del archivo
    write(10,'(A)') 'Campo;Tiempo_medio;Incertidumbre;Tiempo_CPU'

    ! Bucle de campos magneticos
    do ih = 1, NH

        H = campos(ih)

        print *, "Simulando campo magnetico:", H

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

                ! Condiciones periodicas de contorno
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

                ! Aceptacion o rechazo del cambio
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

            ! Almacenamiento del tiempo de escape
            tiempos(simulacion) = tau

        end do

        ! Calculo del tiempo de CPU
        call cpu_time(cpu_final)
        tiempo_cpu = cpu_final - cpu_inicio

        ! Tiempo medio de escape
        tau_media = sum(tiempos)/K

        ! Desviacion tipica muestral
        desviacion = sqrt(sum((tiempos-tau_media)**2)/(K-1))

        ! Incertidumbre del valor medio
        incertidumbre = desviacion/sqrt(real(K,8))

        ! Guardar los resultados en el archivo CSV
        write(10,'(ES16.8,";",ES16.8,";",ES16.8,";",ES16.8)') &
            H, tau_media, incertidumbre, tiempo_cpu

        ! Guardar los datos inmediatamente
        flush(10)

    end do

    ! Cerrar el archivo
    close(10)

    print *, "Simulaciones finalizadas correctamente"

end program estudio_campo
