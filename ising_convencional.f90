program ising_convencional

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
    real(8) :: rx, ry
    integer :: ixp, ixm, iyp, iym
    integer :: vecinos
    real(8) :: deltaE, P, r, tau
    integer(8):: intentos

! Variables estadisticas
    integer, parameter :: K = 1000
    integer :: simulacion
    real(8) :: tiempos(K)
    real(8) :: tau_media, desviacion, incertidumbre

! Variables para medir el coste computacional
    real(8) :: cpu_inicio, cpu_final, tiempo_cpu

! Valores iniciales
    H = -1.0d0
    T = 1.5d0


!Cálculo del CPU time
    call cpu_time(cpu_inicio)

! Inicializacion del generador de numeros aleatorios
    call random_seed()
    
!Bucle para calcular el tiempo de escape para K simulaciones independientes
    do simulacion = 1, K
    ! Inicializacion de la red
    spin = 1
    M = sum(spin)
    intentos = 0
    

    !BUCLE HASTA QUE LA MAGNETIZACIÓN SEA CERO

        do while (M>0)

      

        ! Generacion de numeros aleatorios
        call random_number(rx)
        call random_number(ry)

        ! Seleccion aleatoria de un espin
        ix = int(rx*L) + 1
        iy = int(ry*L) + 1

        ! Condiciones periodicas de contorno
        ixp = modulo(ix,L) + 1
        ixm = modulo(ix-2,L) + 1

        iyp = modulo(iy,L) + 1
        iym = modulo(iy-2,L) + 1

        ! Suma de los cuatro primeros vecinos
        vecinos = spin(ixp,iy) + spin(ixm,iy) + &
                spin(ix,iyp) + spin(ix,iym)


        ! Cálculo de la variación de energía (invertir spin aleatorio)
        deltaE= 2.0d0 *spin(ix,iy)*(J*vecinos +H)
    

        ! Probabilidad de inversion de Glauber
        P = 1.0d0 / (1.0d0 + exp(deltaE/T))


        ! Numero aleatorio para aceptar o rechazar
        call random_number(r)

        if (r < P) then

        M = M - 2*spin(ix,iy)
        spin(ix,iy) = -spin(ix,iy)

        end if
        
        
        intentos= intentos +1
        end do
    
        tau = real(intentos,8)/N !tiempo de escape (unidades MCSS pasos de montecarlo por espin)

        tiempos(simulacion) = tau

    end do

    call cpu_time(cpu_final)

    tiempo_cpu = cpu_final - cpu_inicio


    print*, "Tamaño de la red:", L, "x", L
    print*, "Campo externo:", H
    print*, "Temperatura:", T
    print*, "Número de simulaciones:", K


    tau_media = sum(tiempos)/K
    print *, "Tiempo de escape promedio:", tau_media, "MCSS"
    desviacion = sqrt(sum((tiempos-tau_media)**2)/(K-1))

    incertidumbre = desviacion/sqrt(real(K,8))
    print *, "Incertidumbre del valor medio:", incertidumbre
    print *, "Tiempo de CPU:", tiempo_cpu, " segundos"
    print *, "Tiempo de CPU promedio por simulación:", tiempo_cpu/K, " segundos"
end program ising_convencional