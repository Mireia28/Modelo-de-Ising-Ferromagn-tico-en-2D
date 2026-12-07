!=======================================================================
! Modulo CLASES
!   Clasificacion de los espines en las 10 clases del n-fold way
!   (cond-mat/0109182, sec. 5.2, tabla 1) y listas para elegir
!   rapidamente un espin al azar dentro de una clase.
!
!   La probabilidad de volteo de un espin solo depende de:
!     - su orientacion (arriba o abajo)
!     - cuantos de sus 4 vecinos estan arriba (nup = 0..4)
!   Hay 2 x 5 = 10 combinaciones = 10 clases:
!
!     clase | espin | vecinos arriba     clase | espin | vecinos arriba
!       1   |  +1   |      4               6   |  -1   |      4
!       2   |  +1   |      3               7   |  -1   |      3
!       3   |  +1   |      2               8   |  -1   |      2
!       4   |  +1   |      1               9   |  -1   |      1
!       5   |  +1   |      0              10   |  -1   |      0
!
!   Es decir:  clase = 5 - nup  (espin +1)   y   clase = 10 - nup  (espin -1)
!   con nup = (suma de los 4 vecinos + 4)/2.
!
!   Ejemplo:        +
!                +  [+]  -        espin central +1, suma vecinos = 2
!                   +             nup = 3  ->  clase 5 - 3 = 2
!
!   Al voltear el espin i (regla del articulo):
!     - el propio espin cambia de clase en +5 (si pasa de +1 a -1)
!       o en -5 (si pasa de -1 a +1);
!     - cada uno de sus 4 vecinos gana o pierde un vecino arriba:
!       su clase cambia en +1 (si i pasa a -1) o en -1 (si i pasa a +1).
!   Asi solo se tocan 5 espines por volteo, no los N.
!
!   Estructuras de datos (nombres del articulo entre parentesis):
!     n_clase(c)  (NNCLS) : cuantos espines hay en la clase c
!     loc(j, c)   (LOC)   : lista de los espines de la clase c; solo las
!                           posiciones j = 1..n_clase(c) estan en uso y
!                           el orden dentro de la lista no importa
!     look(i)     (LOOK)  : posicion del espin i dentro de su lista
!     cls(i)      (LOOC)  : clase del espin i
!   Siempre se cumple  loc(look(i), cls(i)) = i.
!   Elegir un espin al azar de la clase c: j al azar en 1..n_clase(c)
!   e i = loc(j, c). Cuesta lo mismo sea cual sea el tamano de la red.
!
!   Contenido:
!     clase(i)          : clase del espin i calculada desde cero
!     tabla_clases      : p(1:10), probabilidad de volteo de cada clase
!     iniciar_clases    : clasifica todos los espines (al empezar)
!     voltear(i, M)     : voltea el espin i y actualiza clases, listas y M
!     elegir_espin(c)   : un espin al azar de la clase c
!     comprobar_clases  : test de todo lo anterior
!=======================================================================
module clases
    use parametros
    use red
    use mc_estandar, only: prob, tabla_probabilidades
    implicit none

    integer,  parameter   :: nclases = 10
    integer               :: n_clase(nclases)  ! NNCLS: espines en cada clase
    integer,  allocatable :: loc(:,:)          ! LOC(j, c): espines de la clase c
    integer,  allocatable :: look(:)           ! LOOK(i): posicion de i en su lista
    integer,  allocatable :: cls(:)            ! LOOC(i): clase del espin i
    real(dp)              :: p(nclases)        ! probabilidad de volteo de cada clase

contains

    !-------------------------------------------------------------------
    ! Clase del espin i, calculada desde cero a partir de la red
    !-------------------------------------------------------------------
    integer function clase(i)
        integer, intent(in) :: i
        integer :: nup

        nup = (suma_vecinos(i) + 4)/2        ! vecinos arriba (0..4)
        if (spin(i) == 1) then
            clase = 5 - nup
        else
            clase = 10 - nup
        end if
    end function clase

    !-------------------------------------------------------------------
    ! p(c) para los T, H y dinamica actuales. Se toman de la tabla
    ! prob(s, nv) del Montecarlo estandar: asi los dos metodos usan
    ! EXACTAMENTE las mismas probabilidades.
    !   clase c = 1..5  -> s = +1, nup = 5 - c
    !   clase c = 6..10 -> s = -1, nup = 10 - c
    !   suma de vecinos nv = 2*nup - 4
    !-------------------------------------------------------------------
    subroutine tabla_clases()
        integer :: c, nup

        call tabla_probabilidades()
        do c = 1, 5
            nup = 5 - c
            p(c) = prob(1, 2*nup - 4)
        end do
        do c = 6, 10
            nup = 10 - c
            p(c) = prob(-1, 2*nup - 4)
        end do
    end subroutine tabla_clases

    !-------------------------------------------------------------------
    ! Clasifica todos los espines de la configuracion actual y construye
    ! las listas. Con todos +1: n_1 = N, loc(:,1) = 1..N y el resto vacio.
    !-------------------------------------------------------------------
    subroutine iniciar_clases()
        integer :: i

        if (allocated(cls)) then
            if (size(cls) /= N) deallocate(cls, look, loc)
        end if
        if (.not. allocated(cls)) allocate(cls(N), look(N), loc(N, nclases))

        n_clase = 0
        do i = 1, N
            call poner(i, clase(i))
        end do
    end subroutine iniciar_clases

    !-------------------------------------------------------------------
    ! Voltea el espin i y actualiza de forma incremental la clase de i,
    ! la de sus 4 vecinos, las listas y la magnetizacion M.
    !-------------------------------------------------------------------
    subroutine voltear(i, M)
        integer, intent(in)    :: i
        integer, intent(inout) :: M
        integer :: a, jv, salto_i, salto_vec

        if (spin(i) == 1) then        ! +1 -> -1
            salto_i   = +5
            salto_vec = +1            ! los vecinos pierden un vecino arriba
        else                          ! -1 -> +1
            salto_i   = -5
            salto_vec = -1            ! los vecinos ganan un vecino arriba
        end if

        spin(i) = -spin(i)
        M = M + 2*spin(i)

        call cambiar_clase(i, cls(i) + salto_i)
        do a = 1, 4
            jv = vec(a, i)
            call cambiar_clase(jv, cls(jv) + salto_vec)
        end do
    end subroutine voltear

    !-------------------------------------------------------------------
    ! Un espin elegido al azar (todos con la misma probabilidad) entre
    ! los n_clase(c) espines de la clase c. La clase no puede estar vacia.
    !-------------------------------------------------------------------
    integer function elegir_espin(c)
        integer, intent(in) :: c
        real(dp) :: r

        call random_number(r)                        ! r en [0,1)
        elegir_espin = loc(int(r*n_clase(c)) + 1, c)
    end function elegir_espin

    !-------------------------------------------------------------------
    ! Pasa el espin i a la clase "nueva": lo saca de su lista y lo
    ! pone al final de la lista nueva.
    !-------------------------------------------------------------------
    subroutine cambiar_clase(i, nueva)
        integer, intent(in) :: i, nueva

        call quitar(i)
        call poner(i, nueva)
    end subroutine cambiar_clase

    !-------------------------------------------------------------------
    ! Anade el espin i al final de la lista de la clase c
    !-------------------------------------------------------------------
    subroutine poner(i, c)
        integer, intent(in) :: i, c

        n_clase(c)          = n_clase(c) + 1
        loc(n_clase(c), c)  = i
        look(i)             = n_clase(c)
        cls(i)              = c
    end subroutine poner

    !-------------------------------------------------------------------
    ! Saca el espin i de la lista de su clase: el ultimo espin de esa
    ! lista ocupa el hueco que deja i y la lista se acorta en 1.
    ! (Si i ya era el ultimo, simplemente se acorta la lista.)
    !-------------------------------------------------------------------
    subroutine quitar(i)
        integer, intent(in) :: i
        integer :: c, hueco, ultimo

        c      = cls(i)
        hueco  = look(i)
        ultimo = loc(n_clase(c), c)

        loc(hueco, c) = ultimo
        look(ultimo)  = hueco
        n_clase(c)    = n_clase(c) - 1
    end subroutine quitar

    !-------------------------------------------------------------------
    ! Test: desde todos +1 se voltean nvolteos espines al azar con
    ! voltear() (incremental). Despues de cada volteo se comprueba:
    !   1. cls(i) = clase(i) para todos los espines (incremental = desde cero)
    !   2. loc(look(i), cls(i)) = i para todos los espines
    !   3. todos los espines de la lista de la clase c son de la clase c
    !      (asi ningun espin aparece en dos listas ni dos veces)
    !   4. sum(n_c) = N
    !   5. M = suma de los espines
    !   6. elegir_espin(c) devuelve un espin de la clase c
    ! Si algo falla, el programa se para con un mensaje de error.
    !-------------------------------------------------------------------
    subroutine comprobar_clases(nvolteos)
        integer, intent(in) :: nvolteos
        integer  :: v, i, c, jl, M
        real(dp) :: r

        spin = 1
        M    = N
        call iniciar_clases()
        if (n_clase(1) /= N) stop 'ERROR comprobar_clases: con todos +1 deberia ser n_1 = N'

        do v = 1, nvolteos
            call random_number(r)
            i = int(r*N) + 1
            call voltear(i, M)

            do i = 1, N
                if (cls(i) /= clase(i)) &
                    stop 'ERROR comprobar_clases: clase incremental /= clase recalculada'
                if (loc(look(i), cls(i)) /= i) &
                    stop 'ERROR comprobar_clases: LOC(LOOK(i), LOOC(i)) /= i'
            end do
            do c = 1, nclases
                do jl = 1, n_clase(c)
                    if (cls(loc(jl, c)) /= c) &
                        stop 'ERROR comprobar_clases: espin en la lista equivocada'
                end do
                if (n_clase(c) > 0) then
                    if (cls(elegir_espin(c)) /= c) &
                        stop 'ERROR comprobar_clases: elegir_espin da otra clase'
                end if
            end do
            if (sum(n_clase) /= N) stop 'ERROR comprobar_clases: sum(n_c) /= N'
            if (M /= sum(spin))    stop 'ERROR comprobar_clases: M /= suma de espines'
        end do
    end subroutine comprobar_clases

end module clases
