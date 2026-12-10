!=======================================================================
! Modulo UTILIDADES
!   Herramientas comunes a todos los programas (MC estandar y n-fold way):
!     - iniciar_aleatorios: siembra el generador una sola vez
!     - estadistica:        <tau>, Delta_tau y error de la media
!     - guardar_tiempos:    tau de cada escape en Resultados/
!     - abrir_csv:          abre un fichero resumen en Resultados/
!=======================================================================
module utilidades
    use parametros
    implicit none

    character(len=*), parameter :: carpeta = 'Resultados/'

contains

    !-------------------------------------------------------------------
    ! Siembra el generador UNA SOLA VEZ con una semilla fija:
    ! los resultados son reproducibles y la secuencia no se reinicia.
    !-------------------------------------------------------------------
    subroutine iniciar_aleatorios(s)
        integer, intent(in) :: s
        integer :: n, i
        integer, allocatable :: sem(:)

        call random_seed(size=n)
        allocate(sem(n))
        sem = [(s + 37*i, i = 0, n - 1)]
        call random_seed(put=sem)
    end subroutine iniciar_aleatorios

    !-------------------------------------------------------------------
    ! Estadistica de una muestra de tiempos de escape x(1:K)
    !   media = <tau>
    !   desv  = Delta_tau = sqrt(<tau^2> - <tau>^2)  (desviacion tipica:
    !           propiedad fisica, ~<tau> en SD y << <tau> en MD)
    !   error = desv/sqrt(K)                        (error de <tau>)
    !-------------------------------------------------------------------
    subroutine estadistica(x, media, desv, error)
        real(dp), intent(in)  :: x(:)
        real(dp), intent(out) :: media, desv, error
        integer :: m

        m     = size(x)
        media = sum(x)/m
        desv  = sqrt(sum((x - media)**2)/(m - 1))
        error = desv/sqrt(real(m, dp))
    end subroutine estadistica

    !-------------------------------------------------------------------
    ! Guarda el tau de cada escape (para histogramas y para la fraccion
    ! de sistemas que aun no han escapado). El nombre lleva los
    ! parametros y la cabecera los repite:
    !   Resultados/tau_<metodo>_L<L>_H<H>_T<T><sufijo>.dat
    ! El sufijo es opcional (comparacion pone '_s<semilla>' para que
    ! las series con distintas semillas no se sobrescriban).
    !-------------------------------------------------------------------
    subroutine guardar_tiempos(metodo, tiempos, sufijo)
        character(len=*), intent(in)           :: metodo
        real(dp),         intent(in)           :: tiempos(:)
        character(len=*), intent(in), optional :: sufijo
        character(len=150) :: fichero
        character(len=30)  :: suf
        integer :: u, ios

        suf = ''
        if (present(sufijo)) suf = sufijo

        write(fichero, '(a,"tau_",a,"_L",i0,"_H",f5.2,"_T",f5.3,a,".dat")') &
              carpeta, trim(metodo), L, H, T, trim(suf)
        open(newunit=u, file=trim(fichero), status='replace', &
             action='write', iostat=ios)
        if (ios /= 0) stop 'ERROR: no se puede escribir. Crea la carpeta Resultados/'

        write(u, '(a,a,a,i0,a,f6.3,a,f7.4,a,i0,a,i0)') '# metodo=', trim(metodo), &
              '  L=', L, '  H=', H, '  T=', T, '  K=', size(tiempos), '  semilla=', semilla
        write(u, '(a)') '# tau (MCSS) de cada escape'
        write(u, '(es22.14)') tiempos
        close(u)
    end subroutine guardar_tiempos

    !-------------------------------------------------------------------
    ! Abre Resultados/<nombre> para el resumen de un estudio y escribe
    ! la cabecera. Formato: separador ';' y coma decimal (se abre
    ! directamente en Excel; en Python: read_csv(f, sep=';', decimal=',')).
    !-------------------------------------------------------------------
    subroutine abrir_csv(nombre, cabecera, u)
        character(len=*), intent(in)  :: nombre, cabecera
        integer,          intent(out) :: u
        integer :: ios

        open(newunit=u, file=carpeta//trim(nombre), status='replace', &
             action='write', decimal='comma', iostat=ios)
        if (ios /= 0) stop 'ERROR: no se puede escribir. Crea la carpeta Resultados/'
        write(u, '(a)') cabecera
    end subroutine abrir_csv

end module utilidades
