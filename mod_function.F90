module mod_Function
    use precis
    implicit none
    
contains
    
    FUNCTION ncos2(x,n)
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: x
        INTEGER,   INTENT(IN) :: n
        REAL(prec) :: ncos2

        ncos2 = cos(n*x(1))*cos(n*x(2))

    END FUNCTION


    FUNCTION parabol(x,n)
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: x
        INTEGER,   INTENT(IN) :: n
        REAL(prec) :: parabol

        parabol = x(1)**2 *x(2)**2

    END FUNCTION

end module mod_Function