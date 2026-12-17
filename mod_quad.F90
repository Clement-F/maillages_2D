
MODULE mod_quad

    use mod_mesh

    IMPLICIT NONE

    INTEGER :: Nb_quad ! nb de point/poids de quad par Tri
    REAL(prec), DIMENSION(:), ALLOCATABLE :: quad_weight
    REAL(prec), DIMENSION(:,:), ALLOCATABLE :: quad_ver


CONTAINS

    FUNCTION Quad_Mesh(Msh,fct,opt)
        IMPLICIT NONE
        TYPE(Mesh) :: Msh
        REAL(prec) :: Quad_Mesh 
        INTEGER, INTENT(IN) :: opt

        INTERFACE
        FUNCTION fct(YY,opt)
            USE precis
            REAL(prec), DIMENSION(2),INTENT(IN) :: YY
            INTEGER,   INTENT(IN) :: opt
            REAL(prec) :: fct
        END FUNCTION fct
        END INTERFACE

        TYPE(Cell) :: iCell
        INTEGER :: i

        Quad_Mesh = 0._prec
        DO i=1,Msh%Nb_Cell
            iCell = Msh%Cells(i)
            Quad_Mesh = Quad_Mesh + Quad_Poly(iCell,fct,opt)
        END DO

    END FUNCTION Quad_Mesh

    FUNCTION Quad_Poly(iCell, fct,opt)
        IMPLICIT NONE
        TYPE(Cell), INTENT(IN) :: iCell
        REAL(prec) :: Quad_Poly 
        INTEGER, INTENT(IN) :: opt

        INTERFACE
        FUNCTION fct(YY,opt)
            USE precis
            REAL(prec), DIMENSION(2),INTENT(IN) :: YY
            INTEGER,   INTENT(IN) :: opt
            REAL(prec) :: fct
        END FUNCTION fct
        END INTERFACE

        TYPE(Cell) :: iTri
        REAL(prec), DIMENSION(2) :: A,B,C, qVer
        INTEGER :: i
        

        ! CALL OUT_CELL(iCell)
        ! IF(iCell%NbSom == 3) THEN; Quad_Poly = Quad_Tri(iCell,fct,opt); Return; END IF

        ! ALLOCATE(iTri%Coord(3,2))

        ! Quad_Poly = 0._prec
        ! DO i=1,iCell%NbSom
        !     iTri%NbSom = 3
        !     iTri%Coord(1,:) = iCell%StarCenter(:)
        !     iTri%Coord(2,:) = iCell%Coord(i,:)
        !     iTri%Coord(3,:) = iCell%Coord(mod(i,iCell%NbSom)+1,:)
        !     A = iTri%Coord(1,:); B = iTri%Coord(2,:); C = iTri%Coord(3,:)
        !     iTri%Surface = abs(Signed_Surface(A,B,C))

        !     Quad_Poly = Quad_Poly + Quad_Tri(iTri,fct,opt)
        ! END DO

        Quad_Poly = 0._prec
        DO i=1,iCell%Nb_Quad
        qVer = iCell%Quad_Ver(i,:)
        Quad_Poly = Quad_Poly+ iCell%Quad_Wei(i)*Fct(qVer,opt)
        END DO

    END FUNCTION Quad_Poly

    FUNCTION Quad_Tri(iTri, fct,opt)
        IMPLICIT NONE
        TYPE(Cell), INTENT(IN) :: iTri
        REAL(prec) :: Quad_Tri 
        INTEGER, INTENT(IN) :: opt
        REAL(prec), DIMENSION(2) :: quadpi

        INTERFACE
        FUNCTION fct(YY,opt)
            USE precis
            REAL(prec), DIMENSION(2),INTENT(IN) :: YY
            INTEGER,   INTENT(IN) :: opt
            REAL(prec) :: fct
        END FUNCTION fct
        END INTERFACE

        INTEGER :: i
        REAL(prec), DIMENSION(2) :: Coord_phy

        ! CALL OUT_CELL(iTri)
        
        IF(iTri%NbSom .GT. 3) STOP "Triangle not Triangling, Quad_Tri"

        Quad_Tri = 0._prec
        DO i =1,Nb_quad
            quadpi = quad_ver(i,1:2)
            Coord_phy = Cannon_to_phy(iTri,quadpi)
            Quad_Tri = Quad_Tri + quad_weight(i)*fct(Coord_phy,opt)
        END DO
        
    END FUNCTION Quad_Tri

    FUNCTION Quad_Tri_Cannon(fct,opt)
        IMPLICIT NONE
        REAL(prec) :: Quad_Tri_Cannon 
        INTEGER, INTENT(IN) :: opt

        INTERFACE
        FUNCTION fct(YY,opt)
            USE precis
            REAL(prec), DIMENSION(2),INTENT(IN) :: YY
            INTEGER,   INTENT(IN) :: opt
            REAL(prec) :: fct
        END FUNCTION fct
        END INTERFACE

        INTEGER :: i

        Quad_Tri_Cannon = 0._prec
        DO i =1,Nb_quad
            Quad_Tri_Cannon = Quad_Tri_Cannon + quad_weight(i)*fct(quad_ver(i,1:2),opt)
        END DO
        
    END FUNCTION Quad_Tri_Cannon

    FUNCTION Cannon_to_phy(iTri,Coord)
        IMPLICIT NONE
        TYPE(Cell) :: iTri
        REAL(prec), DIMENSION(2) :: Coord, Cannon_to_phy
        REAL(prec), DIMENSION(3) :: Bary

        Bary = Coord_Bary((/0._prec,0._prec/),(/1._prec,0._prec/),(/0._prec,1._prec/),Coord)
        Cannon_to_phy = MATMUL(Bary(:),iTri%Coord(1:3,:))

    END FUNCTION Cannon_to_phy

    FUNCTION Phy_To_Canon(iTri,Coord)
        IMPLICIT NONE
        TYPE(Cell) :: iTri
        REAL(prec), DIMENSION(2) :: Coord, Phy_To_Canon
        REAL(prec), DIMENSION(3) :: Bary

        Bary = Coord_Bary(iTri%Coord(1,:),iTri%Coord(2,:),iTri%Coord(3,:),Coord)
        Phy_To_Canon(1) = Bary(2);  Phy_To_Canon(2) = Bary(3); 

    END FUNCTION Phy_To_Canon

    SUBROUTINE Quad_init(Msh)
        IMPLICIT NONE
        TYPE(Mesh) :: Msh
        TYPE(Cell) :: iCell, jTri
        INTEGER :: i,j, nTri, k
        REAL(prec), DIMENSION(2) :: A,B,C, qver

        IF(.NOT. ALLOCATED(Quad_weight)) CALL Quad_Meth_init

        ALLOCATE(jTri%Coord(3,2))

        DO i=1,Msh%Nb_Cell
            iCell = Msh%Cells(i)
            
            IF(iCell%NbSom .GT. 3) THEN

            nTri = iCell%NbSom
            iCell%Nb_Quad = Nb_quad*nTri
            ALLOCATE(iCell%Quad_Wei(Nb_quad*nTri), iCell%Quad_Ver(Nb_quad*nTri,2))

            DO j=1,nTri
                jTri%NbSom = 3
                jTri%Coord(1,:) = iCell%StarCenter(:)
                jTri%Coord(2,:) = iCell%Coord(j,:)
                jTri%Coord(3,:) = iCell%Coord(mod(j,iCell%NbSom)+1,:)
                A = jTri%Coord(1,:); B = jTri%Coord(2,:); C = jTri%Coord(3,:)
                jTri%Surface = abs(Signed_Surface(A,B,C))

                DO k=(j-1)*Nb_Quad+1,j*Nb_Quad
                iCell%Quad_Wei(k)     = quad_weight(mod(k,Nb_Quad)+1)*jTri%Surface
                qVer = quad_ver(mod(k,Nb_Quad)+1,:)
                iCell%Quad_Ver(k,:)   = Cannon_to_phy(jTri,qVer)
                END DO
            END DO
            ELSE

            nTri = 1
            iCell%Nb_Quad = Nb_quad*nTri
            ALLOCATE(iCell%Quad_Wei(Nb_quad*nTri), iCell%Quad_Ver(Nb_quad*nTri,2))

            DO k=1,Nb_Quad
            iCell%Quad_Wei(k)     = quad_weight(k)  *iCell%Surface
            qVer = quad_ver(k,:)
            iCell%Quad_Ver(k,:)   = Cannon_to_phy(iCell,qVer)
            END DO
        
            END IF
            Msh%Cells(i) = iCell
        END DO
    END SUBROUTINE Quad_init

    SUBROUTINE Quad_Meth_init
        SELECT Case(order_quad)

        CASE(1) 
        Nb_Quad = 1  
        ALLOCATE(Quad_weight(1),Quad_Ver(1,2) )  
        Quad_weight = 1
        Quad_Ver(1,:) = (/1._prec/3,1._prec/3/)

        CASE(2) 
        Nb_Quad = 3  
        ALLOCATE(Quad_weight(Nb_Quad),Quad_Ver(Nb_Quad,2) )  

        Quad_weight = 1._prec/3
        Quad_Ver(1,:) = (/1._prec/2 ,0._prec  /)
        Quad_Ver(2,:) = (/1._prec/2 ,1._prec/2/)
        Quad_Ver(3,:) = (/0._prec   ,1._prec/2/)

        CASE(4)
        Nb_Quad = 4
        ALLOCATE(Quad_weight(Nb_Quad),Quad_Ver(Nb_Quad,2) ) 

        Quad_weight     = 25._prec/48
        Quad_weight(1)  = -9._prec/16

        Quad_Ver(1,:) = (/1._prec/3,1._prec/3/)
        Quad_Ver(2,:) = (/1._prec/5,1._prec/5/)
        Quad_Ver(3,:) = (/3._prec/5,1._prec/5/)
        Quad_Ver(4,:) = (/1._prec/5,3._prec/5/)


        CASE DEFAULT
        WRITE(*,*) "PROBLEM IN quad initation",order_quad
        STOP
        END SELECT
    END SUBROUTINE Quad_Meth_init

    

END MODULE Mod_Quad