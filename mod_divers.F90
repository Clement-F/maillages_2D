!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!! MODULE CONTAINING DIFFERENT SECONDARY FUNCTIONS !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE mod_divers
  USE mod_var
  IMPLICIT NONE

    ! REAL(prec), parameter :: pi = 3.14159265358979323846264338327950288419716939937510582097494459230

CONTAINS

    FUNCTION Bin(Logical)
        !-----------------------------------------------------------
        !     Convert a logical value to an integer (1 for .TRUE., 0 for .FALSE.)
        !-----------------------------------------------------------
        IMPLICIT NONE
        LOGICAL, INTENT(IN) :: Logical
        INTEGER :: Bin

        IF(Logical) THEN
            Bin = 1
        ELSE
            Bin = 0
        END IF

    END FUNCTION Bin

    SUBROUTINE jump(kn,id)
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : INT(kn), INT(id)
        !-----------------------------------------------------------
        !   Skip 'kn' lines in the file with unit number 'id'
        !-----------------------------------------------------------
        IMPLICIT NONE

        INTEGER,INTENT(IN) :: kn,id
        INTEGER :: ij
        CHARACTER(LEN=1) :: ab

        DO ij=1,kn
        READ(id,*) ab
        ! print *,ab
        END DO

    END SUBROUTINE jump

    FUNCTION det(v1,v2,v3) 
        !-----------------------------------------------------------
        ! RETURN : Real
        ! ENTRY  : (2/3) (2/3)-DIM Real
        !-----------------------------------------------------------
        ! Deteminant de 2/3 vecteurs de taille 2/3
        !-----------------------------------------------------------
        IMPLICIT NONE

        REAL(prec),DIMENSION(:), INTENT(IN) ::v1,v2
        REAL(prec),DIMENSION(:), OPTIONAL, INTENT(IN) :: v3
        REAL(prec) :: det

        det = v1(1)*v2(2)-v1(2)*v2(1)
        IF(present(v3)) &
            & det = v1(1)*v2(2)*v3(3) + v1(2)*v2(3)*v3(1) + v1(3)*v2(1)*v3(2) &
            &     - v1(3)*v2(2)*v3(1) - v2(3)*v3(2)*v1(1) - v3(3)*v1(2)*v2(1)
    END FUNCTION det

    FUNCTION normalized(vect) 
        !-----------------------------------------------------------
        ! RETURN : 2-DIM Real
        ! ENTRY  : 2-DIM Real
        !----------------------------------------------------------
        ! normalise un vecteur de taille 2
        !-----------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: vect
        REAL(prec), DIMENSION(2) :: normalized

        normalized = vect/norm2(vect)
    END FUNCTION

    ! FUNCTION norm2(vect)    ! donne la norme d'un vecteur de taille 2
        !     IMPLICIT NONE
        !     REAL(prec), DIMENSION(2), INTENT(IN) :: vect
        !     REAL(prec) :: norm2
        !     norm2 = sqrt(vect(1)**2+vect(2)**2)
    ! END FUNCTION

    Function CheckIntersect(P1,P2, Q1,Q2)       
        !-------------------------------------------------------
        ! LOGICAL RETURN
        ! ENTRY : P1,P2,Q1,Q2 : 2-dimensional real
        !-------------------------------------------------------
        ! Check if the segment (P1,P2) intersects with the segment (Q1,Q2)
        !-------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2) :: P1,P2, Q1,Q2 !(Ax,Bx,Ay,By)
        REAL(prec) :: t,u
        REAL(prec) :: a,b,c,d, k1,k2, det
        LOGICAL  :: CheckIntersect

        CheckIntersect = .FALSE.

        a = P2(1) - P1(1); b = Q1(1) - Q2(1)
        c = P2(2) - P1(2); d = Q1(2) - Q2(2)
        k1= Q1(1) - P1(1); k2= Q1(2) - P1(2)

        det = a*d -b*c

        IF(abs(det) .LT. eps0) THEN 
            CheckIntersect = .FALSE.
            RETURN
        END IF

        t = (k1*d - k2*b)/det;       
        u = (k2*a - k1*c)/det
        ! print *, "det=",det," a=",a," b=",b," c=",c," d=",d
        ! print *, "t=",t," u=",u
        ! print *, -eps0 .LT. t ,t .LT. 1+eps0, -eps0 .LT. u , u .LT. 1+eps0
        IF(( eps0 .LT. t .AND. t .LT. 1-eps0) .AND. (eps0 .LT. u .AND. u .LT. 1-eps0) ) CheckIntersect = .TRUE.

    END Function CheckIntersect

    Function Intersect(P1,P2, Q1,Q2)       
        !-------------------------------------------------------
        ! 2-DIM real RETURN
        ! ENTRY : P1,P2,Q1,Q2 : 2-dimensional real
        !-------------------------------------------------------
        ! IF intersects, return the intersection point
        !-------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2) :: Intersect
        REAL(prec), DIMENSION(2) :: P1,P2, Q1,Q2 !(Ax,Bx,Ay,By)
        REAL(prec) :: t,u
        REAL(prec) :: a,b,c,d, k1,k2, det
        LOGICAL  :: CheckIntersect

        CheckIntersect = .FALSE.

        a = P2(1) - P1(1); b = Q1(1) - Q2(1)
        c = P2(2) - P1(2); d = Q1(2) - Q2(2)
        k1= Q1(1) - P1(1); k2= Q1(2) - P1(2)

        det = a*d -b*c

        IF(abs(det) .LT. eps0) THEN 
            CheckIntersect = .FALSE.
            RETURN
        END IF

        t = (k1*d - k2*b)/det;       
        u = (k2*a - k1*c)/det

        IF(( eps0 < t .AND. t < 1) .AND. (eps0 < u .AND. u < 1) ) CheckIntersect = .TRUE.

        IF(CheckIntersect) THEN;    Intersect = P1 + (P2 - P1)*t
        ELSE;                       Intersect = nan
        END IF

    END Function Intersect

    FUNCTION Signed_Surface(A,B,C)              
        !-----------------------------------------------------------
        ! RETURN : Real
        ! ENTRY  : 3 2-Dim Real
        !-----------------------------------------------------------
        ! Calcul la surface signée du triangle ABC
        !-----------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: A,B,C
        REAL(prec) :: Signed_Surface
        REAL(prec), DIMENSION(2) :: subs1,subs2

        subs1 = B-A
        subs2 = C-A
        Signed_Surface = 0.5_prec*(det(subs1,subs2)) + eps0
    END FUNCTION Signed_Surface

    FUNCTION Coord_Bary(A,B,C,P)  
        !-----------------------------------------------------------
        ! RETURN : 3-DIM Real
        ! ENTRY  : 3 2-DIM REAL(A,B,C) + 1 2-DIM REAL(P)
        !-----------------------------------------------------------
        ! Calcul les coordonnées barycentriques du point P dans le triangle ABC
        !-----------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: A,B,C,P
        REAL(prec), DIMENSION(3) :: Coord_Bary

        Coord_Bary(1) = Signed_Surface(B,C,P)/Signed_Surface(A,B,C)
        Coord_Bary(2) = Signed_Surface(C,A,P)/Signed_Surface(A,B,C)
        Coord_Bary(3) = Signed_Surface(A,B,P)/Signed_Surface(A,B,C)

    END FUNCTION Coord_Bary

    FUNCTION Coord_Bary_FromTri(iTri,P)  
        !-----------------------------------------------------------
        ! RETURN : 3-DIM Real
        ! ENTRY  : 1 Cell, 1 Mesh, 1 3-DIM Real
        !-----------------------------------------------------------
        ! Calcul les coordonnées barycentriques du point P dans le triangle iTri
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Cell) :: iTri
        REAL(prec), DIMENSION(2), INTENT(IN) :: P
        REAL(prec), DIMENSION(3) :: Coord_Bary_FromTri
        REAL(prec), DIMENSION(2) :: A,B,C

        A = iTri%Coord(1,:)
        B = iTri%Coord(2,:)
        C = iTri%Coord(3,:)

        Coord_Bary_FromTri(1) = Signed_Surface(B,C,P)/Signed_Surface(A,B,C)
        Coord_Bary_FromTri(2) = Signed_Surface(C,A,P)/Signed_Surface(A,B,C)
        Coord_Bary_FromTri(3) = Signed_Surface(A,B,P)/Signed_Surface(A,B,C)

    END FUNCTION Coord_Bary_FromTri

    FUNCTION Is_inside_triangle(A,B,C,P)        
        !-----------------------------------------------------------
        !   RETURN : LOGICAL
        !   ENTRY  : 3 2-DIM REAL(A,B,C) 1-DIM Real(P)
        !-----------------------------------------------------------
        ! Check if the point P is inside the triangle ABC
        !-----------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: A,B,C,P
        LOGICAL :: Is_inside_triangle

        Is_inside_triangle = .FALSE.
        IF(ALL(Coord_Bary(A,B,C,P) >= 0.0_prec)) Is_inside_triangle = .TRUE.
        IF(ALL(Coord_Bary(A,B,C,P) <= 0.0_prec)) STOP "Point undefined"

    END FUNCTION Is_inside_triangle

    SUBROUTINE Calc_center(Msh)                 
        !-----------------------------------------------------------
        !   RETURN : None
        !   ENTRY  : Mesh
        !-----------------------------------------------------------
        ! Calcul les centres des mailles du maillage (circumcenter ou barycentre)
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(MESH), INTENT(INOUT) :: Msh
        TYPE(Cell) :: iCell
        INTEGER :: i,j
        INTEGER :: entry_point
        REAL(prec), DIMENSION(2) :: A, B, C
        REAL(prec) :: surf_tri
        
        ! Circumscribed circle Msh%Center
        DO i = 1, Msh%Nb_Cell
            iCell = Msh%Cells(i)

            IF(iCell%NbSom  == 1) THEN
                print *,"Cell with 1 vertex, calc_center"
                iCell%Barycenter(:) = iCell%Coord(1,:)
                iCell%Centroid(:)   = iCell%Coord(1,:)
                iCell%StarCenter(:) = iCell%Coord(1,:)
            ENDIF
            IF(iCell%NbSom  == 2) THEN
                print *,"Cell with 2 vertex, calc_center"
                iCell%Barycenter(:) = Sum(iCell%Coord(1,:))/2
                iCell%Centroid(:)   = sum(iCell%Coord(1,:))/2
                iCell%StarCenter(:) = sum(iCell%Coord(1,:))/2
            ENDIF
            IF(iCell%NbSom  == 3) THEN
                A = Msh%Coord(iCell%Sommets(1),:)
                B = Msh%Coord(iCell%Sommets(2),:)
                C = Msh%Coord(iCell%Sommets(3),:)
                iCell%CircumCenter(:)   = Circumcenter(A, B, C)

                iCell%BaryCenter(1)     = Sum(Msh%Coord(iCell%Sommets(1:3),1)) / 3.0_prec
                iCell%BaryCenter(2)     = Sum(Msh%Coord(iCell%Sommets(1:3),2)) / 3.0_prec

                iCell%StarCenter        = iCell%BaryCenter         ! <- à changer, projection sur le maillage pour le bord
                iCell%Centroid          = iCell%BaryCenter
            END IF

            IF(iCell%NbSom .GT. 3) THEN

                iCell%Centroid = 0._prec
                iCell%Surface = 0._prec

                iCell%BaryCenter(1)     = Sum(Msh%Coord(iCell%Sommets(1:3),1)) / iCell%NbSom
                iCell%BaryCenter(2)     = Sum(Msh%Coord(iCell%Sommets(1:3),2)) / iCell%NbSom

                DO j=1,iCell%NbSom
                A = Msh%Coord(iCell%Sommets(mod(j,   iCell%NbSom)+1),:)
                B = Msh%Coord(iCell%Sommets(mod(j+1, iCell%NbSom)+1),:)

                surf_tri = det(A,B)/2._prec
                iCell%Surface       = iCell%Surface  + Surf_tri

                iCell%Centroid(1) = iCell%Centroid(1) + (A(1)+B(1))*surf_tri
                iCell%Centroid(2) = iCell%Centroid(2) + (A(2)+B(2))*surf_tri
                END DO

                iCell%Centroid(:) = iCell%Centroid(:)/(3*iCell%Surface + eps0)

                IF(iCell%CIsOnBDr .AND. .NOT. IsConvex(iCell)) THEN
                    iCell%StarCenter(:) = iCell%Coord(Point_Entrant(iCell),:)
                ELSE 
                    iCell%StarCenter(:) = iCell%Centroid(:)
                END IF                
            END IF
            

            Msh%Cells(iCell%index) = iCell
        END DO

    END SUBROUTINE Calc_center

    SUBROUTINE Calc_Surface(Msh)           
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : Mesh           
        !-----------------------------------------------------------
        ! Add the current cells surface to the mesh property           
        !-----------------------------------------------------------
        TYPE(Mesh), INTENT(INOUT) :: Msh
        TYPE(Cell) :: nCell
        INTEGER :: n,i
        REAL(prec) :: surf
        REAL(prec), DIMENSION(2) :: A,B,C

        DO n=1,Msh%Nb_Cell
            nCell = Msh%Cells(n)
            C = nCell%BaryCenter
            surf =0._prec

            DO i =1,nCell%NbSom
                A = Msh%Coord(nCell%Sommets(mod(i   ,nCell%NbSom)+1),:)
                B = Msh%Coord(nCell%Sommets(mod(i +1,nCell%NbSom)+1),:)
                surf = surf + 0.5_prec*abs(det(B-A,C-A))
            END DO
            nCell%Surface = surf
            Msh%Cells(n) = nCell
        END DO

    END SUBROUTINE Calc_Surface

    SUBROUTINE Calc_Centroid(Msh,verb)           
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : Mesh , LOGICAL           
        !-----------------------------------------------------------
        !   add the cell's centroid to the mesh property
        !   IF the mesh is triangular, centroid = (A+B+C)/Surf
        !-----------------------------------------------------------
        TYPE(MESH), INTENT(INOUT) :: Msh 
        TYPE(CELL) :: nCell
        INTEGER :: n,i 
        REAL(prec), DIMENSION(2) :: A,B
        REAL(prec) :: surf_tri
        LOGICAL, INTENT(IN), OPTIONAL :: verb

        DO n=1,Msh%Nb_Cell
        nCell = Msh%Cells(n)

        IF(.NOT. nCell%CIsOnBdr) THEN
            nCell%Centroid = 0._prec
            nCell%Surface = 0._prec
            DO i=1,nCell%NbSom
            A = Msh%Coord(nCell%Sommets(mod(i,   nCell%NbSom)+1),:)
            B = Msh%Coord(nCell%Sommets(mod(i+1, nCell%NbSom)+1),:)

            surf_tri = det(A,B)/2._prec

            nCell%Surface     = nCell%Surface  + Surf_tri

            nCell%Centroid(1) = nCell%Centroid(1) + (A(1)+B(1))*surf_tri
            nCell%Centroid(2) = nCell%Centroid(2) + (A(2)+B(2))*surf_tri
            END DO
            nCell%Centroid(:) = nCell%Centroid(:)/(3*nCell%Surface + eps0)
        ELSE 
            nCell%Centroid = nCell%StarCenter
        END IF

        ! print *,nCell%Centroid

        Msh%Cells(n) = nCell
        END DO

        ! if (present(Verb)) then; if(Verb .AND. Verbose) then;
        !     print *,nCell%Centroid
        ! end if;   end if

            
        ! Msh%Cells(n) = nCell
        ! END DO


    END SUBROUTINE Calc_Centroid

    FUNCTION Circumcenter(A, B, C)                                    
        !-----------------------------------------------------------
        !   RETURN : 2-DIM Real
        !   ENTRY  : 3 2-DIM Real           
        !-----------------------------------------------------------
        ! Calcul le circumcenter du triangle ABC           
        !-----------------------------------------------------------
        IMPLICIT NONE
        REAL(prec), DIMENSION(2), INTENT(IN) :: A, B, C
        REAL(prec), DIMENSION(2) :: circumcenter
        REAL(prec) :: D

        D = 2.0_prec * (A(1)*(B(2)-C(2)) + B(1)*(C(2)-A(2)) + C(1)*(A(2)-B(2)))

        circumcenter(1) = ((A(1)**2 + A(2)**2)*(B(2)-C(2)) + (B(1)**2 + B(2)**2)*(C(2)-A(2)) + (C(1)**2 + C(2)**2)*(A(2)-B(2))) / D
        circumcenter(2) = ((A(1)**2 + A(2)**2)*(C(1)-B(1)) + (B(1)**2 + B(2)**2)*(A(1)-C(1)) + (C(1)**2 + C(2)**2)*(B(1)-A(1))) / D

    END FUNCTION Circumcenter

    SUBROUTINE Permute_Vertex_onCell(iVer,jVer, nCell, verb)             
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 2 INT(iVer,jVer); 1 Cell; LOGICAL   
        !-----------------------------------------------------------
        ! Permute vertex i and j in Sommets(nCell,:)           
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Cell) :: nCell
        INTEGER,INTENT(IN) :: iVer,jVer
        INTEGER :: loc_i,loc_j
        LOGICAL, INTENT(IN), OPTIONAL :: verb


        loc_i = FINDLOC(nCell%Sommets(:),iVer,DIM=1)
        loc_j = FINDLOC(nCell%Sommets(:),jVer,DIM=1)
        nCell%Sommets(loc_i) = jVer
        nCell%Sommets(loc_j) = iVer


        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *,"permute ",iVer,jVer,'in cell',nCell%index
            print *,nCell%Sommets(:)
        end if;   end if

    END SUBROUTINE

    SUBROUTINE Insert_Vertex_onCell(iVer,jVer,nCell,bef_aft)                   
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 2 INT(iVer,jVer); 1 Cell; LOGICAL
        !----------------------------------------------------------- 
        ! Insert vertex i behind/after Vertex j in Sommets(nCell,:)           
        !-----------------------------------------------------------
        IMPLICIT NONE
        INTEGER,INTENT(IN) :: iVer,jVer
        TYPE(Cell) :: nCell
        INTEGER, DIMENSION(nCell%NbSom) :: temp_Sommets
        INTEGER :: loc_j
        Character(len=3), INTENT(IN), OPTIONAL :: bef_aft

        temp_Sommets = nCell%Sommets(1:nCell%NbSom)
        loc_j = FINDLOC(nCell%Sommets(:),jVer,DIM=1)

        IF(bef_aft == 'bef') THEN
            IF(loc_j == 1) THEN; loc_j = nCell%NbSom
            ElSE ;loc_j = loc_j - 1
            ENDIF
            ! print *,loc_j
        END IF

        nCell%Sommets(1:loc_j) = temp_Sommets(1:loc_j)
        nCell%Sommets(loc_j+1) = iVer
        nCell%Sommets(loc_j+2:nCell%NbSom+1) = temp_Sommets(loc_j+1:nCell%NbSom)

        nCell%NbSom = nCell%NbSom + 1

    END SUBROUTINE Insert_Vertex_onCell

    SUBROUTINE Remove_Vertex_onCell(jVer,nCell)                   
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 2 INT(iVer,jVer); 1 Cell; LOGICAL
        !----------------------------------------------------------- 
        ! Remove vertex i behind/after Vertex j in Sommets(nCell,:)           
        !-----------------------------------------------------------
        IMPLICIT NONE
        INTEGER,INTENT(IN) :: jVer
        TYPE(Cell) :: nCell
        INTEGER, DIMENSION(nCell%NbSom) :: temp_Sommets
        INTEGER :: loc_j

        temp_Sommets = nCell%Sommets(1:nCell%NbSom)
        loc_j = FINDLOC(nCell%Sommets(:),jVer,DIM=1)

        nCell%Sommets(1:loc_j) = temp_Sommets(1:loc_j)
        nCell%Sommets(loc_j+1:nCell%NbSom) = temp_Sommets(loc_j+1:nCell%NbSom)

        nCell%NbSom = nCell%NbSom - 1

    END SUBROUTINE Remove_Vertex_onCell

    FUNCTION hash_find(iVer1, iVer2, Msh,verb) RESULT(j_hsh)                
        !-----------------------------------------------------------
        !   RETURN : INTEGER
        !   ENTRY  : 2 INT(iVer1, iVer2); Mesh; Logical
        !-----------------------------------------------------------
        ! Give the index of the edge (iVer1,iVer2) in the hash table, or 0 if not found           
        !-----------------------------------------------------------
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: iVer1, iVer2
        TYPE(MESH), INTENT(IN) :: Msh
        INTEGER :: j_hsh, key
        LOGICAL, INTENT(IN), OPTIONAL :: verb

        key = iVer1 + iVer2
        j_hsh = Msh%Head(key)

        DO WHILE (j_hsh /= 0)
            if (present(Verb)) then; if(Verb .AND. Verbose) then;
                print *,"looping through hash list, j_hsh:", j_hsh
            end if;   end if
            
            IF ((Msh%LstObj(j_hsh,1) == iVer1 .AND. Msh%LstObj(j_hsh,2) == iVer2) .OR. &
                (Msh%LstObj(j_hsh,1) == iVer2 .AND. Msh%LstObj(j_hsh,2) == iVer1)) THEN
                RETURN
            END IF
            j_hsh = Msh%LstObj(j_hsh,5)
        END DO

        j_hsh = 0

    END FUNCTION hash_find

    SUBROUTINE hash_add(iVer1, iVer2, iTri, Msh, i_hsh)                           
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 4 INT(iVer1, iVer2, iTri, i_hsh); Mesh
        !-----------------------------------------------------------
        !   I_hsh is the pre-search for the edge (iVer1,iVer2); 
        !   i_hsh = 0 iff the edge is not already present
        !   Add the edge (iVer1,iVer2) with triangle iTri to the hash table, 
        !   Or update the second triangle assigned to the edge if it already exists           
        !-----------------------------------------------------------
        IMPLICIT NONE
        INTEGER, INTENT(IN) :: iVer1, iVer2, iTri, i_hsh
        TYPE(MESH), INTENT(INOUT) :: Msh
        INTEGER :: key


        ! i_hsh is a initial guess. it should be 0 by default, 
        ! but if you have already run hash_find, you can bypass the find to imput the element at i_hsh

        ! if(i_hsh==0)  i_hsh = hash_find(hsh,iVer1,iVer2); ! check if the element isn't in the hash_list already

        IF (i_hsh == 0) THEN

            IF(Msh%NbrObj >= Msh%Nb_Edg) THEN
                print *, "Error: Exceeded maximum number of edges. Nb edges :",Msh%NbrObj 
                print *, "Processed ",iTri," Numbers of Cells out of ", Msh%Nb_Cell
                STOP
            END IF

            key = iVer1 + iVer2
            Msh%NbrObj = Msh%NbrObj + 1
            Msh%LstObj(Msh%NbrObj,1) = iVer1
            Msh%LstObj(Msh%NbrObj,2) = iVer2
            Msh%LstObj(Msh%NbrObj,3) = iTri
            Msh%LstObj(Msh%NbrObj,5) = Msh%Head(key)
            Msh%Head(key) = Msh%NbrObj

            Msh%Edg(Msh%NbrObj,1) = iVer1    
            Msh%Edg(Msh%NbrObj,2) = iVer2
            Msh%NbNeigh(iVer1) = Msh%NbNeigh(iVer1) + 1
            Msh%NbNeigh(iVer2) = Msh%NbNeigh(iVer2) + 1
            Msh%EdgNeigh(Msh%NbrObj,1) = iTri

        ELSE
            Msh%LstObj(i_hsh,4) = iTri
            Msh%EdgNeigh(i_hsh,2) = iTri
        END IF

    END SUBROUTINE hash_add

    SUBROUTINE hash_suppr(iVer1,iVer2,iTri, Msh)           
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 3 INT(iVer1,iVer2,iTri); Mesh           
        !-----------------------------------------------------------
        !   Deletes the relation between the edge (iVer1,iVer2) and the cell iTri
        !   If it is the last Cell to join this edge it deletes the edge
        !   When deleting the edge it makes sure to keep the list continuous
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: iVer1,iVer2, iTri

        INTEGER :: i_hsh, j_hsh, i_bef, key
        INTEGER :: i
        LOGICAL :: ToDelete

        i_hsh = Hash_find(iVer1,iVer2,Msh)
        IF(i_hsh == 0) THEN; STOP "ERROR: DELETING A NON EXISTING ELEMENT, IGNORED"
        ELSE;
            ToDelete = .False.
            IF((Msh%LstObj(i_hsh,3) .NE. 0 .AND. Msh%LstObj(i_hsh,4)  ==  0) .OR. &
            &  (Msh%LstObj(i_hsh,3) == 0   .AND. Msh%LstObj(i_hsh,4) .NE. 0)) ToDelete = .TRUE.

            IF(ToDelete) THEN !we redo the chain
                key = iVer1 + iVer2
                j_hsh = Msh%Head(key); i_bef = 0

                DO WHILE (j_hsh .NE. i_hsh .AND. j_hsh .NE. 0)
                    i_bef = j_hsh; j_hsh = Msh%LstObj(j_hsh,5)
                END DO

                IF(j_hsh == 0 .AND. i_bef .NE. 0) STOP " ERROR : element not encountered, primary chain was not created correctly \n "
                
                IF(i_bef == 0 ) THEN; Msh%Head(key) = Msh%LstObj(i_hsh,5)
                ELSE; Msh%LstObj(i_bef,5) = Msh%LstObj(i_hsh,5) ! linking past and future skipping the present
                ENDIF

                key = Msh%LstObj(Msh%NbrObj,1) +  Msh%LstObj(Msh%NbrObj,2)
                j_hsh = Msh%head(key); i_bef = 0
                DO WHILE(j_hsh .NE. Msh%NbrObj .AND. j_hsh .NE. 0)
                    i_bef = j_hsh; j_hsh = Msh%LstObj(j_hsh,5);
                END DO

                IF(j_hsh == 0 .AND. i_bef .NE. 0 ) STOP " ERROR, element not encountered, secondary chain was not created correctly \n "
                
                IF(i_bef == 0) THEN; Msh%Head(key) = i_hsh
                ELSE ;Msh%LstObj(i_bef,5) = i_hsh         ! changing the present
                END IF

                DO i=1,5
                    Msh%LstObj(i_hsh,i) = Msh%LstObj(Msh%NbrObj,i);
                    Msh%LstObj(Msh%NbrObj,i) = 0
                END DO

                Msh%edg(i_hsh,:)      = Msh%edg(Msh%NbrObj,:);  
                Msh%edgNeigh(i_hsh,:) = Msh%edgNeigh(Msh%NbrObj,:)
                Msh%NbrObj = Msh%NbrObj - 1
                return 

            ELSE ! we put an element to 0 and potentially put the element in a "good form"
            
            IF(Msh%LstObj(i_hsh,3) == iTri)  Msh%LstObj(i_hsh,3) = Msh%LstObj(i_hsh,4)
            Msh%LstObj(i_hsh,4) = 0
            ENDIF
        END IF

    END SUBROUTINE hash_suppr

    FUNCTION IsConvex(nCell)                                    
        !-----------------------------------------------------------
        !   RETURN : LOGICAL
        !   ENTRY  : Cell ; Mesh
        !----------------------------------------------------------- 
        !   Check if the cell nCell is convex          
        !   1st part is checking if the cell is self intersecting
        !   2nd parti is checking if the cell has a 'dent' 
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Cell), INTENT(IN) :: nCell
        REAL(prec),DIMENSION(2) :: Coord_i,Coord_ip, Coord_j,Coord_jp, Coord_k
        REAL(prec),DIMENSION(2) :: i_To_j, j_To_k
        LOGICAL :: IsConvex
        INTEGER :: i,j

        IsConvex = .TRUE.
        IF(nCell%NbSom .LT. 4) return
        ! print *, nCell%Coord(:,1)
        ! print *, nCell%Coord(:,2)

        DO i=1,nCell%NbSom

        Coord_i = nCell%Coord(mod(i  ,nCell%NbSom)+1,:)
        Coord_ip= nCell%Coord(mod(i+1  ,nCell%NbSom)+1,:)

        DO j=i,nCell%NbSom

        Coord_j = nCell%Coord(mod(j  ,nCell%NbSom)+1,:)
        Coord_jp= nCell%Coord(mod(j+1  ,nCell%NbSom)+1,:)

        ! print *,i,j
        IF(CheckIntersect(Coord_i,Coord_ip, Coord_j,Coord_jp)) THEN
            IsConvex = .FALSE.
            RETURN
        END IF

        END DO
        END DO

        DO i=1,nCell%NbSom

            Coord_i = nCell%Coord(mod(i  ,nCell%NbSom)+1,:)
            Coord_j = nCell%Coord(mod(i+1,nCell%NbSom)+1,:)
            Coord_k = nCell%Coord(mod(i+2,nCell%NbSom)+1,:)
            i_To_j = Coord_j-Coord_i
            j_To_k = Coord_k-Coord_j

            IF(det(i_To_j,j_To_k) < -eps0) THEN
                IsConvex = .FALSE.
                RETURN
            END IF

        END DO

    END FUNCTION IsConvex

    FUNCTION Point_Entrant(nCell)
        IMPLICIT NONE
        INTEGER :: Point_Entrant
        TYPE(Cell) :: nCell
        INTEGER :: i
        REAL(prec),DIMENSION(2) :: Coord_i,Coord_j,Coord_k
        REAL(prec),DIMENSION(2) :: i_To_j, j_To_k

        Point_Entrant = -1

        DO i=1,nCell%NbSom

            Coord_i = nCell%Coord(mod(i  ,nCell%NbSom)+1,:)
            Coord_j = nCell%Coord(mod(i+1,nCell%NbSom)+1,:)
            Coord_k = nCell%Coord(mod(i+2,nCell%NbSom)+1,:)
            i_To_j = Coord_j-Coord_i
            j_To_k = Coord_k-Coord_j

            IF(det(i_To_j,j_To_k) < -eps0) THEN
                Point_Entrant = mod(i+1,nCell%NbSom)+1
                RETURN
            END IF

        END DO


    END FUNCTION

    SUBROUTINE Fuse_cells(i_Cell,j_Cell,Msh,verb)           
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 2 INT , Mesh, LOGICAL
        !-----------------------------------------------------------
        !   Fuse the cells iCell and jCell together
        !   The resulting cell is a.s. non convex
        !   Check for the common edge first
        !   Then Cycle the jCell until it finds the edge back
        !   It then cycle the iCell until finds the edge back
        !   The properties are then added
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(MESH), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: i_Cell,j_Cell
        LOGICAL, INTENT(IN), OPTIONAL :: verb

        TYPE(CELL) :: iCell,jCell, nCell
        INTEGER :: index_edg, Common_Edg, size_list
        INTEGER :: Ver_1, Ver_2, Ver_temp, index_temp, size_nCell
        INTEGER :: i, Ver

        iCell= Msh%Cells(i_Cell); jCell = Msh%Cells(j_Cell)
        IF(iCell%index == jCell%index) STOP "FUSE CELLS ERROR : SAME CELLS"
        
        size_nCell = iCell%NbSom + jCell%NbSom -2
        nCell%NbSom = size_nCell
        ALLOCATE(nCell%Sommets(size_nCell), nCell%CNeigh(size_nCell), nCell%Cell2Edg(size_nCell))

        Common_Edg = iCell%Cell2Edg(FINDLOC(iCell%CNeigh(:), jCell%index, DIM=1))
        Ver_1 = Msh%LstObj(Common_Edg,1); Ver_2 = Msh%LstObj(Common_Edg,2)

        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            write(*,fmt='("Fusing cells", i3," with ",i3)') iCell%index, jCell%index
        end if;   end if

        ! index_edg splits the Sommets list of iCell in two [1,..,index_edg] // [index_edg+1,...,NbSom]
        ! find the edge in the Receiving cell

        index_edg =     FINDLOC(iCell%Sommets(:),Ver_1,DIM=1)
        index_edg = min(FINDLOC(iCell%Sommets(:),Ver_2,DIM=1),index_edg)    !<- works because %sommets is ordered clockwise

        ! Si l'edge est [NbSom,1] (possible par modulaire)
        IF(index_edg ==1 .AND. (iCell%Sommets(iCell%NbSom) == Ver_1 &
                        &.OR.   iCell%Sommets(iCell%NbSom) == Ver_2) ) index_edg = iCell%NbSom
                        

        nCell%Sommets(1:index_edg) = iCell%Sommets(1:index_edg)
        nCell%CNeigh(1:index_edg)  = iCell%Cneigh(1:index_edg)
        nCell%Cell2Edg(1:index_edg)= iCell%Cell2Edg(1:index_edg)
        size_list = index_edg
        index_temp = FINDLOC(jCell%Sommets(:), iCell%Sommets(index_edg), DIM=1)

        ! Add the deleted cells after the edge
        DO WHILE(( Ver_temp .NE. Ver_1 .AND. Ver_temp .NE. Ver_2) .AND. (size_list .LT.  size_nCell))
            index_temp = mod(index_temp, jCell%NbSom)+1

            Ver_temp = jCell%Sommets( index_temp)
            size_list = size_list + 1

            nCell%Sommets(size_list) = Ver_temp
            nCell%CNeigh(size_list)  = jCell%Cneigh(index_temp)
            nCell%Cell2Edg(size_list)= jCell%Cell2Edg(index_temp)
        END DO

        ! Add the Receiving cell's missing vertex to the list
        IF(size_list .LT.  iCell%NbSom + jCell%NbSom -2) THEN 
            index_temp = mod(index_edg+1, iCell%NbSom)+1
            Ver_temp = iCell%Sommets( index_temp) 
            size_list = size_list + 1
            nCell%Sommets(size_list) = Ver_temp
            nCell%CNeigh(size_list)  = iCell%Cneigh(index_temp)
            nCell%Cell2Edg(size_list)= iCell%Cell2Edg(index_temp)
        END IF
            
        DO WHILE(( Ver_temp .NE. Ver_1 .AND. Ver_temp .NE. Ver_2) .AND. (size_list .LT.  size_nCell))
            index_temp = mod(index_temp, iCell%NbSom)+1
            Ver_temp = iCell%Sommets( index_temp)

            if (present(Verb)) then; if(Verb .AND. Verbose) then;
                print *,"ver temp", Ver_temp
            end if;   end if

            IF( Ver_temp == Ver_1 .OR. Ver_temp == Ver_2) EXIT
            size_list = size_list + 1
            nCell%Sommets(size_list) = Ver_temp
            nCell%CNeigh(size_list)  = iCell%Cneigh(index_temp)
            nCell%Cell2Edg(size_list)= iCell%Cell2Edg(index_temp)
        END DO
        
        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *, size_list,',',nCell%Sommets
        end if;   end if

        ! NbSom
        iCell%NbSom = size_list
        Msh%max_neigh_Cell = max(Msh%max_neigh_Cell, iCell%NbSom)

        nCell%index = iCell%index
        nCell%BaryCenter= (iCell%BaryCenter + jCell%BaryCenter)/2._prec
        nCell%Centroid  = (iCell%Centroid   + jCell%Centroid)  /2._prec
        Msh%Cells(iCell%index) = nCell
        Msh%Cells(jCell%index) = Msh%Cells(Msh%Nb_Cell)
        msh%Cells(jCell%index)%index = j_Cell
        Msh%Cells(Msh%Nb_Cell) = Void_Cell
        Msh%nb_Cell = Msh%Nb_Cell - 1

        Call Hash_Suppr(Ver_1,Ver_2,j_Cell,Msh)

        DO i=1,nCell%NbSom
            Ver = nCell%Sommets(i)
            index_temp = FINDLOC(Msh%Ver2Cell(Ver,:),jCell%index, DIM=1)
            IF(index_temp .NE. 0) THEN
                Msh%Ver2Cell(Ver,index_temp) = Msh%Ver2Cell(Ver,Msh%NbNeigh(Ver))
                Msh%Ver2Cell(Ver,Msh%NbNeigh(Ver)) = 0
                Msh%NbNeigh(Ver) = Msh%NbNeigh(Ver) - 1
            END IF
        END DO



    END SUBROUTINE

    SUBROUTINE Cell_Delete(iCell,Msh)           
        !-----------------------------------------------------------
        !   RETURN : NONE
        !   ENTRY  : 1 Cell; Mesh
        !-----------------------------------------------------------
        !   Deletes the Cell 
        !   and makes sure the surrounding cells are informed of the passing of their peer
        !-----------------------------------------------------------
        INTEGER, INTENT(IN) :: iCell
        TYPE(MESH), INTENT(INOUT):: Msh
        TYPE(Cell) :: Cell_Neigh
        INTEGER :: iCell_Neigh
        INTEGER :: j,k


        Do j=1,3
            iCell_Neigh = Msh%Cells(iCell)%CNeigh(j); 
            IF(iCell_Neigh .NE. 0) THEN 
                Cell_Neigh  = Msh%Cells(iCell_Neigh)
                ! DO k=1,3
                ! IF(Cell_Neigh%CNeigh(k) == iCell ) Msh%Cells(iCell_Neigh)%CNeigh(k) = 0 ! Removing from the list of neighbours
                ! END DO
            END IF

            ! Considération des vertex
        END DO

        Msh%Cells(iCell)%Sommets = 0;
        Msh%Cells(iCell)%NbSom   = 0

        ! ReOrder the Cells list
        Msh%Cells(iCell) = Msh%Cells(Msh%Nb_Cell)
        Msh%Cells(iCell)%index = iCell
        Msh%Nb_Cell = Msh%Nb_Cell -1

    END SUBROUTINE Cell_Delete

    FUNCTION Edg2Ver(Edg,Tri)           
        !-----------------------------------------------------------
        !   RETURN : INTEGER
        !   ENTRY  : 1 2-DIM INT(Edg); Cell
        !-----------------------------------------------------------
        !   Return the Vertex from the triangle that is not on the Edg
        !-----------------------------------------------------------
        IMPLICIT NONE
        INTEGER, DIMENSION(2),INTENT(IN) :: Edg 
        TYPE(Cell), INTENT(IN) :: Tri
        INTEGER :: Edg2Ver
        INTEGER :: i

        DO i=1,Tri%NbSom
            Edg2Ver = Tri%Sommets(i)
            IF(Edg2Ver .NE. Edg(1) .AND. Edg2Ver .NE. Edg(2)) return
        END DO

    END FUNCTION

    FUNCTION Common_edge(Cell1,Cell2)           
        !-----------------------------------------------------------
        !   RETURN : 2-DIM INTEGER
        !   ENTRY  : 2 Cell
        !-----------------------------------------------------------
        !   Returns the Edg Common between the two cells (Cell1 and Cell2)
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Cell),INTENT(IN) :: Cell1,Cell2
        INTEGER :: Common_edge

        Common_edge = Cell1%Cell2Edg(FINDLOC(Cell1%CNeigh(:), Cell2%index, DIM=1))

    END FUNCTION Common_edge

    SUBROUTINE REALLOC_Mesh(Msh, Nb_Cell, Nb_Ver, Nb_Edg,Verb)           
        !-----------------------------------------------------------         
        !   RETURN : NONE
        !   ENTRY  : Mesh, 3 INTEGER, LOGICAL  
        !-----------------------------------------------------------
        !   Reallocates the Msh and preserves the info
        !   Handles a downsizing: if there was data on the array above Nb_ doesn't handle
        !   Handles a sursizing : above Msh%Nb_ all 0
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: Nb_Cell, Nb_Ver, Nb_Edg
        TYPE(Mesh) :: Msh_Cpy
        TYPE(Cell) :: nCell
        INTEGER :: mCell, mVer, mEdg, mVNeigh
        INTEGER :: n
        LOGICAL, INTENT(IN), OPTIONAL :: verb

        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *,"before after       :",Msh%Nb_Cell,"Cells, ",Msh%Nb_Ver,"Vertex",Msh%Nb_Edg,"Edges"
            Print *,"Realloc mesh under :", Nb_Cell,"Cells, ",Nb_Ver,"Vertex", Nb_Edg,"Edges"
        END IF; ENDIF

        CALL Copy_Mesh(Msh,Msh_Cpy)

        mCell = min(Nb_Cell, Msh%Nb_Cell)
        mVer  = min(Nb_Ver , Msh%Nb_Ver )
        mEdg  = min(Nb_Edg , Msh%Nb_Edg )
        mVNeigh=min(Msh%max_neigh_Ver,Size(Msh_Cpy%VNeigh(1,:)))

        DEALLOCATE(Msh%Cells)
        DEALLOCATE(Msh%VRef,  Msh%NbNeigh, Msh%VNeigh, Msh%Ver2Cell, Msh%Coord)
        DEALLOCATE(Msh%Edg,   Msh%EdgNeigh)
        DEALLOCATE(Msh%Bdr,   Msh%VBdr,     Msh%VIsOnBdr, Msh%EIsOnBdr, Msh%CIsOnBdr)
        ! DEALLOCATE(Msh%Head,  Msh%LstObj)



        ! Cell
        ALLOCATE(Msh%Cells(Nb_Cell))
        Msh%Cells = Void_Cell
        DO n =1,mCell
            nCell = Msh_Cpy%Cells(n)
            Msh%Cells(n) = nCell
        END DO

        ! Vertex
        ALLOCATE(Msh%VRef(Nb_Ver),  Msh%NbNeigh(Nb_Ver),  Msh%Coord(Nb_Ver,2), Msh%VNeigh(Nb_Ver,Msh%max_neigh_Ver))
        ALLOCATE(Msh%Ver2Cell(Nb_Ver,Msh%max_neigh_Ver))
        Msh%VRef(1:mVer) = Msh_Cpy%VRef(1:mVer);                    Msh%NbNeigh(1:mVer)=  Msh_Cpy%NbNeigh(1:mVer);      Msh%Coord(1:mVer,:) = Msh_Cpy%Coord(1:mVer,:)

        Msh%VNeigh(1:mVer,1:mVNeigh) =  Msh_Cpy%VNeigh(1:mVer,1:mVNeigh);            
        Msh%Ver2Cell(1:mVer,1:mVNeigh) = Msh_Cpy%Ver2Cell(1:mVer,1:mVNeigh)

        ALLOCATE(Msh%Edg(Nb_Edg,2),     Msh%EdgNeigh(Nb_Edg,2))
        Msh%Edg(1:mEdg,:) = Msh_Cpy%Edg(1:mEdg,:);                  Msh%EdgNeigh(1:mEdg,:) = Msh_Cpy%EdgNeigh(1:mEdg,:)

        ALLOCATE(Msh%Bdr(Msh%Nb_EBdr,2),       Msh%VBdr(Msh%Nb_VBdr),   Msh%VIsOnBdr(Nb_Ver),   Msh%EIsOnBdr(Nb_Edg),Msh%CIsOnBdr(Nb_Cell)) 
        Msh%Bdr = Msh_Cpy%Bdr;               Msh%VBdr = Msh_Cpy%VBdr;        
        Msh%VIsOnBdr(1:mVer) = Msh_Cpy%VIsOnBdr(1:mVer);     Msh%EIsOnBdr(1:mEdg) = Msh_Cpy%EIsOnBdr(1:mEdg); Msh%CIsOnBdr(1:mCell) = Msh_Cpy%CIsOnBdr(1:mCell)

        ! ALLOCATE(Msh%Head( Msh%SizHead), Msh%LstObj(Msh%Nb_Edg,5))
        ! Msh_Cpy%Head = Msh%Head;                    Msh_Cpy%LstObj = Msh%LstObj
    END SUBROUTINE

    SUBROUTINE ALLOCATE_Mesh(Msh,Nb_Cell, Nb_Ver, Nb_Edg, Nb_EBdr,Nb_VBdr,max_neigh_Ver )           
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh; 3 INTEGER(Nb_Cell,Nb_Ver,Nb_Edg), 3 OPTIONAL INTEGER(Nb_EBdr,Nb_VBdr,max_neigh_Ver )          
        !-----------------------------------------------------------
        !   Allocates a mesh according to the specifics 
        !   Could Allocate a skeletton           
        !-----------------------------------------------------------
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: Nb_Cell, Nb_Ver, Nb_Edg
        INTEGER, INTENT(IN), optional :: Nb_EBdr,Nb_VBdr,max_neigh_Ver 
        
        ALLOCATE(Msh%Cells(Nb_Cell))
        ALLOCATE(Msh%VRef(Nb_Ver),  Msh%NbNeigh(Nb_Ver),  Msh%Coord(Nb_Ver,2))
        ALLOCATE(Msh%Edg(Nb_Edg,2),     Msh%EdgNeigh(Nb_Edg,2))
        ALLOCATE(Msh%VIsOnBdr(Nb_Ver),   Msh%EIsOnBdr(Nb_Edg),  Msh%CIsOnBdr(Nb_Cell))

        IF(present(Nb_EBdr))        THEN; ALLOCATE(Msh%Bdr(Nb_EBdr,2));                 Else;    ALLOCATE(Msh%Bdr(Msh%Nb_EBdr,2));                END IF
        IF(present(Nb_VBdr))        THEN; ALLOCATE(Msh%VBdr(Nb_VBdr));                  Else;    ALLOCATE(Msh%VBdr(Msh%Nb_VBdr));               END IF
        IF(present(max_neigh_Ver))  THEN; ALLOCATE(Msh%VNeigh(Nb_Ver,max_neigh_Ver),        Msh%Ver2Cell(Nb_Ver,max_neigh_Ver));   
                                    Else; ALLOCATE(Msh%VNeigh(Nb_Ver,Msh%max_neigh_Ver),    Msh%Ver2Cell(Nb_Ver,Msh%max_neigh_Ver));END IF

    END SUBROUTINE

    SUBROUTINE DEALLOCATE_Mesh(Msh)     
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh
        !----------------------------------------------------------- 
        !   Deallocates a mesh
        !   Deletes the data forever
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh

        DEALLOCATE(Msh%Cells)
        DEALLOCATE(Msh%VRef,  Msh%NbNeigh,  Msh%Coord, Msh%VNeigh)
        DEALLOCATE(Msh%Ver2Cell)
        DEALLOCATE(Msh%Edg,     Msh%EdgNeigh)
        DEALLOCATE(Msh%Bdr,       Msh%VBdr,   Msh%VIsOnBdr,   Msh%EIsOnBdr, Msh%CIsOnBdr) 

    END SUBROUTINE DEALLOCATE_Mesh

    SUBROUTINE Copy_Mesh(Msh,Msh_Cpy,Verb)     
        !----------------------------------------------------------- 
        !   RETURN : Mesh
        !   ENTRY  : 2 Mesh (1 Blank), LOGICAL
        !----------------------------------------------------------- 
        !   Copy the mesh (Msh) onto Msh_Cpy
        !   Doesn't change Msh; If Msh_Cpy was Allocated -> Deallocates it
        !   IF Msh was allocated over it's "size" (Nb_*) doesn't look at it
        !----------------------------------------------------------- 
        TYPE(Mesh), INTENT(IN) :: Msh
        TYPE(Mesh), INTENT(INOUT):: Msh_Cpy
        TYPE(Cell) :: nCell
        INTEGER :: n
        LOGICAL, INTENT(IN), OPTIONAL :: verb

        IF(ALLOCATED(Msh_Cpy%Cells)) CALL DEALLOCATE_Mesh(Msh_Cpy)
        IF(ALLOCATED(Msh_Cpy%Coord)) CALL DEALLOCATE_Mesh(Msh_Cpy)

        ! Mesh
        Msh_Cpy%DIM     = Msh%DIM
        Msh_Cpy%Nb_Cell = Msh%Nb_Cell
        Msh_Cpy%Nb_Ver = Msh%Nb_Ver
        Msh_Cpy%Nb_Edg = Msh%Nb_Edg
        Msh_Cpy%max_neigh_Cell = Msh%max_neigh_Cell
        Msh_Cpy%max_neigh_Ver = Msh%max_neigh_Ver
        Msh_Cpy%x_deb = Msh%x_deb; Msh_Cpy%x_fin = Msh%x_fin; Msh_Cpy%y_deb = Msh%y_deb; Msh_Cpy%y_fin = Msh%y_fin; 

        Msh_Cpy%SizHead = 2*Msh_Cpy%Nb_Ver
        Msh_Cpy%NbrObj = 0;

        Msh_Cpy%Nb_CBdr = Msh%Nb_CBdr
        Msh_Cpy%Nb_VBdr = Msh%Nb_VBdr
        Msh_Cpy%Nb_EBdr = Msh%Nb_EBdr

        ! Cell
        ALLOCATE(Msh_Cpy%Cells(Msh_Cpy%Nb_Cell))
        ! Msh_Cpy%Cells = Msh%Cells
        DO n =1,Msh%Nb_Cell
            nCell = Msh%Cells(n)
            Msh_Cpy%Cells(n) = nCell
        END DO

        ! Vertex
        ALLOCATE(Msh_Cpy%VRef(Msh_Cpy%Nb_Ver),      Msh_Cpy%NbNeigh(Msh_Cpy%Nb_Ver),    Msh_Cpy%Coord(Msh_Cpy%Nb_Ver,2))
        ALLOCATE(Msh_Cpy%VNeigh(Msh_Cpy%Nb_Ver,Msh_Cpy%max_neigh_Ver),   Msh_Cpy%Ver2Cell(Msh_Cpy%Nb_Ver,Msh_Cpy%max_neigh_Ver))
        Msh_Cpy%VRef = Msh%VRef;                    Msh_Cpy%NbNeigh=  Msh%NbNeigh;      Msh_Cpy%Coord = Msh%Coord
        Msh_Cpy%VNeigh = Msh%VNeigh;                Msh_Cpy%Ver2Cell = Msh%Ver2Cell

        ALLOCATE(Msh_Cpy%Edg(Msh_Cpy%Nb_Edg,2),     Msh_Cpy%EdgNeigh(Msh_Cpy%Nb_Edg,2))
        Msh_Cpy%Edg = Msh%Edg;                      Msh_Cpy%EdgNeigh = Msh%EdgNeigh


        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *, Msh_Cpy%Nb_Edg
        end if;   end if  

        IF(Allocated(Msh%Bdr)) THEN
        ALLOCATE(Msh_Cpy%Bdr(Msh_Cpy%Nb_EBdr,2),       Msh_Cpy%VBdr(Msh_Cpy%Nb_VBdr),   Msh_Cpy%VIsOnBdr(Msh_Cpy%Nb_Ver),   Msh_Cpy%EIsOnBdr(Msh_Cpy%Nb_Edg),   Msh_Cpy%CIsOnBdr(Msh%Nb_Cell)) 
        Msh_Cpy%Bdr= Msh%Bdr;                           Msh_Cpy%VBdr = Msh%VBdr;        Msh_Cpy%VIsOnBdr = Msh%VIsOnBdr;     Msh_Cpy%EIsOnBdr = Msh%EIsOnBdr;   Msh_Cpy%CIsOnBdr= Msh%CIsOnBdr
        END IF

        ! ALLOCATE(Msh_Cpy%Head( Msh_Cpy%SizHead),    Msh_Cpy%LstObj(Msh%Nb_Edg,5))
        ! Msh_Cpy%Head = Msh%Head;                    Msh_Cpy%LstObj = Msh%LstObj

    END SUBROUTINE Copy_Mesh

    SUBROUTINE REALLOC_Cells(Msh, Nb_Cell,Verb)     
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, INTEGER, Logical
        !----------------------------------------------------------- 
        !   Reallocates only the Cell parts of the mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: Nb_Cell
        LOGICAL, INTENT(IN), OPTIONAL :: Verb
        TYPE(Cell), DIMENSION(1:Nb_Cell) :: nCell

        if (present(Verb)) THEN; if(Verb .AND. Verbose) then
            print*, "REALLOC_Cells: ", Msh%Nb_Cell,',',Nb_Cell
        end if; END IF

        nCell(1:Msh%Nb_Cell) = Msh%Cells(1:Msh%Nb_Cell)
        IF(ALLOCATED(Msh%Cells)) DEALLOCATE(Msh%Cells)
        ALLOCATE(Msh%Cells(Nb_Cell))
        Msh%Cells(1:Msh%Nb_Cell)= nCell(1:Msh%Nb_Cell)

    END SUBROUTINE REALLOC_Cells

    SUBROUTINE REALLOC_Ver(Msh, Nb_Ver,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, INTEGER, Logical
        !----------------------------------------------------------- 
        !   Reallocates only the Vertex parts of the mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: Nb_Ver
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        INTEGER, DIMENSION(1:Nb_Ver) :: Vref                ! Ref des sommets
        INTEGER, DIMENSION(1:Nb_Ver) :: NbNeigh               ! Nombre de vertex voisins de chaque sommet
        INTEGER, DIMENSION(1:Nb_Ver,1:Msh%max_neigh_Ver) :: VNeigh             ! Sommets voisins des sommets
        INTEGER, DIMENSION(1:Nb_Ver,1:Msh%max_neigh_Ver) :: Ver2Cell            ! Mailles auquel appartient chaque sommet 
        REAL(prec), DIMENSION(1:Nb_Ver,2) :: Coord           ! Coordonnées des sommets du maillage , de dimension (Nb_Ver0, 2)

        if (present(Verb)) THEN; if(Verb .AND. Verbose) then
            print *, "REALLOC_Ver: ", Msh%Nb_Ver,',',Nb_Ver
        end if; END IF

        Vref(1:Msh%Nb_Ver)      = Msh%Vref(1:Msh%Nb_Ver);           NbNeigh(1:Msh%Nb_Ver)       =Msh%NbNeigh (1:Msh%Nb_Ver)
        VNeigh(1:Msh%Nb_Ver,:)  =Msh%VNeigh(1:Msh%Nb_Ver,:);        Ver2Cell(1:Msh%Nb_Ver,:)    =Msh%Ver2Cell(1:Msh%Nb_Ver,:)
        Coord(1:Msh%Nb_Ver,:)   =Msh%Coord(1:Msh%Nb_Ver,:)

        DEALLOCATE(Msh%VRef,  Msh%NbNeigh, Msh%VNeigh, Msh%Ver2Cell, Msh%Coord)
        ALLOCATE(Msh%VRef(Nb_Ver),  Msh%NbNeigh(Nb_Ver),    Msh%Coord(Nb_Ver,2), &
        &        Msh%VNeigh(Nb_Ver,Msh%max_neigh_Ver),      Msh%Ver2Cell(Nb_Ver,Msh%max_neigh_Ver))
        Msh%VRef = 0; Msh%NbNeigh = 0; Msh%VNeigh = 0; Msh%Ver2Cell = 0; Msh%Coord = 0
        Msh%VRef(1:Msh%Nb_Ver)      = Vref(1:Msh%Nb_Ver);           Msh%NbNeigh(1:Msh%Nb_Ver)   = NbNeigh (1:Msh%Nb_Ver)
        Msh%VNeigh(1:Msh%Nb_Ver,:)  = VNeigh(1:Msh%Nb_Ver,:);       Msh%Ver2Cell(1:Msh%Nb_Ver,:)= Ver2Cell(1:Msh%Nb_Ver,:)
        Msh%Coord(1:Msh%Nb_Ver,:)   = Coord(1:Msh%Nb_Ver,:)

    END SUBROUTINE REALLOC_Ver

    SUBROUTINE REALLOC_Edg(Msh, Nb_Edg,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, INTEGER, Logical
        !----------------------------------------------------------- 
        !   Reallocates only the Edg parts of the mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: Nb_Edg
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        INTEGER, DIMENSION(1:Nb_Edg,2) :: Edg                ! Ref des sommets
        INTEGER, DIMENSION(1:Nb_Edg,2) :: EdgNeigh               ! Nombre de vertex voisins de chaque sommet

        if (present(Verb)) THEN; if(Verb .AND. Verbose) then
            print *, "REALLOC_Edg: ", Msh%Nb_Edg,',',Nb_Edg
        end if; END IF

        Edg(1:Msh%Nb_Edg,:)      = Msh%Edg(1:Msh%Nb_Edg,:);           EdgNeigh(1:Msh%Nb_Edg,:)   =Msh%EdgNeigh(1:Msh%Nb_Edg,:)
        DEALLOCATE(Msh%Edg,  Msh%EdgNeigh)
        ALLOCATE(Msh%Edg(Nb_Edg,2),  Msh%EdgNeigh(Nb_Edg,2))
        Msh%Edg(1:Msh%Nb_Edg,:)      = Edg(1:Msh%Nb_Edg,:);           Msh%EdgNeigh(1:Msh%Nb_Edg,:)   = EdgNeigh(1:Msh%Nb_Edg,:)

    END SUBROUTINE REALLOC_Edg

    SUBROUTINE REALLOC_V2C(Msh, neigh_ver,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, INTEGER, Logical
        !----------------------------------------------------------- 
        !   Reallocates only the Vertex -> Cell parts of the mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        INTEGER, INTENT(IN) :: neigh_ver
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        INTEGER, DIMENSION(1:Msh%Nb_Ver,1:Neigh_Ver) :: Ver2Cell            ! Mailles auquel appartient chaque sommet
        INTEGER :: i

        IF(present(Verb)) THEN; if(Verb .AND. Verbose) then
            print *, "REALLOC_V2C: ", Msh%Nb_Ver,',',Neigh_ver
        end if; END IF

        Msh%max_neigh_Ver = max(Msh%max_neigh_Ver,Neigh_ver)

        DO i=1,Msh%Nb_Ver;  print*,i, Msh%NbNeigh(i);      Ver2Cell(i,1:Msh%NbNeigh(i)) = Msh%Ver2Cell(i,1:Msh%NbNeigh(i));      END DO
        DEALLOCATE(Msh%Ver2Cell); ALLOCATE(Msh%Ver2Cell(Msh%Nb_Ver, Msh%max_neigh_Ver)); Msh%Ver2Cell(:,:) = 0
        DO i=1,Msh%Nb_Ver;        Msh%Ver2Cell(i,1:Msh%NbNeigh(i)) = Ver2Cell(i,1:Msh%NbNeigh(i));      END DO


    END SUBROUTINE REALLOC_V2C

    SUBROUTINE Out_Cell(Cell_)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Cell
        !----------------------------------------------------------- 
        !   Spits out all the info one could want on a cell
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Cell), INTENT(IN) :: Cell_
        CHARACTER (len=100):: fmt_

        write(*,fmt='("----------- cell ",i5," -----------")') Cell_%index
        write(*,fmt='("Ref of Cell :", i3)') Cell_%CRef
        write(*,fmt='("Color of Cell :", i3)') Cell_%Color
        write(*,fmt='("Nb of vertex:", i3)') Cell_%NbSom

        fmt_ = '("Sommets :"'// Repeat(',i5,";"',Cell_%NbSom)//")"
        ! print *,fmt_
        write(*,fmt_) Cell_%Sommets(:)
        print *,"------------"

        fmt_ = '("Voisins :"'// Repeat(',i5,";"',Cell_%NbSom)//")"
        write(*,fmt=fmt_) Cell_%CNeigh(:)
        print *,"------------"

        fmt_ = '("Edges   :"'// Repeat(',i5,";"',Cell_%NbSom)//")"
        write(*,fmt=fmt_) Cell_%Cell2Edg(:)
        print *,"------------"

        write(*,fmt='("Centre :",f8.3,";",f8.3)') Cell_%StarCenter
        write(*,fmt='("Surface:",f8.3)') Cell_%Surface




    END SUBROUTINE 

END MODULE mod_divers  