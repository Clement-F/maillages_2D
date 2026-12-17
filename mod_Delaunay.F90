

MODULE Mod_Delaunay

    use mod_mesh

    IMPLICIT NONE

    INTEGER ::  sizeof_cavity = 0;  ! size of the cavity/index of the last element added to the cavity 
    INTEGER ::  sizeof_boundary =0; ! var global


    INTEGER, DIMENSION(3,2), PARAMETER :: tri2edg = reshape([2,3,1  ,3,1,2], [3,2])

CONTAINS


  SUBROUTINE IsDelauney(Msh,Verb)                  
    !----------------------------------------------------------- 
    !   RETURN : NONE
    !   ENTRY  : Mesh, Logical
    !----------------------------------------------------------- 
    !   Check if the mesh is Delauney, 
    !   if not print the first vertex inside the circumcircle of a triangle
    !-----------------------------------------------------------
    IMPLICIT NONE
    TYPE(MESH) :: Msh
    TYPE(Cell) :: nCell
    LOGICAL :: IsDelaun
    INTEGER :: iCell, iVer,ipVer, jVer,jpVer, tVer
    INTEGER :: i,j,n
    LOGICAL, OPTIONAL :: Verb

    IsDelaun = .TRUE.

    DO n=1,Msh%Nb_Cell
        nCell = Msh%Cells(n)
        DO i=1,3
        iCell = nCell%CNeigh(i)
        iVer  = nCell%Sommets(mod(i  ,3)+1)
        ipVer = nCell%Sommets(mod(i+1,3)+1)
        IF(iCell .NE. 0) THEN
            DO j =1,3
                jVer  = nCell%Sommets(mod(j  ,3)+1)
                jpVer = nCell%Sommets(mod(j+1,3)+1)
                IF((jVer == iVer .AND. jpVer == ipVer) .OR.  (jVer == ipVer .AND. jpVer == iVer) ) THEN

                    tVer = nCell%Sommets(mod(j+2,3)+1)
                    IsDelaun = .NOT. IsInCircum(nCell,Msh%Coord(tVer,:),Msh)
                    IF(.NOT. IsDelaun) THEN 
                    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
                      Print *,"This Mesh is NOT Delauney : ",IsDelaun
                    end if;   end if  
                    RETURN
                    END IF
                END IF

            END DO
        END IF
        END DO
    END DO


    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      Print *,"This Mesh is Delauney : ",IsDelaun
    end if;   end if  

    Contains 

  END SUBROUTINE IsDelauney

  FUNCTION IsInCircum(nCell,Point,Msh)         
    !----------------------------------------------------------- 
    !   RETURN : LOGICAL
    !   ENTRY  : Cell, 2-DIM Real, Mesh
    !----------------------------------------------------------- 
    !   Check if the vertex tVer is inside the circumcircle of the triangle nCell
    !-----------------------------------------------------------
    IMPLICIT NONE
    REAL(Prec), DIMENSION(2) :: Point
    TYPE(Mesh), INTENT(IN) :: Msh
    TYPE(Cell), INTENT(IN) :: nCell
    REAL(prec), DIMENSION(2) :: c1,c2,c3
    REAL(prec), DIMENSION(3) :: v1,v2,v3
    LOGICAL :: IsInCircum

    c1 = Msh%Coord(nCell%Sommets(1),:)
    c2 = Msh%Coord(nCell%Sommets(2),:)
    c3 = Msh%Coord(nCell%Sommets(3),:)

    v1(1:2) = c1-Point; v1(3) = (norm2(c1-Point))**2
    v2(1:2) = c2-Point; v2(3) = (norm2(c2-Point))**2
    v3(1:2) = c3-Point; v3(3) = (norm2(c3-Point))**2

    IF(det(v1,v2,v3) >=0) THEN; IsInCircum = .TRUE.
    ELSE ; IsInCircum = .FALSE.
    END IF

  END FUNCTION IsInCircum

  ! ----------------------------------------------------------------

  FUNCTION Localise_Tri(Msh, Point,Verb)
    ! ----------------------------------
    ! RETURN : INTEGER
    ! ENTRY  : Mesh, 2-Dim Real, LOGICAL
    ! ----------------------------------
    ! Rends l'indice du triangle dans lequel se trouve le Point
    ! La fonction n'affecte pas le maillage
    !
    ! Compass_check nous donne si la prochaine direction a été choisi
    !
    ! On assume que le maillage est triangulaire (Msh%max_neigh_Cell = 3)
    ! On assume que le point n'a pas déjà été ajouté (onPoint == False) (à rajouter)
    ! ----------------------------------


    IMPLICIT NONE
    INTEGER, DIMENSION(4)  :: Localise_Tri
    TYPE(Mesh),               INTENT(IN):: Msh
    REAL(PREC), DIMENSION(2), INTENT(IN) :: Point
    LOGICAL, OPTIONAL,        INTENT(IN) :: Verb

    TYPE(Cell) :: Tri
    REAL(PREC), DIMENSION(3) :: Coord_bary
    LOGICAL :: inTri,onEdg,onPoint, Compass_check
    INTEGER :: i, iTri, eTri, edge_case
    INTEGER, DIMENSION(0:Msh%Nb_Cell) :: Mrk

    iTri = 1
    Mrk =0; Mrk(0) = 1

    inTri = .False. ; onEdg = .False.

      edge_case = 1
    DO WHILE(.NOT. inTri .AND. .NOT. onEdg)
      Compass_check = .FALSE.
      ! traitement des boucles ou des maillages non connexes

      DO WHILE(Mrk(iTri) == Mrk(0) +1 .OR. iTri == 0)
        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *,"skip",iTri
        end if;   end if  
        iTri = edge_case
        edge_case = edge_case +1
      END DO 

      Tri = Msh%Cells(iTri)
      IF(iTri .NE. 0) THEN 

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          CALL Out_Cell(Tri)
          print *, Mrk(Tri%CNeigh)
          print *, Tri%Sommets
          print *, Msh%Coord(Tri%Sommets,:)
        end if;   end if  

        Mrk(iTri) = Mrk(0)+1
        Coord_bary = Coord_Bary_FromTri(Tri, Point)

        IF(all(Coord_bary .LT. -eps0) ) STOP "ERROR POINT OR TRIANGLE WRONGLY DEFINED"


        IF(abs(Coord_bary(1)) .LT. eps0 .AND. (Coord_bary(2) .GT. 0._prec .AND. Coord_bary(3) .GT. 0._prec)) THEN; Compass_check= .true.; onEdg = .true.; eTri = Tri%CNeigh(1); ENDIF
        IF(abs(Coord_bary(2)) .LT. eps0 .AND. (Coord_bary(3) .GT. 0._prec .AND. Coord_bary(1) .GT. 0._prec)) THEN; Compass_check= .true.; onEdg = .true.; eTri = Tri%CNeigh(2); ENDIF
        IF(abs(Coord_bary(3)) .LT. eps0 .AND. (Coord_bary(1) .GT. 0._prec .AND. Coord_bary(2) .GT. 0._prec)) THEN; Compass_check= .true.; onEdg = .true.; eTri = Tri%CNeigh(3); ENDIF


        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *, Coord_bary
          print *, Coord_bary .LT. -eps0
        end if;   end if  

        IF(Coord_bary(1) .LT. 0._prec .AND. .NOT. Compass_check) THEN; Compass_check= .true.;  iTri= Tri%CNeigh(1); ENDIF; 
        IF(Coord_bary(2) .LT. 0._prec .AND. .NOT. Compass_check) THEN; Compass_check= .true.;  iTri= Tri%CNeigh(2); ENDIF; 
        IF(Coord_bary(3) .LT. 0._prec .AND. .NOT. Compass_check) THEN; Compass_check= .true.;  iTri= Tri%CNeigh(3); ENDIF; 

        IF(all(Coord_bary .GT. eps0) )  THEN; Compass_check = .TRUE.; inTri = .True.;  EXIT; END IF;

        if(iTri == 0 .AND. Mrk(iTri) == Mrk(0)+1) THEN; edge_case = edge_case + 1; iTri = edge_case; END IF
        
        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,"Itri",iTri
        end if;   end if  
      END IF

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,"a ",iTri
        end if;   end if  
    END DO


    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *, "found in :", iTri
    end if;   end if 

    Localise_Tri = 0
    IF(OnEdg) inTri = .True.

    IF(inTri) THEN; Localise_Tri(1) = 1; Localise_Tri(2) = iTri; ENDIF
    IF(OnEdg) THEN; Localise_Tri(3) = 1; Localise_Tri(4) = eTri; ENDIF
      
  END FUNCTION Localise_Tri

  SUBROUTINE Digging_a_hole(Msh,Point, cavity,Verb) ! diggy diggy hole
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, 2-Dim Real, Int Array, LOGICAL
    ! ----------------------------------
    ! Fills cavity with all the indices of triangle whose circumcircle have point inside of them.
    ! Will first search the triangle or edge where the point is
    ! will then use a pile methode to check locally if a triangle's circumcircle is 'at fault'
    ! ----------------------------------

    IMPLICIT NONE
    TYPE(Mesh),                       INTENT(IN) :: Msh
    REAL(prec), DIMENSION(2),         INTENT(IN) :: Point
    INTEGER, DIMENSION(Msh%Nb_Cell),  INTENT(OUT) :: cavity  !besoin de limiter la taille de ses listes 
    INTEGER, DIMENSION(Msh%Nb_Cell) :: pile                 !besoin de limiter la taille de ses listes 
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    TYPE(Cell) :: iCell
    REAL(prec), DIMENSION(3,2) :: Sommets_Crd
    INTEGER, DIMENSION(3) :: Sommets
    INTEGER, DIMENSION(4) :: Loc_Tri
    INTEGER :: sizeof_pile
    INTEGER :: iTri, jTri, jEdg
    LOGICAL :: IsInCavity, IsInPile
    INTEGER :: k


    Loc_Tri = Localise_Tri(Msh,Point,verb=verb)
    IF(Loc_Tri(1) .NE. 1) STOP "Point Not Found"

    ! initializing the pile
    pile = 0; sizeof_pile = 0 ;sizeof_cavity = 0
    if(Loc_Tri(1) ==1) THEN;  pile(1) = Loc_Tri(2); sizeof_pile = sizeof_pile +1; END IF
    if(Loc_Tri(3) ==1) THEN;  pile(2) = Loc_Tri(4); sizeof_pile = sizeof_pile +1; END IF


    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,Point
      print *, Loc_Tri
    end if;   end if 

    DO WHILE(sizeof_pile .GT. 0)
      ! add the element to the cavity and remove it from the pile
      iTri = pile(sizeof_pile);   sizeof_pile   = sizeof_pile -1
      sizeof_cavity = sizeof_cavity +1
      cavity(sizeof_cavity) = iTri; 
      iCell = Msh%Cells(iTri)

      ! check if the neighbours are in the cavity
      DO jEdg = 1,3
        IsInCavity =.False. ; IsInPile = .False.
        jTri = iCell%CNeigh(jEdg)
        Sommets = iCell%Sommets(1:3)
        Sommets_Crd= Msh%Coord(Sommets,:)

        ! Check if the element hasn't been added
        Do k=1,sizeof_cavity; IF(cavity(k) == jTri) THEN; IsInCavity = .True.;  Exit; END IF; END DO;
        Do k=1,sizeof_pile;   IF(pile(k) == jTri)   THEN; IsInPile = .True.;    Exit; END IF; END DO;

        IF(.NOT. IsInCavity .AND. (.NOT. IsInPile .AND. jTri .NE. 0 ))THEN
          ! If it is in the circumcircle
          IF(IsInCircum(Msh%Cells(jTri),Point,Msh) ) THEN 
            Sizeof_pile = Sizeof_pile +1
            pile(Sizeof_pile) = jTri
          END IF
        END IF

      END DO

    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,'size of cavity', Sizeof_Cavity
      print *,cavity(1:Sizeof_Cavity)
    end if;   end if 
    
    END DO


  END SUBROUTINE Digging_a_hole

  SUBROUTINE Deleting_cavity(Msh,Cavity)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, INT array
    ! ----------------------------------
    ! Deletes all the cells in the cavity
    ! ----------------------------------
    IMPLICIT NONE
    Type(Mesh), INTENT(INOUT) :: Msh
    INTEGER, DIMENSION(Msh%Nb_Cell), INTENT(IN) :: cavity

    TYPE(Cell) :: Tri_Neigh, Tri_Cavity
    INTEGER :: iTri_Neigh, iTri_Cavity
    INTEGER :: i,j,k

    DO i=1,Sizeof_Cavity
      ! Deleting it from the list of neighbours
      iTri_Cavity = Cavity(i);
      ! print *,'Delete', iTri_Cavity
      CALL Cell_Delete(iTri_Cavity, Msh)
    END DO

  END SUBROUTINE Deleting_cavity

  SUBROUTINE boundary_hole(Msh, Cavity, boundary ,Verb)
    ! ----------------------------------
    ! RETURN : INT-array
    ! ENTRY : Mesh, INT-array, LOGICAL
    ! ----------------------------------
    ! fills boundary with the edge of the cavity and the triangle on the other side of the boundary
    ! works by adding all edges in the cavity 
    ! then removing it if it has already been added
    ! ----------------------------------
    IMPLICIT NONE
    Type(Mesh), INTENT(INOUT) :: Msh
    INTEGER, DIMENSION(Msh%Nb_Cell), INTENT(IN) :: cavity
    INTEGER, DIMENSION(3*Sizeof_Cavity,3) :: boundary
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    TYPE(Cell) :: Cell_
    LOGICAL :: IsOnBdr
    INTEGER :: iVer1,iVer2, NbZero
    INTEGER :: i,j,k

    boundary = 1

    DO i=1,Sizeof_Cavity

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *, 'boundary size', sizeof_boundary
      end if;   end if 
      DO j=1,3
        Cell_ = Msh%Cells(cavity(i))
        iVer1 = Cell_%Sommets(Tri2Edg(j,1))
        iVer2 = Cell_%Sommets(Tri2Edg(j,2))
        IsOnBdr = .False.

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *, iVer1,iVer2, Cell_%index
        end if;   end if 

        ! on regarde si elle a déjà été ajouté à la liste frontière
        Do k=1,sizeof_boundary

          if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *, 'test against ', boundary(k,:)
          end if;   end if 

          IF((iVer1 == boundary(k,1) .AND. iVer2 == boundary(k,2)) .OR. &
          &  (iVer2 == boundary(k,1) .AND. iVer1 == boundary(k,2))) THEN  !  if it is in the boundary -> remove it 

            IsOnBdr = .True. 
            boundary(k,1) = boundary(sizeof_boundary,1)
            boundary(k,2) = boundary(sizeof_boundary,2)
            boundary(k,3) = boundary(sizeof_boundary,3)

            if (present(Verb)) then; if(Verb .AND. Verbose) then; 
              print *,"removed", boundary(sizeof_boundary,:)
            end if;   end if 

            sizeof_boundary = sizeof_boundary - 1;
            ! EXIT
          END IF
        END DO

      ! if it is not in the boundary -> adding it
        IF(.NOT. IsOnBdr) THEN 
        sizeof_boundary = sizeof_boundary + 1;
        boundary(sizeof_boundary,1)=iVer1;
        boundary(sizeof_boundary,2)=iVer2;
        boundary(sizeof_boundary,3)=Cell_%CNeigh(j);

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,'Cell :', Cell_%index,' : ', Cell_%CNeigh(:)
          print *,"added", boundary(sizeof_boundary,:)
        end if;   end if 

        END IF
      END DO
    END DO


    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      Do i=1,sizeof_Boundary
        print *, i,"e bdry", boundary(i,:)
      END DO
      print *,boundary(:,3)
    end if;   end if 


    NbZero = 0
    Do i=1,Sizeof_Boundary
      IF(boundary(i,1)==0) THEN 
        boundary(i,:) = boundary(sizeof_boundary-NbZero-1,:);  
        boundary(sizeof_boundary-NbZero-1,:)=0;
        NbZero = NbZero +1;
      END IF
    END DO

    sizeof_boundary = sizeof_boundary - NbZero

  END SUBROUTINE boundary_hole

  SUBROUTINE Starring_Point(Msh,cavity, boundary, Point,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, 2 INT array, 2-DIM Real, LOGICAL
    ! ----------------------------------
    ! stars the points to all edges of the boundary
    ! sets the new triangles's index to the deleted ones 
    ! until there is more to be added than ones deleted, it will then use new indices
    ! ----------------------------------
    IMPLICIT NONE

    TYPE(Mesh),                         INTENT(INOUT) :: Msh
    INTEGER, DIMENSION(sizeof_boundary),    INTENT(INOUT) :: cavity
    INTEGER, DIMENSION(3*Sizeof_Cavity,3),INTENT(IN) :: boundary
    REAL(prec), DIMENSION(2),           INTENT(IN) :: Point
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    TYPE(Cell) :: Tri,Tri_bdry, Tri2
    INTEGER :: iTri, iTri_add, iTri_bdry, jTri
    INTEGER :: iVer1,iVer2,jVer1,jVer2
    REAL(prec) :: surface
    REAL(prec), DIMENSION(2) :: Ver1,Ver2
    INTEGER :: i,j,k,n


    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"---------------------------------"
      print *,'         starring                '
      print *,"---------------------------------"
    end if;   end if 


    ! starring the point to the cavity's boundary
    i = 0
    DO While (i .LT. sizeof_boundary)
      i = i +1

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *, boundary(i,1:2)
      end if;   end if 
      
      iVer1 = boundary(i,1); iVer2 = boundary(i,2)
      Ver1 = Msh%Coord(iVer1,:); Ver2= Msh%Coord(iVer2,:)


      ! toutes les arrêtes (qui existent) dont le triangle généré n'est pas dégénéré

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,Ver1,Ver2 
      end if;   end if

      DO while( ((boundary(i,1)==0 .OR. boundary(i,2)==0) .AND.  i<sizeof_boundary) .OR. abs(Signed_Surface(Ver1,Ver2,Point)) <eps0)
        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,"skip",i
        end if;   end if
        i =i + 1;
        iVer1 = boundary(i,1); 
        iVer2 = boundary(i,2); 
        Ver1 = Msh%Coord(iVer1,:); Ver2= Msh%Coord(iVer2,:)
        
        if(i > sizeof_boundary) Exit;
      END DO
      if(i > sizeof_boundary) Exit;


      if(sizeof_cavity>0) THEN; iTri_add = cavity(sizeof_cavity);
      else ; iTri_add =Msh%Nb_Cell +1; cavity(i)= iTri_add; END IF

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *, "index to add",iTri_add, 'with vertexes :', iVer1,iVer2
      end if;   end if

      ! add to Msh
      iVer1 = boundary(i,1); Ver1 = Msh%Coord(iVer1,:)
      iVer2 = boundary(i,2); Ver2 = Msh%Coord(iVer2,:)
      surface = Signed_Surface(Ver1,Ver2,Point);

      Tri = Void_cell
      ALLOCATE(Tri%Sommets(3), Tri%CNeigh(3), Tri%Cell2Edg(3), Tri%Coord(3,2))
      if(surface< -eps0)  THEN ! triangle mal défini (mauvais sens)
        Tri%index = iTri_add
        Tri%NbSom = 3
        Tri%Sommets(1) = iVer2
        Tri%Sommets(2) = iVer1
        Tri%Sommets(3) = Msh%Nb_Ver
        Tri%Surface = -surface
        Tri%CRef = 1
        Tri%CNeigh(:) = 0
      else
        Tri%index = iTri_add
        Tri%NbSom = 3
        Tri%Sommets(1) = iVer1
        Tri%Sommets(2) = iVer2
        Tri%Sommets(3) = Msh%Nb_Ver
        Tri%Surface = surface
        Tri%CRef = 1
        Tri%CNeigh(:) = 0
      END IF

      ! linking the edge of the cavity to the outside
      iTri_bdry = boundary(i,3);  ! triangle de l'autre côté de la barrière voisin à Tri

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"bdry", iTri_Bdry
      end if;   end if

      Tri%CNeigh(3) =iTri_bdry;
      IF(iTri_Bdry .NE. 0) THEN;      
      DO j=1,3
        Tri_bdry = Msh%Cells(iTri_bdry)
        jVer1 = Tri_bdry%Sommets(Tri2Edg(j,1))
        jVer2 = Tri_bdry%Sommets(Tri2Edg(j,2))
        if((iVer1==jVer1 .AND. iVer2 == jVer2) .OR. (iVer2 == jVer1 .AND. iVer1 == jVer2)) THEN

          if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *,'bbbb',boundary(i,:)
          end if;   end if

          Msh%Cells(iTri_bdry)%CNeigh(j)=iTri_add;
        END IF
      END DO; 
      END IF

      sizeof_cavity = sizeof_cavity - 1;
      Msh%Nb_Cell = Msh%Nb_Cell +1 

      Msh%Cells(iTri_add) = Tri
    END DO

    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"size of boundary :",sizeof_boundary
    end if;   end if
    
    ! updating the neighbours of the star using a quadratic algorithm.
    DO i=1,sizeof_boundary
      iTri = Cavity(i)
      IF(iTri .NE. 0) THEN 
      Tri = Msh%Cells(iTri)
      iVer1 = Tri%Sommets(1); 
      iVer2 = Tri%Sommets(2)

      ! or just stock it inside an array
      DO j=1,sizeof_boundary

        jTri = cavity(j); 
        IF(jTri .NE. 0) THEN 
        Tri2 = Msh%Cells(jTri)

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *, Msh%Nb_Ver
        end if;   end if

        jVer1 = Tri2%Sommets(1)
        jVer2 = Tri2%Sommets(2)

        IF(iTri .NE. jTri) THEN 

          if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *,'------------',  iTri, jTri,'--------------'
            print *, iVer1,iVer2
            print *, jVer1,jVer2
          end if;   end if 
          

          if(jVer2 == iVer1) THEN; Tri2%CNeigh(1) = iTri; Tri%CNeigh(2) = jTri; END IF
          if(jVer1 == iVer2) THEN; Tri2%CNeigh(2) = iTri; Tri%CNeigh(1) = jTri; END IF
          if(jVer1 == iVer1 .OR. jVer2 == iVer2) STOP "ERROR TRIANGLE NOT DEF CORRECTLY \n"
          Msh%Cells(jTri) = Tri2
        END IF
        END IF

      END DO

      ! CALL Out_Cell(Tri)
      
      Tri%Coord(1:3,:) = Msh%Coord(Tri%Sommets(1:3),:)
      Msh%Cells(iTri) = Tri
      END IF

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"updated", iTri
        print *,Tri%index," sommest :", Tri%Sommets
      end if;   end if
    END DO

  END SUBROUTINE Starring_Point

  SUBROUTINE Realloc_Point(Msh,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, Logical
    ! ----------------------------------
    ! Reallocate a mesh just enough to receive one starred points
    ! (with the new edges and cells) 
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh) :: Msh, Msh_cpy
    TYPE(Cell) :: nCell
    INTEGER :: security
    INTEGER :: NbCellMax
    INTEGER :: Nb_Cell, Nb_Ver, Nb_Edg
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    ! Msh_cpy = Msh
    security = 0
    NbCellMax= Msh%Nb_Cell + sizeof_boundary + security
    Nb_Ver  = Msh%Nb_Ver +1
    Nb_Edg  = Msh%Nb_Edg + sizeof_boundary  +1
    Msh%max_neigh_Ver = max(Msh%max_neigh_Ver, sizeof_boundary)

    CALL REALLOC_Mesh(Msh, NbCellMax, Nb_Ver, Nb_Edg)
    Msh%Nb_Ver  = Nb_Ver
    Msh%Nb_Edg  = Nb_Edg

    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *, 'realloc cells to', NbCellMax
      print *, Msh%Nb_Cell, Sizeof_cavity
    end if;   end if
    

  END SUBROUTINE Realloc_Point

  SUBROUTINE add_Point(Msh, Point, ALLOCATED,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, 2-Dim Real, 2 LOGICAL
    !---------------------------------------------
    ! Ajoute un point au maillage msh aux coordonnées données
    !
    ! Présuppose que le point n'a pas déjà été ajouté (pas de points superposé)
    ! Présuppose que le point à ajouté se trouve dans un triangle (ou arête) du maillage
    ! Présuppose que le maillage est triangulaire
    !
    ! Si [ALLOCATED] alors ne va realloc que si l'espace vient à manquer, sinon realloc automatiquement
    !---------------------------------------------

    IMPLICIT NONE
    Type(Mesh), INTENT(INOUT) :: Msh
    REAL(prec), DIMENSION(2) :: Point
    INTEGER, DIMENSION(Msh%Nb_Cell) :: cavity
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: boundary
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb, ALLOCATED
    INTEGER :: NbCellMax, Nb_Ver, Nb_Edg

    sizeof_cavity=0; sizeof_boundary =0;
    CALL digging_a_hole(Msh,Point, cavity,verb=verb);

    if(sizeof_cavity == 0) STOP "ERROR : point already there \n"

    ALLOCATE(boundary(3*sizeof_cavity,3))
    boundary = 0
    CALL Boundary_hole(Msh, Cavity, boundary ,verb=verb) 
    
    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"sizes :", sizeof_Cavity, sizeof_Boundary
      print *,"cavity :", Cavity(1:sizeof_Cavity)
      print *,"boundary:",boundary(1:sizeof_Boundary,3)
    end if;   end if

    IF(.NOT. PRESENT(ALLOCATED)) THEN
      CALL Realloc_Point(Msh,Verb=verb)
    ELSE 
      IF(ALLOCATED) THEN
      NbCellMax= Msh%Nb_Cell + sizeof_boundary
      Nb_Ver  = Msh%Nb_Ver +1
      Nb_Edg  = Msh%Nb_Edg + sizeof_boundary  +1
      Msh%max_neigh_Ver = max(Msh%max_neigh_Ver, sizeof_boundary)

      IF(NbCellMax .GT. Size(Msh%Cells))          CALL REALLOC_Cells(Msh, NbCellMax)
      IF(Nb_Ver    .GT. Size(Msh%Coord))          CALL REALLOC_Ver(Msh,Nb_Ver)
      IF(Nb_Edg    .GT. Size(Msh%Edg(:,1)))       CALL REALLOC_Edg(Msh,Nb_Edg)
      IF(Sizeof_Boundary .GT. Msh%Max_Neigh_Ver)  CALL REALLOC_V2C(Msh,Sizeof_Boundary)

      Msh%Nb_Ver  = Nb_Ver
      Msh%Nb_Edg  = Nb_Edg
      END IF
    END IF

    CALL deleting_cavity(Msh,cavity)
    Msh%Coord(Msh%Nb_Ver,:) = Point

    CALL Starring_Point(Msh,cavity,boundary,Point)

    Deallocate(boundary)


  END SUBROUTINE add_Point

  SUBROUTINE Starring_Edg(Msh,Cavity,Boundary, Edg,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, 2 INT-Array, 2-DIM INT, LOGICAL
    ! ----------------------------------
    ! TODO (?)
    ! Completes a forced edge by filling the cavity it has created
    ! Needs more work as the cavity might not be convex (in general o7 )
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh),                             INTENT(INOUT) :: Msh
    INTEGER, DIMENSION(sizeof_boundary),    INTENT(INOUT) :: cavity
    INTEGER, DIMENSION(3*Sizeof_Cavity,3),  INTENT(IN) :: boundary
    INTEGER, DIMENSION(2),                  INTENT(IN) :: Edg
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb


    INTEGER, DIMENSION(sizeof_boundary,3) :: boundary_left, boundary_right
    INTEGER :: SizeL, SizeR
    TYPE(Cell) :: Tri,Tri_bdry, Tri2
    INTEGER :: iTri, iTri_add, iTri_bdry, jTri
    INTEGER :: iVer1,iVer2,jVer1,jVer2
    REAL(prec) :: surface
    REAL(prec), DIMENSION(2) :: Ver1,Ver2
    REAL(prec), DIMENSION(2,2) :: EdgR
    INTEGER :: i,j,k,n

    EdgR(1,:) = Msh%Coord(Edg(1),:)
    EdgR(2,:) = Msh%Coord(Edg(2),:)

    DO i= 1,sizeof_boundary
      iVer1 = boundary(i,1); Ver1 = Msh%Coord(iVer1,:)
      iVer2 = boundary(i,2); Ver2 = Msh%Coord(iVer2,:)
      IF(Signed_Surface(Ver1,EdgR(1,:),EdgR(2,:)) .GT. eps0)  THEN ; boundary_left (SizeL,:) = boundary(i,:); SizeL = SizeL + 1
                                                              Else ; boundary_right(SizeR,:) = boundary(i,:); SizeR = SizeR + 1; END IF
    END DO

    DO WHILE(SizeR .GT. 0)
      ! Si cela n'intersect aucun autres triangles du côté droit

    END DO


  END SUBROUTINE Starring_Edg

  SUBROUTINE add_Edge(Msh,Edg,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, 2-DIM INTEGER, LOGICAL
    ! ----------------------------------
    ! TODO (?)
    ! Add an edge by creating a cavity and filling it
    ! Needs more work as the cavity might not be convex (in general o7 )
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(INOUT) :: Msh
    INTEGER, DIMENSION(2), INTENT(IN) :: Edg
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb
    INTEGER, DIMENSION(Msh%Nb_Cell) :: cavity               !besoin de limiter la taille de ses listes 
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: boundary
    INTEGER :: NbCellMax, Nb_Edg


    sizeof_cavity=0; sizeof_boundary =0;
    CALL Pipe_Creation(Msh,Edg, cavity);

    if(sizeof_cavity == 0) STOP "ERROR : Edg already there \n"

    ALLOCATE(boundary(3*sizeof_cavity,3))
    boundary = 0
    CALL Boundary_hole(Msh, Cavity, boundary ) 
    
    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"sizes :", sizeof_Cavity, sizeof_Boundary
      print *,"cavity :", Cavity(1:sizeof_Cavity)
      print *,"boundary:",boundary(1:sizeof_Boundary,3)
    end if;   end if

    NbCellMax= Msh%Nb_Cell + sizeof_boundary -4
    Nb_Edg   = Msh%Nb_Edg  + sizeof_boundary -4

    CALL REALLOC_Mesh(Msh, NbCellMax, Msh%Nb_Ver, Nb_Edg)
    CALL deleting_cavity(Msh,cavity)




    Deallocate(boundary)


  END SUBROUTINE add_Edge

  SUBROUTINE Edge_swap(Msh,iCell1,iCell2, Edg,check,Verb)
    ! ----------------------------------
    ! RETRUN : LOGICAL
    ! ENTRY  : Mesh, 2 INTEGER, 2-DIM INTEGER, LOGICAL
    ! ----------------------------------
    ! Flips the edg (Edg) between the 2 triangles (iCell1,iCell2)
    ! such that the previous two unconnected vertex in Cell1,Cell2 are now linked with a new edge
    ! precious considerations have been made to insure all properties of neighbours are preserved by the flip
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(INOUT) :: Msh
    INTEGER, INTENT(IN) :: iCell1,iCell2
    INTEGER, DIMENSION(2), INTENT(IN) :: Edg
    LOGICAL, INTENT(OUT):: check
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    TYPE(Cell) :: nCell1, nCell2, Cell1,Cell2
    REAL(prec), DIMENSION(2) :: E1Coord, E2Coord, Coord_1,Coord_2, itj,jtk, signe
    INTEGER :: Ver_1,Ver_2, loc1_edg1, loc2_edg1, i_edg
    INTEGER :: loc, iTri, jTri
    INTEGER, ALLOCATABLE,DIMENSION(:,:) :: temp
    INTEGER :: i,n
    
    Cell1 = Msh%Cells(iCell1);    Cell2 = Msh%Cells(iCell2)
    loc1_edg1 = FINDLOC(Cell1%Sommets(:), Edg(1),DIM=1)
    loc2_edg1 = FINDLOC(Cell2%Sommets(:), Edg(1),DIM=1)

    E1Coord = Msh%Coord(Edg(1),:); E2Coord= Msh%Coord(Edg(2),:)

    Ver_1 = Cell1%Sommets(mod(loc1_edg1,3)+1) 
    Ver_2 = Cell2%Sommets(mod(loc2_edg1,3)+1) 
    IF(Ver_1 == Edg(2)) Ver_1 = Cell1%Sommets(mod(loc1_edg1 +1 ,3)+1) 
    IF(Ver_2 == Edg(2)) Ver_2 = Cell2%Sommets(mod(loc2_edg1 +1 ,3)+1) 

    Coord_1 = Msh%Coord(Ver_1,:)
    Coord_2 = Msh%Coord(Ver_2,:)

    ! Check if quad convex
    itj = E1Coord - Coord_1
    jtk = Coord_2 - E1Coord
    signe(1) = det(itj,jtk)

    itj = E2Coord - Coord_2
    jtk = Coord_1 - E2Coord
    signe(2) = det(itj,jtk)

    IF(SIGN(1._prec,signe(1)) .NE. SIGN(1._prec,signe(2))) THEN; check = .FALSE.; RETURN
    END IF

    ! Flip Edge
    ALLOCATE(nCell1%Sommets(3), nCell1%CNeigh(3), nCell1%Cell2Edg(3), nCell1%Coord(3,2))
    ALLOCATE(nCell2%Sommets(3), nCell2%CNeigh(3), nCell2%Cell2Edg(3), nCell2%Coord(3,2))

    nCell1%index = Cell1%index; nCell2%index = Cell2%index
    nCell1%CRef = Cell1%CRef; nCell2%CRef = Cell2%CRef

    nCell1%NbSom = 3; nCell2%NbSom = 3

    If(Signed_surface(Coord_1,E1Coord,Coord_2) .GT. eps0) THEN; nCell1%Sommets(1:3) =   (/Ver_1,Edg(1),Ver_2/)
    ELSE;                                                       nCell1%Sommets(1:3) =   (/Ver_2,Edg(1),Ver_1/)
    ENDIF

    If(Signed_surface(Coord_1,E2Coord,Coord_2) .GT. eps0) THEN; nCell2%Sommets(1:3) =   (/Ver_1,Edg(2),Ver_2/)
    ELSE;                                                       nCell2%Sommets(1:3) =   (/Ver_2,Edg(2),Ver_1/)
    ENDIF


    nCell1%Coord(1:3,:) = Msh%Coord(nCell1%Sommets(1:3),:)
    nCell2%Coord(1:3,:) = Msh%Coord(nCell2%Sommets(1:3),:)

    CALL Hash_suppr(Edg(1),Edg(2),nCell2%index, Msh)
    CALL Hash_suppr(Edg(1),Edg(2),nCell1%index, Msh)

    CALL Hash_add(Ver_1,Ver_2,nCell1%index,Msh,0)
    i_edg = hash_find(Ver_1,Ver_2, Msh)
    CALL Hash_add(Ver_1,Ver_2,nCell2%index,Msh,i_edg)


    

    DO i=1,3
      ! Map 1st Cell
      i_edg = hash_find(nCell1%Sommets(mod(i,3)+1), nCell1%Sommets(mod(i+1,3)+1), Msh)
        
      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"edg1",i_edg
        print *, Msh%Edg(i_edg,:)
      end if;   end if

      ! Update the past Neighbours
      IF(Msh%LstObj(i_edg,3) == nCell2%index .AND. i .NE. 2) THEN;  
        Msh%LstObj(i_edg,3) = nCell1%index; 
        iTri = Msh%LstObj(i_edg,4)
        IF(iTri .NE. 0) THEN
          loc = FINDLOC(Msh%Cells(iTri)%Cneigh(:), nCell2%index, DIM=1)
          Msh%Cells(iTri)%CNeigh(loc) = nCell1%index
        END IF
        Msh%EdgNeigh(i_edg,1) = nCell1%index; 
      ENDIF

      IF(Msh%LstObj(i_edg,4) == nCell2%index .AND. i .NE. 2)  THEN
        Msh%LstObj(i_edg,4) = nCell1%index
        iTri = Msh%LstObj(i_edg,3)
        IF(iTri .NE. 0) THEN
          loc = FINDLOC(Msh%Cells(iTri)%Cneigh(:), nCell2%index, DIM=1)
          Msh%Cells(iTri)%CNeigh(loc) = nCell1%index
        END IF        
        Msh%EdgNeigh(i_edg,2) = nCell1%index; 
      ENDIF

      ! Place the new neighbours
      nCell1%Cell2Edg(i)  = i_edg  
      IF(Msh%LstObj(i_edg,3) == nCell1%index) nCell1%CNeigh(i) = Msh%LstObj(i_edg,4)
      IF(Msh%LstObj(i_edg,4) == nCell1%index) nCell1%CNeigh(i) = Msh%LstObj(i_edg,3)

      ! Map 2nd Cell
      i_edg = hash_find(nCell2%Sommets(mod(i,3)+1), nCell2%Sommets(mod(i+1,3)+1), Msh)
      
      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"edg2",i_edg
        print *, Msh%Edg(i_edg,:)
      end if;   end if

      ! Update the past Neighbours
      IF(Msh%LstObj(i_edg,3) == nCell1%index .AND. i .NE. 2) THEN;  
        Msh%LstObj(i_edg,3) = nCell2%index; 
        iTri = Msh%LstObj(i_edg,4)
        IF(iTri .NE. 0) THEN
          loc = FINDLOC(Msh%Cells(iTri)%Cneigh(:), nCell1%index, DIM=1)
          Msh%Cells(iTri)%CNeigh(loc) = nCell2%index
        END IF
        Msh%EdgNeigh(i_edg,1) = nCell2%index; 
      ENDIF

      IF(Msh%LstObj(i_edg,4) == nCell1%index .AND. i .NE. 2)  THEN
        Msh%LstObj(i_edg,4) = nCell2%index
        iTri = Msh%LstObj(i_edg,3)
        IF(iTri .NE. 0) THEN
          loc = FINDLOC(Msh%Cells(iTri)%Cneigh(:), nCell1%index, DIM=1)
          Msh%Cells(iTri)%CNeigh(loc) = nCell2%index
        END IF
        Msh%EdgNeigh(i_edg,2) = nCell2%index; 
      ENDIF

      ! Place the new neighbours
      nCell2%Cell2Edg(i)  = i_edg  
      IF(Msh%LstObj(i_edg,3) == nCell2%index) nCell2%CNeigh(i) = Msh%LstObj(i_edg,4)
      IF(Msh%LstObj(i_edg,4) == nCell2%index) nCell2%CNeigh(i) = Msh%LstObj(i_edg,3)
    END DO


    ! Update Ver2Cell
    ! Edg deletion
    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,Msh%Ver2Cell(Edg(1),1:Msh%NbNeigh(Edg(1)))
      print *,Msh%Ver2Cell(Edg(2),1:Msh%NbNeigh(Edg(2)))
    end if;   end if

    loc1_edg1 = FINDLOC(Msh%Ver2Cell(Edg(1),:), nCell2%index, DIM=1); 
    Msh%Ver2Cell(Edg(1),loc1_edg1) = Msh%Ver2Cell(Edg(1),Msh%NbNeigh(Edg(1)))

    loc2_edg1 = FINDLOC(Msh%Ver2Cell(Edg(2),:), nCell1%index, DIM=1); 
    Msh%Ver2Cell(Edg(2),loc2_edg1) = Msh%Ver2Cell(Edg(2),Msh%NbNeigh(Edg(2)))

    Msh%Ver2Cell(Edg(1),Msh%NbNeigh(Edg(1))) = 0;     Msh%Ver2Cell(Edg(2),Msh%NbNeigh(Edg(2))) = 0

    Msh%NbNeigh(Edg(1)) = Msh%NbNeigh(Edg(1)) - 1
    Msh%NbNeigh(Edg(2)) = Msh%NbNeigh(Edg(2)) - 1

    ! Edg incoming
    IF(max(Msh%NbNeigh(Ver_1)+1,Msh%NbNeigh(Ver_1)+1) .GT. Msh%max_neigh_Ver) THEN 
      Msh%max_neigh_Ver = max(Msh%NbNeigh(Ver_1)+1,Msh%NbNeigh(Ver_1)+1)
      ALLOCATE(temp(Msh%Nb_Ver,Msh%max_neigh_Ver))
      DO i=1,Msh%Nb_Ver;        temp(i,1:Msh%NbNeigh(i)) = Msh%Ver2Cell(i,1:Msh%NbNeigh(i));      END DO
      DEALLOCATE(Msh%Ver2Cell); ALLOCATE(Msh%Ver2Cell(Msh%Nb_Ver,Msh%max_neigh_Ver)); Msh%Ver2Cell(:,:) = 0
      DO i=1,Msh%Nb_Ver;        Msh%Ver2Cell(i,1:Msh%NbNeigh(i)) = temp(i,1:Msh%NbNeigh(i));      END DO

    END IF

    IF(FINDLOC(Msh%Ver2Cell(Ver_1,:), nCell1%index, DIM=1) == 0) THEN;  Msh%Ver2Cell(Ver_1,Msh%NbNeigh(Ver_1)) = nCell1%index
    ELSE;                                                               Msh%Ver2Cell(Ver_1,Msh%NbNeigh(Ver_1)) = nCell2%index
    END IF

    IF(FINDLOC(Msh%Ver2Cell(Ver_2,:), nCell1%index, DIM=1) == 0) THEN;  Msh%Ver2Cell(Ver_2,Msh%NbNeigh(Ver_2)) = nCell1%index
    ELSE;                                                               Msh%Ver2Cell(Ver_2,Msh%NbNeigh(Ver_2)) = nCell2%index
    END IF

    Msh%Cells(iCell1) = nCell1;     Msh%Cells(iCell2) = nCell2

    ! CALL Out_Cell(nCell1); CALL Out_Cell(nCell2)


  END SUBROUTINE Edge_swap

  SUBROUTINE Pipe_Creation(Msh,Edg,cavity,Verb)
    ! ----------------------------------
    ! RETURN : INT-Array
    ! ENTRY  : Mesh, 2-DIM INT, LOGICAL
    ! ----------------------------------
    ! Creates the cavity made out of all edges that intersects Edg
    ! The cavity is based on current indices of the edges and will be wrong if an edge is flipped or else
    ! ----------------------------------
    TYPE(Mesh), INTENT(IN) :: Msh
    INTEGER, DIMENSION(2), INTENT(IN) :: Edg
    INTEGER, DIMENSION(Msh%Nb_Cell), INTENT(INOUT) :: cavity               !besoin de limiter la taille de ses listes 
    INTEGER, DIMENSION(Msh%Nb_Cell,2) :: pile                 !besoin de limiter la taille de ses listes 
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    TYPE(Cell) :: Cell_
    REAL(prec), DIMENSION(2) :: vect_dir, vect1,vect2
    REAL(prec), DIMENSION(2) :: p1,p2,q1,q2
    LOGICAL :: IsInCavity, IsInPile
    INTEGER :: Ver1,Ver2, A,B,C, ver_, jEdg
    INTEGER :: k,n,i, iCell, sizeof_pile, jCell


    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"Creating a pipe between", Edg(1), Edg(2)
    end if;   end if

    sizeof_cavity=0; sizeof_boundary =0;
    Cavity = 0

    Ver1 = Edg(1); Ver2 = Edg(2)
    Vect_dir = Msh%Coord(Ver2,:)-Msh%Coord(Ver1,:)
    sizeof_pile = 0

    DO i=1,Msh%NbNeigh(Ver1)

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,Ver1,i
      end if;   end if
      
      Cell_ = Msh%Cells(Msh%Ver2Cell(Ver1,i))

      ver_ = Findloc(Cell_%Sommets(:),ver1,dim=1)
      A = Cell_%Sommets(mod(ver_    ,3)+1)
      B = Cell_%Sommets(mod(ver_ + 1,3)+1)

      p1 = Msh%Coord(A,:);      p2 = Msh%Coord(B,:)
      q1 = Msh%Coord(Ver1,:);   q2 = Msh%Coord(Ver2,:)
      IF( CheckIntersect(p1,p2, q1,q2) ) THEN 
        sizeof_pile   = sizeof_pile +1
        pile(sizeof_pile,1) = Msh%Ver2Cell(Ver1,i)
        pile(sizeof_pile,2) = Hash_find(A,B,Msh)

        ! pile(sizeof_pile,1) = 
      END IF

      IF(sizeof_pile == 1) EXIT
    END DO

    ! IF(sizeof_pile == 2) THEN
    !   IF( Msh%EdgNeigh(pile(sizeof_pile-1,2),1) .NE. pile(sizeof_pile,1) ) THEN
    !     pile(sizeof_pile,1) = Msh%EdgNeigh(pile(sizeof_pile,2),1)
    !     pile(sizeof_pile,2) = pile(sizeof_pile-1,2)
    !   END IF
    !   IF( Msh%EdgNeigh(pile(sizeof_pile-1,2),2) .NE. pile(sizeof_pile,1) ) THEN
    !     pile(sizeof_pile,1) = Msh%EdgNeigh(pile(sizeof_pile,2),2)
    !     pile(sizeof_pile,2) = pile(sizeof_pile-1,2)
    !   END IF
    ! END IF

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"sizeof pile :", sizeof_pile
        print *,"pile :", pile(1:sizeof_pile,1)
      end if;   end if

      IF( Msh%EdgNeigh(pile(sizeof_pile,2),1) .NE. pile(sizeof_pile,1) ) THEN
        pile(sizeof_pile,1) = Msh%EdgNeigh(pile(sizeof_pile,2),1)
        pile(sizeof_pile,2) = pile(sizeof_pile,2)
      ELSE
        pile(sizeof_pile,1) = Msh%EdgNeigh(pile(sizeof_pile,2),2)
        pile(sizeof_pile,2) = pile(sizeof_pile,2)
      END IF


    DO WHILE(sizeof_pile .GT. 0)
      ! add the element to the cavity and remove it from the pile
      iCell = pile(sizeof_pile,1);   sizeof_pile   = sizeof_pile -1
      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"------------------",iCell,"---------------------"
      end if;   end if
      sizeof_cavity = sizeof_cavity +1
      cavity(sizeof_cavity) = pile(sizeof_pile+1,2); 

      Cell_ = Msh%Cells(iCell)

      ! check if the neighbours are in the cavity
      DO jEdg = 1,3
        IsInCavity =.False. ; IsInPile = .False.
        jCell = Cell_%CNeigh(jEdg)
        Ver1 = Msh%Cells(iCell)%Sommets(Tri2Edg(jEdg,1))
        Ver2 = Msh%Cells(iCell)%Sommets(Tri2Edg(jEdg,2))

        ! Check if the element hasn't been added
        Do k=1,sizeof_cavity; IF(cavity(k) == Hash_find(Ver1,Ver2,Msh)) THEN; IsInCavity = .True.;  Exit; END IF; END DO;
        Do k=1,sizeof_pile;   IF(pile(k,1) == jCell) THEN; IsInPile = .True.;    Exit; END IF; END DO;

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,Ver1,Ver2
        end if;   end if

        IF(.NOT. IsInCavity .AND. (.NOT. IsInPile .AND. jCell .NE. 0 ))THEN
          if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *,"new candidate ",Ver1,Ver2
          end if;   end if
          ! If it intersects with the edge
          p1 = Msh%Coord(Edg(1),:); p2 = Msh%Coord(Edg(2),:)
          q1 = Msh%Coord(Ver1,:);   q2 = Msh%Coord(Ver2,:)
          ! print *,p1,p2
          ! print *,q1,q2
          IF( CheckIntersect(p1,p2,q1,q2) ) THEN 
            
            if (present(Verb)) then; if(Verb .AND. Verbose) then; 
              print *,Ver1,Ver2, ": intersects "
            end if;   end if

            Sizeof_pile = Sizeof_pile +1
            pile(Sizeof_pile,1) = jCell
            pile(Sizeof_pile,2) = Hash_find(Ver1,Ver2,Msh)
          END IF
        END IF

      END DO

    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,'size of pile', Sizeof_pile
      print *,pile(1:Sizeof_pile,1)
      print *,pile(1:Sizeof_pile,2)

      print *,'size of cavity', Sizeof_Cavity
      print *,Msh%Edg(cavity(1:Sizeof_Cavity),1)
      print *,Msh%Edg(cavity(1:Sizeof_Cavity),2)
      print *,"========================"
    end if;   end if

    END DO

  END SUBROUTINE Pipe_Creation

  SUBROUTINE Force_Edge(Msh,Edg,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, 2-DIM INT, LOGICAL
    ! ----------------------------------
    ! Force an edge into the mesh
    ! does so by finding all edges who intersects Edg and randomly flipping them
    ! the random make it so it won't get stucked in a loop
    ! every flipped edge will either not change the number of intersecting edges or removing one
    ! thus every edge will get out of the way
    !
    ! there is no one configuration of the forced mesh as it is randomly made.
    ! one might need to add a Delaunay garanty after without touching the forced edge to check
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT (INOUT) :: Msh
    INTEGER, DIMENSION(2), INTENT(IN) :: Edg
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb
    INTEGER, DIMENSION(Msh%Nb_Edg) :: Cavity               !besoin de limiter la taille de ses listes 
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: Pipe_Edges

    REAL(prec) :: random
    INTEGER :: i, to_swap, Tri1,Tri2, iEdg
    INTEGER, DIMENSION(2) :: Edg_
    REAL(prec), DIMENSION(2) :: REdg1,REdg2, r1,r2
    LOGICAL :: perceuse,check

    REdg1 = Msh%Coord(Edg(1),:)
    REdg2 = Msh%Coord(Edg(2),:)

    !Creation du Pipe
    Call Pipe_creation(Msh,Edg,cavity,Verb=verb)

    ALLOCATE(Pipe_edges(sizeof_cavity,2))
    Pipe_edges = Msh%Edg(cavity(1:sizeof_cavity),:)

    if (present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *, "Forcing Edge :",Edg
    end if;   end if

    !Swaps
    perceuse = .TRUE.; i=1
    DO WHILE(sizeof_cavity .GT. 0)

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,'----------------- Force Edge',i,'  -----------------------------'
        print *,'size of cavity1', Sizeof_Cavity
        print *,Pipe_edges(1:Sizeof_Cavity,1)
        print *,Pipe_edges(1:Sizeof_Cavity,2)
      end if;   end if

      CALL RANDOM_NUMBER(random)

      to_swap = Floor(random * REAL(sizeof_cavity,prec)) +1

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,to_swap,":",Pipe_edges(to_swap,:)
      end if;   end if

      Edg_ = Pipe_edges(to_swap,:)
      iEdg = Hash_find(Edg_(1),Edg_(2),Msh)
      Tri1 = Msh%EdgNeigh(iEdg,1);      Tri2 = Msh%EdgNeigh(iEdg,2)
      CALL Edge_swap(Msh,Tri1,Tri2, Edg_,check)

      ! CALL Write_vtk("carre_tmp.vtk",Msh)

      iEdg = Common_edge(Msh%Cells(Tri1),Msh%Cells(Tri2))
      Edg_ = Msh%Edg(iEdg,:)
      
      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"possible Edg : ", Edg_
      end if;   end if

      r1 = Msh%Coord(Edg_(1),:); r2= Msh%Coord(Edg_(2),:)

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,'size of cavity1', Sizeof_Cavity
        print *,Pipe_edges(1:Sizeof_Cavity,1)
        print *,Pipe_edges(1:Sizeof_Cavity,2)
      end if;   end if
      
      IF(.NOT. CheckIntersect(REdg1,REdg2, r1,r2 )) THEN

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,"removed"
        end if;   end if
        
        Pipe_edges(to_swap,:) = Pipe_edges(sizeof_cavity,:)
        sizeof_cavity = sizeof_cavity -1
      ELSE 

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
          print *,"stayed"
        end if;   end if

        Pipe_edges(to_swap,:) = Edg_
      END IF

      if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,'size of cavity1', Sizeof_Cavity
        print *,Pipe_edges(1:Sizeof_Cavity,1)
        print *,Pipe_edges(1:Sizeof_Cavity,2)
      end if;   end if

      i = i +1
    END DO

  END SUBROUTINE Force_Edge

  SUBROUTINE add_bdr(Edg, Msh, Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : 2-DIM INT, Mesh, LOGICAL
    ! ----------------------------------
    ! If Edg is already part of the mesh -> add it to the boundary
    ! If it isn't force it and add it
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(INOUT) :: Msh
    INTEGER, DIMENSION(2), INTENT(IN) :: Edg
    LOGICAL, INTENT(IN), OPTIONAL :: Verb

    INTEGER :: i_hsh, i
      TYPE(Cell) :: Cell_
      REAL(Prec), DIMENSION(2) :: vect_dir, norm, pt_test
      REAL(prec), DIMENSION(3) :: coord
      INTEGER :: iCell, Ver

    i_hsh = Hash_find(Edg(1),Edg(2),Msh)
    IF(i_hsh == 0) THEN
      CALL Force_Edge(Msh,Edg,Verb=verb)
      i_hsh = Hash_find(Edg(1),Edg(2),Msh)
      ! print *,'i_hsh',i_hsh, edg(:)
    ELSE
        IF(Msh%EIsOnbdr(i_hsh)) return
    END IF

    DO i=1,2; IF(.NOT. Msh%VIsOnBdr(Edg(i))) THEN 
      Msh%VIsOnBdr(Edg(i)) = .TRUE.
      Msh%Nb_VBdr = Msh%Nb_VBdr +1
      Msh%VBdr(Msh%Nb_VBdr) = Edg(i)
    END IF; END DO

    Msh%Nb_EBdr = Msh%Nb_EBdr +1
    Msh%Bdr(Msh%Nb_EBdr,:) = Edg
    Msh%EIsOnbdr(i_hsh) = .TRUE.

    Vect_dir = Msh%Coord(Edg(2),:) - Msh%Coord(Edg(1),:)
    norm(1) = vect_dir(2); norm(2) = -vect_dir(1)

    iCell = Msh%EdgNeigh(i_hsh,1); 

    ! if (present(Verb).AND. Msh%EdgNeigh(i_hsh,2) .NE. 0) then; if(Verb .AND. Verbose) then; 
    !   print *,"error, ADD_Bdr, boundary not on the edge", Edg
    ! end if;   end if

    Cell_ = Msh%Cells(iCell)
    
    Ver = Edg2Ver(Edg,Cell_); Ver = FINDLOC(Cell_%Sommets(:),Ver,DIM=1)

    pt_test = (Msh%Coord(Edg(1),:) + Msh%Coord(Edg(2),:))*0.5_prec + norm
    coord = Coord_Bary_FromTri(Cell_,pt_test)

    IF(coord(Ver) .LT. 1) THEN; 
        Msh%EdgNeigh(i_hsh,1) = Msh%EdgNeigh(i_hsh,2); 
        Msh%EdgNeigh(i_hsh,2) = iCell; 
    ENDIF
          

  END SUBROUTINE add_bdr

  SUBROUTINE Mesh_Creation(Msh,Msh_D,Verb)
    ! ----------------------------------
    ! RETURN : Mesh(Msh_D)
    ! ENTRY  : Mesh(Msh), LOGICAL
    !--------------------------------------------
    !
    ! prends un maillage(Msh) et considère uniquement ses noeuds et ses bord
    ! Calcul le maillage de Delaunay défini par ses noeuds
    ! Puis impose le bord par Forceage (Flip) 
    ! Si le maillage possède d'autres propriété, elles sont ignorée
    !
    !-------------------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(IN) :: Msh
    TYPE(Mesh), INTENT(OUT) :: Msh_D
    LOGICAL, INTENT(IN), OPTIONAL :: Verb

    TYPE(Cell) :: Cell_, Cello
    REAL(prec) :: epsi
    REAL(prec), DIMENSION(2) :: Point, normal, dir

    INTEGER, DIMENSION(2) :: Edg
    INTEGER :: iVer1,iVer2, i_Edg_d, temp_cell
    INTEGER :: i,n, iBdr, node
    INTEGER :: Nb_Cellf,Nb_Edgf
    INTEGER, DIMENSION(:), ALLOCATABLE :: Color_suppr, Bdr, VBdr
    INTEGER :: Nb_color, Nb_suppr

    INTEGER :: NbCellMax, Nb_Ver, Nb_Edg

    INTEGER, DIMENSION(40) :: cavity
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: boundary
 
    ! CALL WriteMesh("skelette.mesh",Msh, Verb=verb)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"----------------------------- Creating New Mesh -------------------"
    end if;   end if

    ! Alloue une estimée du nombre de point/Cellules/Edges du maillage final
    Nb_Cellf = 8*Msh%Nb_Ver 
    Nb_Edgf  = 8*Msh%Nb_Ver

    Msh_D%max_neigh_Cell=3
    Msh_D%Nb_EBdr = 0; Msh_D%Nb_VBdr =0; Msh_D%max_neigh_Ver = 0
    CALL ALLOCATE_Mesh(Msh_D,Nb_Ver = Msh%Nb_Ver +4 ,Nb_Cell = Nb_Cellf, Nb_Edg= Nb_Edgf, Nb_EBdr = Msh%Nb_EBdr,Nb_VBdr= Msh%Nb_VBdr)

    Msh_D%Cells(:) = Void_Cell
    ! crée 4 points en plus  qui seront la boite du maillage (+ epsilon )(!= eps0)
    ! ils seront enlevée du maillage final
    Msh_D%Nb_Ver = 4;


    Msh_D%x_deb = minval(msh%Coord(1:Msh%Nb_Ver,1)); Msh_D%x_fin = maxval(msh%Coord(1:Msh%Nb_Ver,1))
    Msh_D%y_deb = minval(msh%Coord(1:Msh%Nb_Ver,2)); Msh_D%y_fin = maxval(msh%Coord(1:Msh%Nb_Ver,2))

    ! epsi = 0.1_prec*max(abs(Msh_D%x_deb-Msh_D%x_fin),abs(Msh_D%y_deb-Msh_D%y_fin) )
    epsi = 1._prec

    Msh_D%Coord(1,:) = (/Msh_D%x_deb -epsi, Msh_D%y_deb -epsi /)
    Msh_D%Coord(2,:) = (/Msh_D%x_deb -epsi, Msh_D%y_fin +epsi /)
    Msh_D%Coord(3,:) = (/Msh_D%x_fin +epsi, Msh_D%y_deb -epsi /)
    Msh_D%Coord(4,:) = (/Msh_D%x_fin +epsi, Msh_D%y_fin +epsi /)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"BOUNDING BOX"
      print *, Msh_d%x_deb, Msh_d%y_deb
      print *, Msh_d%x_fin, Msh_d%y_fin
    end if;   end if
    

    ALLOCATE(Cell_%Sommets(3), Cell_%CNeigh(3), Cell_%Cell2Edg(3), Cell_%Coord(3,2))
    ALLOCATE(Cello%Sommets(3), Cello%CNeigh(3), Cello%Cell2Edg(3), Cello%Coord(3,2))

    Cell_%index = 1                   ; Cello%index = 2
    Cell_%NbSom = 3                   ; Cello%NbSom = 3
    Cell_%Sommets(1) = 3              ; Cello%Sommets(1) = 2
    Cell_%Sommets(2) = 2              ; Cello%Sommets(2) = 3
    Cell_%Sommets(3) = 1              ; Cello%Sommets(3) = 4
    Cell_%Surface = 0                 ; Cello%Surface = 0
    Cell_%CRef = 1                    ; Cello%CRef = 1  
    Cell_%CNeigh(:) = (/0,0,2/)       ; Cello%CNeigh(:) = (/0,0,1/)

    Cell_%Coord(1:3,:)=Msh_D%Coord((/3,2,1/),:)
    Cello%Coord(1:3,:)=Msh_D%Coord((/2,3,4/),:)
    
    Msh_D%Cells(1) = Cell_             
    Msh_D%Cells(2) = Cello
    Msh_D%Nb_Cell =2
    Msh_D%NbNeigh = 0

    ! Ajoute tout les points du bord
    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"Nb Ver :", Msh_D%Nb_Ver
    end if;   end if
    
    CALL msh_neighbors_Tri(Msh_D)

    DO i=1,Msh%Nb_Ver
      Point = Msh%Coord(i,:)
      IF(present(Verb).AND. (mod(i,1) ==0)) then; if(Verb .AND. Verbose) then; 
        write(*,fmt='("======================= adding ",i5,"e Point ", f8.3,f8.3," =================")') i, Msh%Coord(i,:)
      end if;   end if

      CALL add_Point(Msh_D, Point, ALLOCATED =.TRUE.,verb=.FALSE.)
    END DO

    CALL msh_neighbors_Tri(Msh_D)
    ! CALL Write_vtk("carre_.vtk",Msh_D)
    ! CALL WriteMesh("carre_.mesh",Msh_D)



    ! Remove the first 4 vertex and cells connected to them
    
    ! Enforce boundary
    ! inside edges are now also boundary 

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"adding boundaries"
      print *,"Size of boundary edges :", Msh%Nb_EBdr
    end if;   end if
    
    DEALLOCATE(Msh_D%Vbdr); ALLOCATE(Msh_D%VBdr(4+Msh%Nb_EBdr))
    DEALLOCATE(Msh_D%Bdr);  ALLOCATE(Msh_D%Bdr(4+Msh%Nb_EBdr,2))

    Msh_D%VBdr(1:4) = (/1,2,3,4/)
    Msh_D%Bdr(1,:) = (/2,1/); Msh_D%Bdr(2,:) = (/4,2/); Msh_D%Bdr(3,:) = (/3,4/); Msh_D%Bdr(4,:) = (/1,3/)

    DO i=1,Msh%Nb_EBdr
      Edg = Msh%Bdr(i,:)
      CALL add_bdr(Edg+4,Msh_D,Verb=verb)
      i_Edg_d = Hash_find(Msh%Bdr(i,1)+4,Msh%Bdr(i,2)+4, Msh_D)

      ! IF(Msh_D%EdgNeigh(i_edg_d,2) .NE. 0) THEN
      !   dir = Msh_D%Coord(Msh%Bdr(i,2)+4,:)-Msh_D%Coord(Msh%Bdr(i,1)+4,:)
      !   normal(1) = dir(2); normal(2) = -dir(1)
      !   dir = Msh_D%Cells(Msh_D%EdgNeigh(i_edg_d,2))%Barycenter - Msh_D%Coord(Msh%Bdr(i,1)+4,:)
      !   print *,  Msh_D%EdgNeigh(i_edg_d,:)

      !   IF(det(normal, dir) .GT. eps0) THEN
      !     temp_Cell = Msh_D%EdgNeigh(i_edg_d,1)
      !     Msh_D%EdgNeigh(i_edg_d,1) = Msh_D%EdgNeigh(i_edg_d,2)
      !     Msh_D%EdgNeigh(i_edg_d,2) = temp_Cell
      !     print *,  Msh_D%EdgNeigh(i_edg_d,:)
      !   END IF
      ! END IF
    END DO


    ! CALL Normal_Correction_OnBdr(Msh_D)
    ! CALL msh_neighbors_Tri(Msh_D)

    CALL Connex_Comp(Msh_D,Verb=verb)

    Nb_color = maxval(Msh_D%Cells%Color)
    ! print *,Nb_Color
    ALLOCATE(Color_suppr(Nb_Color- 1))
    Color_suppr = 0
    Msh_D%Cells(:)%Cref = Msh_D%Cells(:)%color

    ! CALL Write_vtk("carre_full.vtk",Msh_D)
    ! Call WriteMesh("carre_full.mesh",Msh_D, Verb=verb)

    i = hash_find(1,2,Msh_D)
    i = Msh_D%LstObj(i,3)
    Color_suppr(1) = Msh_D%Cells(i)%Color
    ! print *, Color_suppr

    ! ! Nécessaire si domaine non Convexe
    ! IF(Nb_Color .GT. 2) THEN
    !   Nb_suppr = 1

    !   DO i=1,Msh_D%Nb_EBdr;   
    !     i_Edg_d = Hash_find(Msh_d%Bdr(i,1), Msh_d%Bdr(i,2), Msh_D)
    !     IF(Msh_d%Edg(i_Edg_d,1) == Msh_d%Bdr(i,1) .AND. Msh_d%EdgNeigh(i,2) .NE. 0) THEN
    !     Cell_ = Msh_D%Cells(Msh_d%EdgNeigh(i,2))

    !     IF(ALL(Color_suppr .NE. Cell_%Color)) THEN

    !       IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
    !         print *,"deleting :", Cell_%Color
    !       end if;   end if
    !       Nb_suppr = Nb_Suppr +1
    !       Color_suppr(Nb_Suppr) = Cell_%Color
    !     END IF
    !   END IF;      END DO
    ! END IF

    ! IF(Nb_Color .GT. 1) THEN ; 
    !   Color_suppr(1:Nb_Color-1) = [(i, i=1, Nb_Color-1)]
    ! END IF

    IF( Nb_Color .GT. 2) Color_suppr(1:Nb_Color-1) = (/2,3/)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      Write(*, '("There is ",i2," Connex Component")') Nb_Color
      print *, "deleting Color nb :",Color_suppr
      print *, "Number of Cell of that color :",Count(Msh_D%Cells(:)%Color == Color_suppr(1))
    end if;   end if

    i = 1
    DO WHILE(i .LE. Msh_D%Nb_Cell)
      Cell_ = Msh_d%Cells(i)
      IF( ANY(Color_Suppr == Cell_%color)) THEN 
        ! print *,"deleting ",i
        CALL Cell_Delete(i,Msh_D)
        i = i - 1
      END IF
      i = i +1
    END DO

    
    Msh_D%Nb_Ver = Msh_D%Nb_Ver - 4
    Msh_D%Coord(1:Msh%Nb_Ver,:) = Msh_D%Coord(5:Msh%Nb_Ver+4,:)
    Msh_D%VIsOnBdr(1:Msh%Nb_Ver) = Msh_D%VIsOnBdr(5:Msh%Nb_Ver+4)
    ! Msh_D%VBdr(1:Msh%Nb_VBdr) = Msh_D%VBdr(5:Msh%Nb_VBdr+4)
    Msh_D%Nb_VBdr = Msh_D%Nb_VBdr - 4
    Msh_D%Bdr(1:Msh%Nb_EBdr,:) = Msh_D%Bdr(5:Msh%Nb_EBdr+4,:)
    Msh_D%Nb_EBdr = Msh_D%Nb_EBdr - 4

    DO i= 1,Msh_D%Nb_Cell
      Cell_ =  Msh_D%Cells(i)

      ! CALL OUT_Cell(Cell_)
      Cell_%NbSom =3; Cell_%index = i
      Cell_%Sommets(1:3) = Cell_%Sommets(1:3) - 4
      Cell_%CNeigh(:) =0; 
      Cell_%Cell2Edg(:) =0

      Msh_D%Cells(i) = Cell_
    END DO


    CALL REALLOC_Mesh(Msh_D, Msh_D%Nb_Cell, Msh_D%Nb_Ver, Msh_D%Nb_Edg)
    CALL msh_neighbors_Tri(Msh_D)

    Call WriteMesh("carre_sparse.mesh",Msh_D, Verb=verb)
    CALL Write_vtk("carre_sparse.vtk",Msh_D)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *, Msh_D%Nb_Cell
    end if;   end if





  END SUBROUTINE Mesh_Creation

  SUBROUTINE Connex_Comp(Msh,Verb)
    ! ----------------------------------
    ! RETURN : NONE
    ! ENTRY  : Mesh, LOGICAL
    ! ----------------------------------
    ! 'color' the mesh so that all cells are painted the same color if they are all part of the same connex_comp
    ! A component is connex iff there is no boundary separating it from itself
    ! A mesh is always connex. If the only boundary is on the outside the mesh will be painted as one color
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(INOUT) :: Msh
    LOGICAL, INTENT(IN), OPTIONAL :: Verb
    TYPE(Cell) :: Cell_
    CHARACTER(LEN=20) :: frmt
    INTEGER,    DIMENSION(Msh%Nb_Cell) :: influence_ring
    INTEGER :: nbr_influence, nbr_colored, id_last_seed, color
    INTEGER :: iCell, i_edg, n
    LOGICAL :: isvalid

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"================== Coloring ====================="
    end if;   end if

    Msh%Cells(:)%Color = 0    ! stored color of the triangles
    influence_ring = 0        ! neighbohood of the seed, the pile
    nbr_influence = 1         ! top of the pile 
    nbr_colored   = 0         ! number of colored triangles
    id_last_seed  = 1         ! last seed
    color = 1                 ! color of the CC
    n = 0

    DO WHILE(id_last_seed .LT. Msh%Nb_Cell)
      ! INIT THE SEED
      influence_ring(1)= id_last_seed;  nbr_influence =1;
      iCell = id_last_seed
      n =0

      ! loop on the rings of neighbors  
      DO WHILE(iCell .NE. 0 .AND. nbr_influence .GT. 0)
        n= n+1
        ! IF(mod(n,100) == 0) THEN; IF(present(Verb)) THEN; if(Verb .AND. Verbose) THEN; 
        !   Msh%Cells(:)%Cref = Msh%Cells(:)%color
        !   write(frmt,'("coloring_",i5,".mesh")') n
        !   CALL WriteMesh(frmt,Msh)
        ! END IF; END IF; END IF
        iCell = influence_ring(nbr_influence)
        Cell_ = Msh%Cells(iCell)
        ! if the element isn't colored, color it and add it's valid edges

        if(Cell_%Color==0) THEN 
      
        Cell_%Color = color; 
        DO i_Edg= 1,3
        
          ! an edge is valid if the edge isn't a border and the neighboring triangle isn't colored
          ! and it is not in the pile
          isvalid = valid_edge(Msh,Cell_,i_edg)
          if(isvalid .AND. .NOT. any(influence_ring(1:Nbr_influence-1) == Cell_%CNeigh(i_edg))) THEN
            ! if the edge is valid, add on top of the pile
            influence_ring(nbr_influence) = Cell_%CNeigh(i_edg)
            nbr_influence = nbr_influence + 1;
          END IF
        END DO
        nbr_colored = nbr_colored + 1;
        nbr_influence = nbr_influence - 1;
        Msh%Cells(iCell) = Cell_
        ! if the element is colored, skip to the next element
        ! the pile is one less high.

        else;  nbr_influence = nbr_influence - 1;

        END IF

      END DO
      Color = Color + 1
      id_last_seed = 0
      DO iCell = 1,Msh%Nb_Cell
        IF(Msh%Cells(iCell)%Color ==0 ) THEN; id_last_seed = iCell; EXIT; END IF
      END DO
      IF(id_last_seed == 0) EXIT
    END DO

  END SUBROUTINE Connex_Comp

  FUNCTION valid_edge(Msh,Cell_,i_edg)
    ! ----------------------------------
    ! RETURN : LOGICAL
    ! ENTRY  : Mesh, Cell, Integer
    ! ----------------------------------
    ! Check if the edge(i_edg) of Cell_ is 'valid' as 
    ! it isn't neigbouring the void
    ! it isn't a boundary
    ! it's neighbor is not already colored
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(IN) :: Msh
    TYPE(Cell), INTENT(IN) :: Cell_
    INTEGER,    INTENT(IN) :: i_edg

    TYPE(Cell)  :: Cell_Neigh
    LOGICAL :: valid_edge
    INTEGER :: iVer1, iVer2, edg

    valid_edge = .TRUE.

    ! is not a adjacent to void
    IF(Cell_%CNeigh(i_edg) == 0) THEN 
      valid_edge = .FALSE. 
      Return
    END IF

    ! is not a boundary edge
    iVer1 = Cell_%Sommets(tri2edg(i_edg,1))
    iVer2 = Cell_%Sommets(tri2edg(i_edg,2))
    edg = hash_find(iVer1,iVer2,Msh)

    IF(edg == 0) STOP "edg not found, Valid_edge"

    IF(Msh%EIsOnbdr(edg)) THEN 
      valid_edge = .FALSE. 
      Return
    END IF

    ! is not colored
    Cell_Neigh = Msh%Cells(Cell_%CNeigh(i_edg))
    IF(Cell_Neigh%color .NE. 0) THEN 
      valid_edge = .FALSE. 
      Return
    END IF

  END FUNCTION

  ! ====================================================================
  ! ====================================================================

  SUBROUTINE Lloyd(Msh,Msh_new, Msh_P,Verb)
    ! ----------------------------------
    ! RETURN : Mesh(Msh_New)
    ! ENTRY  : 2 Mesh(Msh, Msh_P), LOGICAL
    ! ----------------------------------
    ! Takes in two mesh : one polygonal( Voronoi, Msh ) and it's dual : one triangular (Primal, Msh_P) 
    ! those are not affected by the routine
    ! Calculates the Barycenter of Msh
    ! Places the new mesh's cell's seed at the centroids of Msh and creates a triangular mesh based on that 
    ! It then calculates the Voronoi of this mesh
    ! ----------------------------------
    IMPLICIT NONE
    TYPE(Mesh), INTENT(IN) :: Msh, Msh_P
    TYPE(Mesh), INTENT(OUT)::Msh_New
    LOGICAL, OPTIONAL, INTENT(IN) :: Verb

    TYPE(Mesh) :: Msh_temp, Msh_, Msh_2
    TYPE(Cell) :: nCell
    REAL(prec) :: surf_tri
    REAL(prec), DIMENSION(2) :: A,B
    INTEGER :: n,i

    ! Calcul Barycenter

    CALL Copy_Mesh(Msh,Msh_)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"calcul Barycenter"
    end if;   end if
    
    CALL Calc_Center(Msh_)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"Barycenter calculated"
    end if;   end if
    
    ! Def new Msh on Barycenter
    ! CALL ALLOCATE_Mesh(Msh_temp, Nb_Cell= 2, Nb_Ver= Msh_%Nb_Cell, Nb_Edg=Msh_%Nb_edg, Nb_EBdr = Msh_P%Nb_EBdr,Nb_VBdr= Msh_P%Nb_VBdr,max_neigh_Ver= Msh_P%max_neigh_Ver)
    CALL ALLOCATE_Mesh(Msh_temp, Nb_Cell= 2, Nb_Ver= Msh_%Nb_Cell + Msh_%Nb_Vbdr, Nb_Edg=Msh_%Nb_edg, Nb_EBdr = Msh_P%Nb_EBdr,Nb_VBdr= Msh_P%Nb_VBdr,max_neigh_Ver= Msh_P%max_neigh_Ver)

    Do n =1,Msh%Nb_Cell
      Msh_temp%Coord(n,:) = Msh%Cells(n)%Centroid(:)
      IF(Msh%Cells(n)%CIsOnBdr) Msh_temp%Coord(n,:) = Msh%Cells(n)%Generator
    END DO

    ! Do n=1,Msh%Nb_VBdr
    !   i = n+ Msh%NB_Cell
    !   print *,i
    !   Msh_temp%Coord(i,:) = Msh%Coord(Msh%VBdr(n),:)
    ! END DO
    

    Msh_temp%Nb_Cell = 0
    Msh_temp%Nb_Edg  = Msh_P%Nb_EBdr
    Msh_temp%Nb_Ver = Msh_%Nb_Cell! + Msh%Nb_VBdr
    Msh_temp%Nb_EBdr= Msh_P%Nb_EBdr
    Msh_temp%Bdr =    Msh_P%Bdr 
    Msh_temp%VBdr =   Msh_P%VBdr

    CALL WriteMesh("carre_comp.mesh",Msh_temp)

    IF(present(Verb)) then; if(Verb .AND. Verbose) then; 
      print *,"Nb_Ver :",Msh_temp%Nb_Ver
    end if;   end if


    CALL Mesh_Creation(Msh_temp,Msh_2, verb=.FALSE.)

    CALL msh_neighbors_Tri(Msh_2, Verb=verb)
    ! CALL Normal_Correction_OnBdr(Msh_2, Verb=verb)
    CALL Calc_center(Msh_2)
    CALL Calc_Surface(Msh_2)

    CALL Voronoi(Msh_2, Msh_New, Bdr_Cell= .TRUE., Verb=.FALSE.)
    
    Msh_New%Nb_Cell = Size(Msh_New%Cells(:))
    Msh_New%Nb_Ver  = Size(Msh_New%coord(:,1))
    

  END SUBROUTINE Lloyd

END MODULE Mod_Delaunay