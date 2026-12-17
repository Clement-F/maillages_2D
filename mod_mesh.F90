MODULE mod_mesh

    use mod_divers
    IMPLICIT NONE
    

    Contains 


    SUBROUTINE ReadMesh(namefile, Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Char, Mesh, Logical
        !----------------------------------------------------------- 
        !  READ MESH FROM .MESH FILE
        !  Msh%max_neigh_Cell = 3 (triangles)
        !  besoin de fixé Msh%max_neigh_Cell avant l'appel de cette fonction
        ! ----------------------------------------------------------------!


        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: namefile
        CHARACTER(LEN=15) :: blank
        REAL(prec) :: Rtemp
        TYPE(Cell) :: nCell
        TYPE(MESH), INTENT(INOUT) :: Msh
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        INTEGER :: io
        INTEGER :: i, dim, itemp

        itemp = 0; Msh%Nb_Cell= 0; Msh%Nb_EBdr=0; Msh%Nb_Edg=0

        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *, "Reading mesh file:", TRIM(namefile)
        end if;   end if

        OPEN(unit=10, file=TRIM(namefile), status='old', action='read', iostat=io)
        IF (io /= 0) THEN
            print *, "Error opening file. IOSTAT =", io
            STOP
        END IF
        
        IF (ALLOCATED(Msh%Vref)) DEALLOCATE(Msh%Vref)
        IF (ALLOCATED(Msh%Coord)) DEALLOCATE(Msh%Coord)
        IF (ALLOCATED(Msh%Cells)) DEALLOCATE(Msh%Cells)

        CALL JUMP(2,10)
        READ(10,*) dim 
        CALL JUMP(1,10)

        READ(10,*) Msh%Nb_Ver

        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *, "Number of vertices:", Msh%Nb_Ver
        end if;   end if

        ALLOCATE(Msh%Vref(Msh%Nb_Ver), Msh%Coord(Msh%Nb_Ver, 2), Msh%NbNeigh(Msh%Nb_Ver))
        IF(dim==2)READ(10,*) (Msh%Coord(i,1:2),         Msh%Vref(i),i=1,Msh%Nb_Ver)  
        IF(dim==3)READ(10,*) (Msh%Coord(i,1:2),Rtemp,   Msh%Vref(i),i=1,Msh%Nb_Ver)  

        Msh%x_deb = minval(Msh%Coord(:,1));    Msh%x_fin = maxval(Msh%Coord(:,1))
        Msh%y_deb = minval(Msh%Coord(:,2));    Msh%y_fin = maxval(Msh%Coord(:,2))

        READ(10,*) blank
        IF(TRIM(blank)=="Edges") THEN
            READ(10,*) Msh%Nb_Ebdr
            ALLOCATE(Msh%Bdr(Msh%Nb_Ebdr,2), Msh%Edg(Msh%Nb_Ebdr,2))
            CALL JUMP(Msh%Nb_Ebdr,10)
            ! DO i = 1, Msh%Nb_Ebdr
            !     READ(10,*) itemp
            !     ! Msh%Bdr(i)=i
            ! END DO
            
            READ(10,*) blank
        END IF

        IF(TRIM(blank)=="Cells" .OR. TRIM(blank)=='Triangles') THEN 
            READ(10,*) Msh%Nb_Cell

            if (present(Verb)) then; if(Verb .AND. Verbose) then;
                print *, "Number of cells:", Msh%Nb_Cell
            end if;   end if

            ALLOCATE(Msh%Cells(Msh%Nb_Cell))

            Msh%Cells(:) = Void_cell

            DO i = 1, Msh%Nb_Cell
                nCell =  Msh%Cells(i)

                ALLOCATE(nCell%Sommets(3), nCell%CNeigh(3), nCell%Cell2Edg(3), nCell%Coord(3,2))
                nCell%NbSom =3; nCell%index = i

                READ(10,*) nCell%Sommets(1:3),nCell%cref
                nCell%Coord(1:nCell%NbSom,:)  = Msh%Coord(nCell%Sommets,:)
                nCell%CNeigh(:) =0; nCell%Cell2Edg(:) =0
                Msh%Cells(i) = nCell

            END DO
        END IF


        IF(TRIM(blank)=="Quadrilaterals") THEN 
            READ(10,*) itemp

            if (present(Verb)) then; if(Verb .AND. Verbose) then;
                print *, "Number of cells:", Msh%Nb_Cell
            end if;   end if

            CALL REALLOC_Cells(Msh, Msh%Nb_Cell + itemp)
            ! IF(ALLOCATED(Msh%Cells)) DEALLOCATE(Msh%Cells)
            ! ALLOCATE(Msh%Cells(Msh%Nb_Cell + itemp))

            Msh%Cells(:) = Void_cell

            DO i = Msh%Nb_Cell+1, Msh%Nb_Cell + itemp
                nCell =  Msh%Cells(i)

                ALLOCATE(nCell%Sommets(4), nCell%CNeigh(4), nCell%Cell2Edg(4), nCell%Coord(4,2))
                nCell%NbSom =4; nCell%index = i

                READ(10,*) nCell%Sommets(1:4),nCell%cref
                nCell%Coord(1:nCell%NbSom,:)  = Msh%Coord(nCell%Sommets,:)
                nCell%CNeigh(:) =0; nCell%Cell2Edg(:) =0
                Msh%Cells(i) = nCell

            END DO
        END IF

        if (present(Verb)) then; if(Verb .AND. Verbose) then;
            print *, Msh%Cells(1)%Sommets(:)
        end if;   end if

        ! CALCUL DES VOISINS
        IF(itemp ==  0) THEN; CALL msh_neighbors_Tri(Msh,Verb)
        ELSE; CALL msh_neighbors(Msh,Verb)
        END IF 
        ! CALCUL DES CENTRES DES MAILLES
        CALL Calc_center(Msh)

    END SUBROUTINE ReadMesh

    SUBROUTINE Readvtk(namefile,Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Char, Mesh, Logical
        !----------------------------------------------------------- 
        !  READ MESH FROM .VTK FILE en format ASCII, POLYDATA
        !  Msh%max_neigh_Cell = 3 (triangles)
        !  besoin de fixé Msh%max_neigh_Cell avant l'appel de cette fonction
        ! ----------------------------------------------------------------!
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: namefile
        TYPE(MESH), INTENT(INOUT) :: Msh
        TYPE(Cell) :: jCell
        CHARACTER(LEN=1) :: blank
        INTEGER :: io
        INTEGER :: i, j, nb_Ele, j_temp
        INTEGER, ALLOCATABLE, DIMENSION(:,:) :: POLY, Som_
        INTEGER, ALLOCATABLE, DIMENSION(:)   :: NbSom_
        LOGICAL, ALLOCATABLE, DIMENSION(:)   :: isbdr
        LOGICAL, INTENT(IN), OPTIONAL :: Verb
        


        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *, "Reading VTK file:", TRIM(namefile)
        end if;   end if  

        OPEN(unit=10, file=TRIM(namefile), status='old', action='read', iostat=io)
        IF (io /= 0) THEN
            
            if (present(Verb)) then; if(Verb .AND. Verbose) then; 
                print *, "Error opening file. IOSTAT =", io
            end if;   end if  
            STOP
        END IF
        
        IF (ALLOCATED(Msh%Vref)) DEALLOCATE(Msh%Vref)
        IF (ALLOCATED(Msh%Coord)) DEALLOCATE(Msh%Coord)
        IF (ALLOCATED(Msh%NbNeigh)) DEALLOCATE(Msh%NbNeigh)
        IF (ALLOCATED(Msh%Ver2Cell)) DEALLOCATE(Msh%Ver2Cell)
        IF (ALLOCATED(Msh%Cells))   DEALLOCATE(Msh%Cells)

        CALL JUMP(4,10)  
        
        READ(10,*) blank, Msh%Nb_Ver, blank

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *,Msh%Nb_Ver
        end if;   end if  

        ALLOCATE(Msh%Vref(Msh%Nb_Ver), Msh%Coord(Msh%Nb_Ver, 2), Msh%NbNeigh(Msh%Nb_Ver))
        DO i = 1, Msh%Nb_Ver
            READ(10,*) Msh%Coord(i,1:2)
        END DO

        ! CALL JUMP(1,10)
        READ(10,*) blank, nb_Ele, j_temp

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *, nb_Ele, j_temp
        end if;   end if  
        ALLOCATE(POLY(nb_Ele, Msh%max_neigh_Cell), isbdr(nb_Ele))
        ALLOCATE(Som_(nb_Ele,Msh%max_neigh_Cell))
        ALLOCATE(NbSom_(nb_Ele))

        NbSom_ = 0
        Msh%Nb_EBdr =0

        DO i = 1, nb_Ele
            READ(10,*) NbSom_(i), Som_(i,1:NbSom_(i))
            IF(NbSom_(i) .GT. 1)  Som_(i,1:NbSom_(i)) = Som_(i,1:NbSom_(i)) +1

            IF(NbSom_(i) == 2) THEN
                isbdr(i) = .TRUE.
            ELSE
                isbdr(i) = .FALSE.
            END IF
        END DO

        Msh%Nb_EBdr = COUNT(isbdr)
        Msh%Nb_Cell = nb_Ele - Msh%Nb_EBdr

        ALLOCATE(Msh%Cells(Msh%nb_Cell))

        j = 1
        DO i = 1,nb_Ele; IF(.not. isbdr(i)) THEN
            jCell = Msh%Cells(j)
            jCell%NbSom = NbSom_(i); 
            ALLOCATE(jCell%Sommets(jCell%NbSom), jCell%Coord(jCell%NbSom,2))
            jCell%Sommets(:) = Som_(i,:)
            jCell%Coord(1:jCell%NbSom,:)  = Msh%Coord(jCell%Sommets,:)
            j = j + 1
        END IF; END DO

        ! CALCUL DES VOISINS
        CALL msh_neighbors_Tri(Msh,Verb)

        ! CALCUL DES CENTRES DES MAILLES
        CALL Calc_center(Msh)       

    END SUBROUTINE Readvtk

    SUBROUTINE ReadMsh(namefile,Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Char,Mesh, Logical
        !----------------------------------------------------------- 
        !   Reads namefile.msh 
        !   might handle a quad mesh (need testing)
        !----------------------------------------------------------- 

        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: namefile
        TYPE(MESH), INTENT(INOUT) :: Msh
        LOGICAL, INTENT(IN), OPTIONAL :: Verb
        TYPE(Cell) :: nCell
        INTEGER,DIMENSION(9) :: temp
        REAL(prec), DIMENSION(2) :: XX1
        REAL(prec) :: tempr
        INTEGER :: n,i, nface, NElem,ntype, pt, ios_back

        OPEN(11,file=TRIM(namefile),status="old")
        CALL JUMP(4,11)

        READ(11,*) Msh%Nb_Ver
        ALLOCATE(Msh%Coord(Msh%Nb_Ver,2), Msh%Vref(Msh%Nb_Ver), Msh%NbNeigh(Msh%Nb_Ver))
        
        Msh%x_deb =10._prec**prec
        Msh%y_deb =10._prec**prec
        Msh%x_fin=-10._prec**prec
        Msh%y_fin=-10._prec**prec

        !! Grid points allocation !!
        DO i=1,Msh%Nb_Ver
            READ(11,*) temp(1),XX1,tempr
            Msh%Coord(i,:)=XX1
            Msh%Vref(i)=0
            Msh%nbneigh(i)=0
        END DO

        Msh%x_deb = minval(msh%Coord(:,1)); Msh%x_fin = maxval(msh%Coord(:,1))
        Msh%y_deb = minval(msh%Coord(:,2)); Msh%y_fin = maxval(msh%Coord(:,2))

        CALL JUMP(2,11)


        !! Determine the number of tri !!
        READ(11,*) NElem

        ! ALLOCATE(Msh%Edg(Msh%Nb_Cell,2),Msh%EIsOnBdr(Msh%Nb_Cell))
        ALLOCATE(Msh%Bdr(NElem,2),Msh%Eref(NElem),Msh%EIsOnBdr(NElem))
        Msh%Nb_Ebdr=0
        Msh%Nb_Edg =0

        bcl_face:DO nface=1,NElem
        READ(11,*) temp(1:7)

        IF (temp(2)/=1) EXIT bcl_face
            msh%NB_EBdr=msh%NB_EBdr+1
            Msh%Bdr(msh%NB_EBdr,:)=(/temp(6),temp(7)/)
            Msh%Eref(msh%NB_EBdr)=temp(4)
            Msh%Vref(temp(6))=temp(4)
        END DO bcl_face

        ! nb_face_bdr_gmsh=nb_bdr_edges     ! Number of bdry faces !
        Msh%Nb_Cell = nelem-Msh%Nb_Ebdr    ! Number of cells      !
        ALLOCATE(Msh%Cells(Msh%Nb_Cell))

        CLOSE(11)
        OPEN(11,file=TRIM(namefile),status="old")
        CALL JUMP(8+Msh%Nb_Ver+Msh%Nb_EBdr,11)

        !! Mesh nodes and number of neighboring cells of the node !!
        DO n=1,Msh%Nb_Cell
            READ(11,*) temp(1:8)

            BACKSPACE(11, IOSTAT=ios_back)
            IF (ios_back /= 0) THEN
                WRITE(*,*) "ERROR IN BACKSPACE IN  SUBROUTINE ReadMsh"
                STOP
            END IF

            nCell = Msh%Cells(n)
            ntype=temp(2)+1
            nCell%NbSom=ntype
            ALLOCATE(nCell%Sommets(ntype),nCell%CNeigh(ntype), nCell%Cell2Edg(ntype), nCell%Coord(ntype,2))
            ! ALLOCATE(mesh(ncell)%length(ntype),mesh(ncell)%Normal(ntype,2))
            
            READ(11,*) temp(1:5+ntype)
            nCell%Cref              = temp(4)
            nCell%Sommets(1:ntype)  = temp(6:5+ntype)
            nCell%Coord(1:ntype,:)  = Msh%Coord(nCell%Sommets,:)

            DO i=1,ntype
                pt=nCell%Sommets(i)
                Msh%NbNeigh(pt)=Msh%NbNeigh(pt)+1
            END DO
            nCell%index = temp(1) - Msh%Nb_EBdr
            Msh%Cells(n)=nCell
        END DO

        CLOSE(11)

        ! CALCUL DES VOISINS
        CALL msh_neighbors_Tri(Msh,Verb=Verb)

        ! CALCUL DES CENTRES DES MAILLES
        CALL Calc_center(Msh)     

    END SUBROUTINE ReadMsh

    SUBROUTINE WriteMesh(namefile, Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Char, Mesh, Logical
        !----------------------------------------------------------- 
        !   Writes namefile.mesh
        !   only writes triangular mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: namefile
        TYPE(MESH), INTENT(IN) :: Msh
        TYPE(Cell) :: iCell
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        INTEGER :: i
        CHARACTER(LEN=1) :: blank

        blank =""
        OPEN(unit=20, File=namefile, status="unknown")

        WRITE(20,'(A)') "MeshVersionFormatted 2"
        WRITE(20,'(A)') blank
        WRITE(20,'(A)') "Dimension 2"
        WRITE(20,'(A)') blank

        WRITE(20,'(A)') "Vertices"
        WRITE(20,'(I10)') Msh%NB_Ver
        DO i = 1, Msh%NB_Ver
            WRITE(20,'(2F15.6,I3," ")') Msh%Coord(i,:), 0
        END DO
        WRITE(20,'(A)') blank


        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
        print *,"nb Edges, boundary : ", Msh%Nb_Edg, Msh%Nb_EBdr
        print *,Msh%Nb_Edg > 0 , ANY(Msh%EIsOnBdr(:)) , (Msh%Nb_Edg .LE. Size(Msh%EISOnBdr))
        end if;   end if

        IF(Msh%Nb_EBdr > 0 .AND. ANY(Msh%EIsOnBdr(:)) .AND. (Msh%Nb_EBdr .LE. Size(Msh%EISOnBdr))) THEN 
        WRITE(20,'(A)') "Edges"
        WRITE(20,'(I10)') Msh%Nb_EBdr

        DO i = 1, Msh%Nb_EBdr
            WRITE(20,'(2I10,I3," ")') Msh%Bdr(i,:), 2
        END DO

        WRITE(20,'(A)') blank
        END IF


        IF(Msh%Nb_Cell > 0 .AND. Msh%Nb_Cell .LE. Size(Msh%Cells(:))) THEN 
        
        WRITE(20,'(A)') "Triangles"
        WRITE(20,'(I10)') Msh%Nb_Cell
        DO i = 1, Msh%Nb_Cell
            iCell = Msh%Cells(i)
            WRITE(20,'(3I10,I3," ")') iCell%Sommets(:), iCell%Cref
        END DO
        WRITE(20,'(A)') blank
        END IF

        Close(20)

        if (present(Verb)) then; if(Verb .AND. Verbose) then; 
            print *, "Mesh written to file:", TRIM(namefile)
        end if;   end if  

    END SUBROUTINE WriteMesh

    SUBROUTINE Write_vtk(fichier,Msh,Verb)
        !******** Creation du fichier paraview qui represente la grille ************
        !** Sens des variables : 
        !       fichier = nom du fichier dans lequel mettre le maillage
        !       Msh%NB_Ver = nombre de Msh%Sommets
        !       xs,ys = coordonnées des Msh%Sommets
        !       Msh%Nb_Cell = nombre de mailles
        !       Msh%Sommets = tableau des Msh%Sommets de chaque maille
        !       Msh%NbBdr = nombre d'aretes sur le bord du maillage
        !       Msh%Bdr = tableau des aretes sur le bord du maillage
        !** Sortie : fichier paraview en format .vtk (ASCII, POLYDATA)
        !**************************************

        CHARACTER(LEN=*) :: fichier
        Character(LEN=1) :: blank

        TYPE(MESH), INTENT(INOUT) :: Msh
        TYPE(Cell) :: iCell
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        INTEGER :: i, j

        blank = ""
        OPEN(unit=21, File=fichier, status="unknown")
        WRITE(21,"(A)") "# vtk DataFile Version 2.0"
        WRITE(21,"(A)") "Grille"
        WRITE(21,"(A)") "ASCII"

        WRITE(21,"(A)") "DATASET POLYDATA"
        WRITE(21,"(A,I10,X,A)") "POINTS",Msh%NB_Ver,"float"
        DO i=1, Msh%NB_Ver
        WRITE(21,"(F16.8,F16.8,F16.8)") Msh%Coord(i,1:2),0D0
        ENDDO
        write(21,"(A)") blank

        ! WRITE(21,"(A,I10,X,I10)") "POLYGONS",Msh%Nb_Cell+Msh%Nb_EBdr,Msh%Nb_Cell*4+Msh%Nb_EBdr*3
        ! WRITE(21,"(A,I10,X,I10)") "POLYGONS",Msh%Nb_Cell,Msh%Nb_Cell*4
        WRITE(21,"(A,I10,X,I10)") "POLYGONS",Msh%Nb_Cell,Sum(Msh%Cells%NbSom)+ Msh%Nb_Cell
        
        
        ! bcl_edg :DO i=1, Msh%Nb_EBdr
        ! IF(Msh%Bdr(i) == 0) Exit bcl_edg
        ! IF(Msh%Edg(Msh%Bdr(i),1) == 0 .AND. Msh%Edg(Msh%Bdr(i),2) ==0) Exit bcl_edg
        ! WRITE(21,*) 2,(Msh%Edg(Msh%Bdr(i),j)-1,j=1,2)
        ! ENDDO bcl_edg

        DO i=1, Msh%Nb_Cell
            iCell = Msh%Cells(i)
        WRITE(21,*) iCell%NbSom,(iCell%Sommets(j)-1,j=1,iCell%NbSom)
        ENDDO

        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "VTK file written:", TRIM(fichier)
        end if;   end if  

        CLOSE(21)

    END SUBROUTINE Write_vtk

    SUBROUTINE msh_neighbors_Tri(Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, Logical
        !----------------------------------------------------------- 
        !   Add all the neighbors properties to the mesh
        !   Only works for triangular mesh
        !   works based on a hash table
        !   a boundary is classified as such if it neighbours nothing on one side
        !----------------------------------------------------------- 

        IMPLICIT NONE
        TYPE(MESH), INTENT(INOUT) :: Msh
        LOGICAL, INTENT(IN), OPTIONAL :: Verb
        TYPE(Cell) :: iTri, jTri
        INTEGER :: iEdg, jEdg
        INTEGER :: iVer1, iVer2, jVer1, jVer2
        INTEGER :: i,j,k,j_hsh
        INTEGER, DIMENSION(3,2), PARAMETER :: tri2edg = reshape([2,3,1, 3,1,2], [3,2])
        REAL(prec),DIMENSION(2) :: normal, dir

        Msh%SizHead = 2*Msh%NB_Ver
        Msh%Nb_Edg = Msh%Nb_Ver + Msh%Nb_Cell -1 +1
        Msh%NbrObj = 0;


        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Check allocation"
        end if;   end if  

        IF(ALLOCATED(Msh%Edg))      DEALLOCATE(Msh%Edg)
        IF(ALLOCATED(Msh%EdgNeigh)) DEALLOCATE(Msh%EdgNeigh)
        IF(ALLOCATED(Msh%EIsOnBdr)) DEALLOCATE(Msh%EIsOnBdr)
        IF(ALLOCATED(Msh%VIsOnBdr)) DEALLOCATE(Msh%VIsOnBdr)
        IF(ALLOCATED(Msh%CIsOnBdr)) DEALLOCATE(Msh%CIsOnBdr)
        IF(ALLOCATED(Msh%LstObj))   DEALLOCATE(Msh%LstObj)
        IF(ALLOCATED(Msh%Head))     DEALLOCATE(Msh%Head)

        ALLOCATE(Msh%LstObj  (Msh%Nb_Edg+1,5),   Msh%Edg     (Msh%Nb_Edg,2),Msh%EdgNeigh(Msh%Nb_Edg,2), Msh%Head(Msh%SizHead+1))
        ALLOCATE(Msh%EIsOnBdr(Msh%Nb_Edg),       Msh%VIsOnBdr(Msh%Nb_Ver),  Msh%CIsOnBdr(Msh%Nb_Cell))



        Msh%Head = 0;   Msh%EdgNeigh = 0; Msh%LstObj = 0;   Msh%NbNeigh = 0


        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Calculating neighbors"
        end if;   end if  

        DO i = 1, Msh%Nb_Cell;   
            iTri = Msh%Cells(i)
            DO iEdg = 1, 3

                iVer1 = iTri%Sommets(tri2edg(iEdg,1))
                iVer2 = iTri%Sommets(tri2edg(iEdg,2))

                j_hsh = hash_find(iVer1,iVer2,Msh, Verb=.False.)

                ! print *,iTri%index, j_hsh, iVer1,iVer2
                IF(j_hsh /= 0) THEN !Edge found in hashtable (update)

                    CALL hash_add(iVer1,iVer2,iTri%index,Msh,j_hsh)
                    jTri = Msh%Cells(Msh%LstObj(j_hsh,3))
                    iTri%CNeigh(iEdg) = jTri%index
                    iTri%Cell2Edg(iEdg) = j_hsh

                    DO jEdg = 1, 3
                        jVer1 = jTri%Sommets(tri2edg(jEdg,1))
                        jVer2 = jTri%Sommets(tri2edg(jEdg,2))
                        IF((jVer1 == iVer1 .AND. jVer2 == iVer2) .OR. (jVer1 == iVer2 .AND. jVer2 == iVer1)) THEN
                            jTri%CNeigh(jEdg) = iTri%index
                            jTri%Cell2Edg(jEdg) = j_hsh
                        END IF
                    END DO
                    Msh%Cells(jTri%index) = jTri

                ELSE    !Edge not found in hashtable (add)

                    CALL hash_add(iVer1,iVer2,iTri%index,Msh,0)
                END IF
            END DO 
            Msh%Cells(i) = iTri
        END DO

        Msh%Nb_Edg = Msh%NbrObj
        Msh%EIsOnBdr = Msh%LstObj(:,4) == 0
        Msh%Nb_EBdr = COUNT(Msh%EIsOnBdr)
        
        ! print *, Msh%Nb_Ver, Msh%NbNeigh(1:Msh%Nb_Ver)
        Msh%max_neigh_Ver = maxval(Msh%NbNeigh(1:Msh%Nb_Ver))
        
        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Maximum number of neighbors for a vertex:", Msh%max_neigh_Ver,' : ', maxloc(Msh%NbNeigh(:))
        end if;   end if  

        ! CALL Calc_center(Msh)

        ! print *,Msh%Bdr
        
        IF(ALLOCATED(Msh%VNeigh))   DEALLOCATE(Msh%VNeigh)
        IF(ALLOCATED(Msh%Bdr))      DEALLOCATE(Msh%Bdr)
        IF(ALLOCATED(Msh%Ver2Cell)) DEALLOCATE(Msh%Ver2Cell)

        ALLOCATE(Msh%VNeigh(Msh%Nb_Ver, Msh%max_neigh_Ver), Msh%Bdr(Msh%Nb_EBdr,2))
        ALLOCATE(Msh%Ver2Cell(Msh%Nb_Ver, Msh%max_neigh_Ver))

        Msh%Ver2Cell = 0;        Msh%NbNeigh = 0
        DO i = 1, Msh%Nb_Cell
            iTri = Msh%Cells(i)
            Msh%NbNeigh(iTri%Sommets(:)) = Msh%NbNeigh(iTri%Sommets(:)) + 1
            DO k = 1,3; Msh%Ver2Cell(iTri%Sommets(k),Msh%NbNeigh(iTri%Sommets(k))) = iTri%index;            END DO
        END DO

        Msh%VIsOnBdr(:) = .FALSE.
        Msh%EIsOnBdr(:) = .FALSE.
        Msh%CIsOnBdr(:) = .FALSE.
        Msh%Cells%CIsOnBdr = .FALSE.
        Msh%NbNeigh = 0;        Msh%Nb_EBdr = 0

        DO iEdg = 1, Msh%Nb_Edg

            iVer1 = Msh%Edg(iEdg,1)
            iVer2 = Msh%Edg(iEdg,2)

            IF(iVer1 == 0 .OR. iVer2 == 0) Exit

            ! print *, iEdg, Msh%Edg(iEdg,:)
            Msh%NbNeigh(iVer1) = Msh%NbNeigh(iVer1) + 1
            Msh%NbNeigh(iVer2) = Msh%NbNeigh(iVer2) + 1

            Msh%VNeigh(iVer1,Msh%NbNeigh(iVer1)) = iVer2
            Msh%VNeigh(iVer2,Msh%NbNeigh(iVer2)) = iVer1
            IF(Msh%EdgNeigh(iEdg,2) == 0) THEN
                Msh%EIsOnBdr(iEdg) = .TRUE.

                iTri  = Msh%Cells(Msh%EdgNeigh(iEdg,1))
                Msh%CIsOnBdr(iTri%index) = .TRUE.
                iTri%CIsOnBdr  = .TRUE.
                Msh%VIsOnBdr(iVer1) = .TRUE.
                Msh%VIsOnBdr(iVer2) = .TRUE.

                Msh%Nb_EBdr = Msh%Nb_EBdr + 1
                Msh%Bdr(Msh%Nb_EBdr,1:2) = Msh%Edg(iEdg,1:2)
                ! dir = Msh%Coord(Msh%Bdr(Msh%Nb_EBdr,2),:)-Msh%Coord(Msh%Bdr(Msh%Nb_EBdr,1),:)
                ! normal(1) = dir(2); normal(2) = -dir(1)
                ! dir = iTri%barycenter -Msh%Coord(Msh%Bdr(Msh%Nb_EBdr,1),:)
                ! IF(det(normal, dir) .LT. eps0) THEN
                !     Msh%Bdr(Msh%Nb_EBdr,1) = Msh%Edg(iEdg,2)
                !     Msh%Bdr(Msh%Nb_EBdr,2) = Msh%Edg(iEdg,1)
                ! END IF
                Msh%Cells(Msh%EdgNeigh(iEdg,1)) = iTri
            END IF
        END DO

        Msh%Nb_EBdr = COUNT(Msh%EIsOnBdr)
        Msh%Nb_Vbdr = COUNT(Msh%VIsOnBdr)
        Msh%Nb_CBdr = COUNT(Msh%CIsOnBdr)

        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *,Msh%Nb_Edg, "edges and", Msh%Nb_EBdr, "boundary edges found."
        end if;   end if  
        IF(ALLOCATED(Msh%VBdr)) DEALLOCATE(Msh%VBdr)
        ALLOCATE(Msh%VBdr(Msh%Nb_Vbdr))

        i = 0
        DO iVer1 = 1,Msh%Nb_Ver
            IF(Msh%VIsOnBdr(iVer1)) THEN 
                i = i + 1
                Msh%Vbdr(i) = iVer1                
                Msh%NbNeigh(iVer1) = Msh%NbNeigh(iVer1) - 1
            END IF
        END DO

        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Neighbors calculated successfully."
        end if;   end if  

    END SUBROUTINE msh_neighbors_Tri

    SUBROUTINE msh_neighbors(Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, Logical
        !----------------------------------------------------------- 
        !   Add all the neighbors properties to the mesh
        !   Works for polygonal mesh but might handle a triangular mesh slower than its counterparts
        !   works based on a hash table
        !   a boundary is classified as such if it neighbours nothing on one side
        !   Some neighbours properties might not be conserved for a triangular mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(MESH), INTENT(INOUT) :: Msh
        LOGICAL, INTENT(IN), OPTIONAL :: Verb
        TYPE(Cell) :: iCell,jCell

        REAL(prec), DIMENSION(2) :: normal,dir
        INTEGER :: iEdg, jEdg
        INTEGER :: iVer1, iVer2, jVer1, jVer2
        INTEGER :: j_hsh
        INTEGER :: i,j



        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *,"using msh_neighbors function"
        end if;   end if  

        

        Msh%SizHead = 2*Msh%NB_Ver
        Msh%Nb_Edg = Msh%Nb_Ver + Msh%Nb_Cell -1 +1  +500
        Msh%NbrObj = 0;


        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Check allocation"
        end if;   end if  

        IF(ALLOCATED(Msh%Edg))      DEALLOCATE(Msh%Edg)
        IF(ALLOCATED(Msh%EdgNeigh)) DEALLOCATE(Msh%EdgNeigh)
        IF(ALLOCATED(Msh%EIsOnBdr)) DEALLOCATE(Msh%EIsOnBdr)
        IF(ALLOCATED(Msh%VIsOnBdr)) DEALLOCATE(Msh%VIsOnBdr)
        IF(ALLOCATED(Msh%CIsOnBdr)) DEALLOCATE(Msh%CIsOnBdr)
        IF(ALLOCATED(Msh%LstObj))   DEALLOCATE(Msh%LstObj)
        IF(ALLOCATED(Msh%Head))     DEALLOCATE(Msh%Head)


        ALLOCATE(Msh%LstObj  (Msh%Nb_Edg+1,5),   Msh%Edg     (Msh%Nb_Edg,2), Msh%EdgNeigh(Msh%Nb_Edg,2), Msh%Head(Msh%SizHead+1))
        ALLOCATE(Msh%EIsOnBdr(Msh%Nb_Edg),       Msh%VIsOnBdr(Msh%Nb_Ver),   Msh%CIsOnBdr(Msh%Nb_Cell))
        Msh%Head = 0;   Msh%EdgNeigh = 0; Msh%LstObj = 0; Msh%EIsOnBdr = .FALSE.; Msh%NbNeigh = 0
        ! Msh%LstObj(:,3:4) = -1

        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Calculating neighbors"
        end if;   end if  

        DO i = 1, Msh%Nb_Cell
            iCell = Msh%Cells(i)
            ! print *, i, iCell%NbSom,'|', iCell%Sommets
            DO iEdg = 1, iCell%NbSom

                iVer1 = iCell%Sommets(mod(iEdg,   iCell%NbSom)+1)
                iVer2 = iCell%Sommets(mod(iEdg+1, iCell%NbSom)+1)

                j_hsh = hash_find(iVer1,iVer2,Msh)

                IF(j_hsh /= 0) THEN
                    CALL hash_add(iVer1,iVer2,iCell%index,Msh,j_hsh)
                    jCell = Msh%Cells(Msh%LstObj(j_hsh,3))
                    iCell%CNeigh(iEdg) = jCell%index
                    iCell%Cell2Edg(iEdg) = j_hsh

                    ! print *, jCell%index, jCell%NbSom,'|', jCell%Sommets

                    DO jEdg = 1, jCell%NbSom
                        jVer1 = jCell%Sommets( mod(jEdg,   jCell%NbSom)+1)
                        jVer2 = jCell%Sommets( mod(jEdg+1, jCell%NbSom)+1)
                        IF((jVer1 == iVer1 .AND. jVer2 == iVer2) .OR. (jVer1 == iVer2 .AND. jVer2 == iVer1)) THEN
                            jCell%CNeigh(jEdg) = iCell%index
                            jCell%Cell2Edg(jEdg) = j_hsh
                        END IF
                    END DO
                    Msh%Cells(jCell%index) = jCell
                ELSE
                    CALL hash_add(iVer1,iVer2,iCell%index,Msh,0)
                END IF
            END DO
            Msh%Cells(i) = iCell
        END DO

        ! OUTS the whole hashtable
        ! Do i =1,Msh%Nb_Edg
        !     print *,Msh%LstObj(i,:)
        ! END DO

        Msh%Nb_Edg = Msh%NbrObj
        Msh%max_neigh_Ver = maxval(Msh%NbNeigh)  ! Each edge contributes to two vertices, so divide by 2
        Msh%EIsOnBdr = (Msh%LstObj(:,4) == 0)
        Msh%Nb_EBdr = COUNT(Msh%EIsOnBdr)
        
        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print*, Msh%max_neigh_Ver,"max nb neigh :"  ! "Nb of boundary",Msh%Nb_EBdr
        end if;   end if  

        ! CALL Calc_center(Msh)
        
        IF(ALLOCATED(Msh%VNeigh))   DEALLOCATE(Msh%VNeigh)
        IF(ALLOCATED(Msh%Bdr))      DEALLOCATE(Msh%Bdr)
        IF(ALLOCATED(Msh%Ver2Cell)) DEALLOCATE(Msh%Ver2Cell)

        ALLOCATE(Msh%VNeigh(Msh%Nb_Ver, Msh%max_neigh_Ver), Msh%Bdr(Msh%Nb_EBdr,2))
        ALLOCATE(Msh%Ver2Cell(Msh%Nb_Ver, Msh%max_neigh_Ver))

        Msh%Ver2Cell = 0;        Msh%NbNeigh = 0
        DO i = 1, Msh%Nb_Cell
            iCell = Msh%Cells(i)
            Msh%NbNeigh(iCell%Sommets(1:iCell%NbSom)) = Msh%NbNeigh(iCell%Sommets(1:iCell%NbSom)) + 1
            DO j=1, iCell%NbSom
                Msh%Ver2Cell(iCell%Sommets(j),Msh%NbNeigh(iCell%Sommets(j))) = iCell%index
            END DO
        END DO

        Msh%VIsOnBdr(:) = .FALSE.
        Msh%CIsOnBdr(:) = .FALSE.
        Msh%Cells%CIsOnBdr = .FALSE.

        Msh%NbNeigh = 0;        Msh%Nb_EBdr = 0
        DO iEdg = 1, Msh%Nb_Edg

            iVer1 = Msh%Edg(iEdg,1)
            iVer2 = Msh%Edg(iEdg,2)
                ! print *, Msh%EdgNeigh(iEdg,1),':',iVer1,iVer2
            IF(iVer1 == 0 .OR. iVer2 == 0) EXIT
            Msh%NbNeigh(iVer1) = Msh%NbNeigh(iVer1) + 1
            Msh%NbNeigh(iVer2) = Msh%NbNeigh(iVer2) + 1

            Msh%VNeigh(iVer1,Msh%NbNeigh(iVer1)) = iVer2
            Msh%VNeigh(iVer2,Msh%NbNeigh(iVer2)) = iVer1
            IF(Msh%EdgNeigh(iEdg,2) == 0) THEN

                iCell = Msh%Cells(Msh%EdgNeigh(iEdg,1))
                Msh%CIsOnBdr(iCell%index) = .TRUE.
                iCell%CIsOnBdr  = .TRUE.
                Msh%VIsOnBdr(iVer1) = .TRUE.
                Msh%VIsOnBdr(iVer2) = .TRUE.

                Msh%Nb_EBdr = Msh%Nb_EBdr + 1
                Msh%Bdr(Msh%Nb_EBdr,1:2) = Msh%Edg(iEdg,1:2)

                ! dir = Msh%Coord(Msh%Bdr(Msh%Nb_EBdr,2),:)-Msh%Coord(Msh%Bdr(Msh%Nb_EBdr,1),:)
                ! normal(1) = dir(2); normal(2) = -dir(1)
                ! ! print *,iCell%index,iCell%barycenter
                ! dir = iCell%barycenter -Msh%Coord(Msh%Bdr(Msh%Nb_EBdr,1),:)
                ! IF(det(normal, dir) .LT. eps0) THEN
                !     Msh%Bdr(Msh%Nb_EBdr,1) = Msh%Edg(iEdg,2)
                !     Msh%Bdr(Msh%Nb_EBdr,2) = Msh%Edg(iEdg,1)
                ! END IF
                ! Msh%Cells(Msh%EdgNeigh(iEdg,1)) = iCell

                Msh%Cells(iCell%index) = iCell
            END IF

        END DO

        Msh%Nb_CBdr = COUNT(Msh%Cells%CIsOnBdr)
        Msh%Nb_Vbdr = COUNT(Msh%VIsOnBdr)

        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *,Msh%Nb_Edg, "edges and", Msh%Nb_EBdr, "boundary edges found."
            print *,Msh%Nb_Vbdr,"vertices on boundary"
            print *,Msh%Nb_CBdr,"cells on boundary"
        end if;   end if  

        IF(ALLOCATED(Msh%VBdr)) DEALLOCATE(Msh%VBdr)
        ALLOCATE(Msh%VBdr(Msh%Nb_Vbdr))

        i = 0
        DO iVer1 = 1,Msh%Nb_Ver
            IF(Msh%VIsOnBdr(iVer1)) THEN 
                i = i + 1
                Msh%Vbdr(i) = iVer1                
                Msh%NbNeigh(iVer1) = Msh%NbNeigh(iVer1) - 1
            END IF
        END DO


        if (present(Verb)) then; if(Verb .AND. Verbose) then;  
            print *, "Neighbors calculated successfully."
        end if;   end if  


    END SUBROUTINE msh_neighbors

    SUBROUTINE OUTMESH(Msh)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh
        !----------------------------------------------------------- 
        !   Gives in order
        !   The list of Vertex if it is on the boundary, the cells it belongs to etc..
        !   THe list of cells, if it is on the boundayr, the vertex it's made of etc..
        !----------------------------------------------------------- 
        IMPLICIT NONE

        TYPE(MESH) :: Msh
        TYPE(Cell) :: iCell
        INTEGER :: i
        INTEGER ::iVer,iEdg

        print *,"Vertex"
        DO iVer=1,Msh%Nb_Ver
            print *,'-----------------------------------------'
            print *,iVer,'on Bdr:',Msh%VIsOnBdr(iVer),'Neighbors :',Msh%VNeigh(iVer,:)
            print *,"between cells :",Msh%Ver2Cell(iVer,:)
            write(*,'("at coord", 2f8.4 )')Msh%Coord(iVer,:)
        END DO

        print *,"========================================================="
        print *,"========================================================="
        print *,"Cells"
        DO i=1,Msh%Nb_Cell
            iCell = Msh%Cells(i)
            print *,'--------------'
            print *,iCell%index,'on Bdr:',iCell%CIsOnBdr,'Neighbors :',iCell%CNeigh(:)
            print *,"made of :",iCell%Sommets(:)
            write(*,'("at coord", 2f8.4 )')iCell%StarCenter(:)
        END DO

    END SUBROUTINE

    SUBROUTINE Voronoi(Msh_P,Msh,Bdr_Cell,Verb)
        !----------------------------------------------------------- 
        !   RETURN : Mesh(Msh)
        !   ENTRY  : Mesh(Msh_P), Logical
        !----------------------------------------------------------- 
        !   Writes the Voronoi dual to Msh_P (primal)
        !   might reorder the cell's vertex (gift_wrapping)
        !   All boundary vertex are also seed to the new mesh
        !   All midpoints of boundary edges are points of the new mesh
        !----------------------------------------------------------- 
        IMPLICIT NONE
        Type(MESH), INTENT(IN)  :: Msh_P
        TYPE(MESH), INTENT(OUT) :: Msh
        LOGICAL, INTENT(IN)     :: Bdr_Cell
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        TYPE(Cell) :: iCell,jCell

        INTEGER :: iEdg, ind
        INTEGER ::  Ver_Pi, Ver_Pj, Ver_Di, Ver_Dj      !Ver_Pi = Cell_Di
        INTEGER :: Cell_Pi,Cell_Pj,Cell_Di,Cell_Dj      !Ver_Di = Cell_Pi   Sauf sur le bord

        INTEGER, DIMENSION(3) :: ID
        REAL(prec), DIMENSION(2) :: i_To_j,j_To_k, Coord_j, i_To_jd
        INTEGER, DIMENSION(3,2), PARAMETER :: tri2edg = reshape([2,3,1, 3,1,2], [3,2])
        INTEGER, DIMENSION(2) :: Edg
        INTEGER, ALLOCATABLE, DIMENSION(:) :: Sommets
        INTEGER :: i,j, Ver,Ver_i, NbEdg, loc

        Msh%Nb_Cell= Msh_P%Nb_Ver  - Msh_P%Nb_VBdr
        Msh%NB_Ver = Msh_P%Nb_Cell + Msh_P%Nb_VBdr

        IF(Bdr_Cell) Msh%Nb_Cell    = Msh_P%Nb_Ver
        IF(Bdr_Cell) Msh%NB_Ver     = Msh_P%Nb_Cell + Msh_P%Nb_VBdr + Msh_P%Nb_EBdr 

        Msh%Nb_Edg          = Msh%NB_Ver + Msh%Nb_Cell -2 +1 +20 !Caractéristique -2 + Vide + Survive
        Msh%max_neigh_Cell  = Msh_P%max_neigh_Ver
        Msh%max_neigh_Ver   = Msh_P%max_neigh_Cell   
        Msh%Nb_Ebdr         = 2*Msh_P%Nb_Ebdr   ! Chaque arête du bord est divisé en deux autres arête du bord

        ALLOCATE(Msh%Coord(Msh%NB_Ver,2))
        ALLOCATE(Msh%Vref(Msh%NB_Ver),      Msh%NbNeigh(Msh%NB_Ver), Msh%VNeigh(Msh%NB_Ver, max(Msh%max_neigh_Ver, Msh_P%max_neigh_Ver)), Msh%Ver2Cell(Msh%NB_Ver, max(Msh%max_neigh_Ver, Msh_P%max_neigh_Ver)))
        ALLOCATE(Msh%Edg(Msh%Nb_Edg,2),     Msh%EdgNeigh(Msh%Nb_Edg,2), Msh%VBdr(Msh%Nb_Ver))
        ALLOCATE(Msh%Cells(Msh%Nb_Cell))

        ! assign dual vertex 
        DO i =1,Msh_P%Nb_Cell
            iCell = Msh_P%Cells(i)
            Msh%Vref(i)                     = iCell%Cref
            Msh%NbNeigh(i)                  = iCell%NbSom
            Msh%VNeigh(i,1:iCell%NbSom)     = iCell%CNeigh(1:iCell%NbSom)
            Msh%Coord(i,1:2)                = iCell%Centroid(1:2)
            Msh%Ver2Cell(i,1:iCell%NbSom)   = iCell%Sommets(1:iCell%NbSom)
        END DO

        IF(.NOT. Bdr_Cell) THEN;    DO i=1,Msh_P%Nb_VBdr
            j = i+Msh_P%Nb_Cell
            Ver = Msh_P%VBdr(i)
            Msh%VBdr(i) = j
            Msh%Vref(j)                         = Msh_P%Vref(Ver)
            Msh%NbNeigh(j)                      = Msh_P%NbNeigh(Ver)
            Msh%VNeigh(j,1:Msh_P%NbNeigh(Ver))  = Msh_P%VNeigh(Ver,1:Msh_P%NbNeigh(Ver))
            Msh%Coord(j,1:2)                    = Msh_P%Coord(Ver,1:2)
            Msh%Ver2Cell(j,1:Msh_P%NbNeigh(Ver))= Msh_P%Ver2Cell(Ver,1:Msh_P%NbNeigh(Ver))
        END DO; END IF

        ! assign dual Cells

        IF(Bdr_Cell) THEN
            DO i=1,Msh_P%Nb_Ver
                iCell       = Msh%Cells(i)
                iCell%index = i
                iCell%NbSom = Msh_P%NbNeigh(i)
                iCell%CIsOnBdr = Msh_P%VIsOnBdr(i)
                iCell%CRef      = Msh_P%VRef(i)
                
                IF(iCell%CIsOnBdr) ALLOCATE(iCell%Sommets(iCell%NbSom+3),    iCell%CNeigh(iCell%NbSom+3),  iCell%Cell2Edg(iCell%NbSom+3), iCell%Coord(iCell%NbSom+3,2))
                IF(.NOT. iCell%CIsOnBdr) ALLOCATE(iCell%Sommets(iCell%NbSom),    iCell%CNeigh(iCell%NbSom),  iCell%Cell2Edg(iCell%NbSom), iCell%Coord(iCell%NbSom,2))

                iCell%Sommets(1:iCell%NbSom)= Msh_P%Ver2Cell(i,1:iCell%NbSom)
                iCell%CNeigh(1:iCell%NbSom) = Msh_P%VNeigh(i,1:iCell%NbSom)
                iCell%StarCenter(:) = Msh_P%Coord(i,:)
                iCell%Generator(:)  = Msh_P%Coord(i,:)
                Msh%Cells(i) = iCell
            END DO

        ELSE
            
            j =0
            DO i=1,Msh_P%Nb_Ver; IF(.NOT. Msh_P%VIsOnBdr(i)) THEN
                j = j +1

                ! if (present(Verb)) then; if(Verb .AND. Verbose) then;   
                !     write(*,"(a,i3,a,i3,a)") "adding Cell ",i," The ",j,"e Cell to be added"
                ! end if;   end if  
            
                iCell       = Msh%Cells(j)
                iCell%index = j
                iCell%Cref  = i
                iCell%NbSom = Msh_P%NbNeigh(i)
                iCell%CIsOnBdr = ANY(Msh_P%CIsOnBdr(Msh_P%Ver2Cell(i,1:iCell%NbSom)))
                ! iCell%CRef     = Msh_P%VRef(i)

                ! ALLOCATE(iCell%Sommets(iCell%NbSom),    iCell%CNeigh(iCell%NbSom),  iCell%Cell2Edg(iCell%NbSom))
                
                IF(iCell%CIsOnBdr) THEN
                    NbEdg = Count(Msh_P%CIsOnBdr(Msh_P%Ver2Cell(i,1:iCell%NbSom)))
                    ALLOCATE(iCell%Sommets(iCell%NbSom+NbEdg+1),    iCell%CNeigh(iCell%NbSom+NbEdg+1),  iCell%Cell2Edg(iCell%NbSom+NbEdg+1), iCell%Coord(iCell%NbSom+NbEdg+1,2))
                ELSE 
                    ALLOCATE(iCell%Sommets(iCell%NbSom),    iCell%CNeigh(iCell%NbSom),  iCell%Cell2Edg(iCell%NbSom), iCell%Coord(iCell%NbSom,2))
                END IF

                iCell%Sommets(1:iCell%NbSom)= Msh_P%Ver2Cell(i,1:iCell%NbSom)
                iCell%CNeigh(1:iCell%NbSom) = Msh_P%VNeigh(i,1:iCell%NbSom)
                iCell%StarCenter(:) = Msh_P%Coord(i,:)
                Msh%Cells(j) = iCell
            END IF; END DO 
        END IF

        ! Reorder the cells's vertex
        DO i=1,Msh%Nb_Cell
            iCell = Msh%Cells(i)
            if (present(Verb)) then; if(Verb .AND. Verbose) then;   
            ! CALL OUT_CELL(iCell)
            end if;   end if  
            CALL Gift_wrapping(iCell,Msh,Verb=.FALSE.)
        END DO

        ! Clipping
        IF(.NOT. Bdr_Cell) THEN;        DO i=1,Msh%Nb_Cell
            iCell   = Msh%Cells(i)
            IF(iCell%CIsOnBdr) THEN;    
            ! print *,'aaaaaaaaaaaaaaaaaaa'
            ! print *,i
            ! print *,iCell%Sommets(2)
            ! CALL OUT_CELL(iCell)
            IF( ALLOCATED(Sommets) ) DEALLOCATE(Sommets)
            ALLOCATE(Sommets(iCell%NbSom))
            Sommets = iCell%Sommets(:)
            
            DO j=1,iCell%NbSom
                Ver = Sommets(j)
                ! print *,"Ver = ",Ver
        
                IF(Msh_P%CIsOnBdr(Ver))THEN 
                    Ver_i = FINDLOC(Msh_P%Cells(Ver)%Sommets(:), iCell%Cref , DIM=1)
                    Edg(1) = Msh_P%Cells(Ver)%Sommets(Tri2Edg(Ver_i,1))
                    Edg(2) = Msh_P%Cells(Ver)%Sommets(Tri2Edg(Ver_i,2))

                    IF(Size(iCell%Sommets(:)) .GT. Size(Sommets(:))) THEN 
                        loc = FINDLOC(iCell%Sommets(:), Edg(1), DIM=1)
                        loc = max(FINDLOC(iCell%Sommets(:), Edg(1), DIM=1),loc)
                        IF(loc .GT. 0) CALL Remove_Vertex_onCell( iCell%Sommets(loc), iCell)
                    END IF

                    Edg = Edg + Msh_P%Nb_Cell
                    
                    CALL Insert_Vertex_onCell(Edg(2),Ver,iCell,'bef') 

                    loc = FINDLOC(iCell%Sommets(:), Ver, DIM=1)
                    iCell%Sommets(loc) = Edg(1)

                    ! print *,"loc =",loc
                    ! print *, iCell%Sommets(:)

                END IF
            END DO;  ENDIF

            ! CALL OUT_CELL(iCell)
            Msh%Cells(i)    =iCell
        END DO;     END IF

        IF(Bdr_Cell) THEN
            !  Each boundary Vertex is also a cell
            DO i=1,Msh_P%Nb_Vbdr
                Ver_Pi = Msh_P%VBdr(i)
                ind = Msh_P%Nb_Cell + i
                Msh%Vref    (ind)   = 0
                Msh%Coord   (ind,:) = Msh_P%Coord(Ver_Pi,:)

                Cell_Di = Ver_Pi;   
                Msh%Cells(Cell_Di)%NbSom =  Msh%Cells(Cell_Di)%NbSom +1 
                Msh%Cells(Cell_Di)%Sommets(Msh%Cells(Cell_Di)%NbSom)= ind
            END DO

            ! ! Each boundary edge gives a vertex on the dual mesh
            DO i=1,Msh_P%Nb_Ebdr
                ind = Msh_P%Nb_Cell + Msh_P%Nb_Vbdr + i

                Msh%Vref    (ind)   = 0
                Msh%Coord   (ind,1) = Sum(Msh_P%Coord(Msh_P%Bdr(i,1:2),1))/2._prec
                Msh%Coord   (ind,2) = Sum(Msh_P%Coord(Msh_P%Bdr(i,1:2),2))/2._prec

                ! On ajoute le point à ces voisins
                Ver_Pi = Msh_P%Bdr(i,1); 
                Cell_Di = Ver_Pi
                Msh%Cells(Cell_Di)%NbSom =  Msh%Cells(Cell_Di)%NbSom +1 
                Msh%Cells(Cell_Di)%Sommets(Msh%Cells(Cell_Di)%NbSom)= ind

                Ver_Pi = Msh_P%Bdr(i,2); 
                Cell_Di = Ver_Pi
                Msh%Cells(Cell_Di)%NbSom =  Msh%Cells(Cell_Di)%NbSom +1 
                Msh%Cells(Cell_Di)%Sommets(Msh%Cells(Cell_Di)%NbSom)= ind
            END DO

            ! -----------------------------
            ! En essence, on essaye d'arranger les sommets dans un sens trigo
            ! Tout en rajoutant à chaque vertex du bord du maillage primaire, ce sommets et les milieu de ces arêtes.
            ! -----------------------------
            ! 
            !   k             kd        jd------i------j    | où i est un sommet du maillage primaire sur le bord
            !   |              |        |              |    |    j/jd est le milieu de l'arête entre i et un autre vertex du bord
            !   j----- i -----jd        kd             k    |    k/kd est un sommet du maillage dual
            ! 
            ! -----------------------------

            DO i=1,Msh_P%Nb_Vbdr

                Ver_Pi = Msh_P%Bdr(i,1); 
                Cell_Di= Ver_Pi
                iCell = Msh%Cells(Cell_Di)
                ! print *,i,iCell%index,'|', iCell%Sommets
                iCell%NbSom =  iCell%NbSom -3 
                ID(1:3) = iCell%Sommets(iCell%NbSom+1:iCell%NbSom+3)

                Ver_Pj = Msh_P%Bdr(i,2)

                iEdg = hash_find(Ver_Pi,Ver_Pj,Msh_P) 
                Cell_Pj = Msh_P%LstObj(iEdg,3); Ver_Dj = Cell_Pj

                Coord_j = (Msh_P%Coord(Ver_Pj,:) + Msh_P%Coord(Ver_Pi,:))/2._prec
                i_To_j  = Coord_j            - Msh_P%Coord(Ver_Pi,:)
                i_To_jd = Msh%Coord(ID(3),:) - Msh_P%Coord(Ver_Pi,:)
                j_To_k = Msh_P%Cells(Cell_Pj)%StarCenter(:) - Coord_j

                iCell%Sommets(iCell%NbSom+1:iCell%NbSom+3) = 0

                IF (det(i_To_j,j_To_k) > eps0 ) THEN
                    ! print *, "det(i_To_j,j_To_k) > eps0"
                    IF(norm2(i_To_j-i_To_jd) .LT. eps0 )THEN
                        CALL Insert_Vertex_onCell(ID(2),Ver_Dj,iCell,'aft') ! on place jd 
                        CALL Insert_Vertex_onCell(ID(1),Ver_Dj,iCell,'aft') ! on place i
                        CALL Insert_Vertex_onCell(ID(3),Ver_Dj,iCell,'aft') ! on place j
                    ELSE 
                        CALL Insert_Vertex_onCell(ID(3),Ver_Dj,iCell,'aft') ! on place j
                        CALL Insert_Vertex_onCell(ID(1),Ver_Dj,iCell,'aft') ! on place i
                        CALL Insert_Vertex_onCell(ID(2),Ver_Dj,iCell,'aft') ! on place jd 
                    END IF
                ELSE
                    ! print *, "det(i_To_j,j_To_k) <= eps0"
                    IF(norm2(i_To_j-i_To_jd) .LT. eps0 )THEN
                        ! print *,"j is jd", ID(3)
                        CALL Insert_Vertex_onCell(ID(3),Ver_Dj,iCell,'aft') ! on place j
                        CALL Insert_Vertex_onCell(ID(1),Ver_Dj,iCell,'aft') ! on place i
                        CALL Insert_Vertex_onCell(ID(2),Ver_Dj,iCell,'aft') ! on place jd 
                        ! IF()
                    ELSE
                        ! print *,"j is not jd", ID(3)
                        CALL Insert_Vertex_onCell(ID(3),Ver_Dj,iCell,'bef') ! on place j
                        CALL Insert_Vertex_onCell(ID(1),Ver_Dj,iCell,'bef') ! on place i
                        CALL Insert_Vertex_onCell(ID(2),Ver_Dj,iCell,'bef') ! on place jd 
                    END IF
                END IF
                msh%Cells(iCell%index) = iCell
            END DO
        END IF

        DO i=1,Msh%Nb_Cell
            iCell = Msh%Cells(i)
            iCell%Coord(1:iCell%NbSom,:) = Msh%Coord(iCell%Sommets(:),:)
            Msh%Cells(i) = iCell
        END DO

        if (present(Verb)) then; if(Verb .AND. Verbose) then;   
            print *, "Calculating neighbors for the dual mesh"
        end if;   end if  
        
        CALL Calc_center(Msh)
        CALL msh_neighbors(Msh,Verb)

    END SUBROUTINE


    ! ! Tentative d'un nouvel algo de création de Voronoi qui épouse le bord (sans triche)
    ! SUBROUTINE NVoronoi(Msh_P,Msh,Verb)
    !     !----------------------------------------------------------- 
    !     !   RETURN : Mesh(Msh)
    !     !   ENTRY  : Mesh(Msh_P), Logical
    !     !----------------------------------------------------------- 
    !     !   Writes the Voronoi dual to Msh_P (primal)
    !     !   All boundary vertex are also seed to the new mesh
    !     !   All midpoints of boundary edges are points of the new mesh
    !     !----------------------------------------------------------- 
    !     IMPLICIT NONE
    !     Type(MESH), INTENT(IN)  :: Msh_P
    !     TYPE(MESH), INTENT(OUT) :: Msh
    !     LOGICAL, INTENT(IN), OPTIONAL :: Verb

    !     TYPE(Cell) :: iCell
    !     INTEGER :: i,j
    !     INTEGER :: jVer, iVer, Ver, NbEdg, loc
    !     INTEGER, DIMENSION(2) :: Edg
    !     INTEGER, DIMENSION(3,2), PARAMETER :: tri2edg = reshape([2,3,1, 3,1,2], [3,2])
    !     INTEGER, ALLOCATABLE, DIMENSION(:) :: Sommets

    !     Msh%Nb_Cell         = Msh_P%Nb_Ver -Msh_P%Nb_Vbdr
    !     Msh%NB_Ver          = Msh_P%Nb_Cell + Msh_P%Nb_VBdr

    !     Msh%Nb_Edg          = Msh%NB_Ver + Msh%Nb_Cell -2 +1 +20 !Caractéristique -2 + Vide + Survive
    !     Msh%max_neigh_Cell  = Msh_P%max_neigh_Ver
    !     Msh%max_neigh_Ver   = Msh_P%max_neigh_Cell   
    !     Msh%Nb_Ebdr         = 2*Msh_P%Nb_Ebdr   ! Chaque arête du bord est divisé en deux autres arête du bord

    !     ALLOCATE(Msh%Coord(Msh%NB_Ver,2))
    !     ALLOCATE(Msh%Vref(Msh%NB_Ver),      Msh%NbNeigh(Msh%NB_Ver), Msh%VNeigh(Msh%NB_Ver, max(Msh%max_neigh_Ver, Msh_P%max_neigh_Ver)), Msh%Ver2Cell(Msh%NB_Ver, max(Msh%max_neigh_Ver, Msh_P%max_neigh_Ver)))
    !     ALLOCATE(Msh%Edg(Msh%Nb_Edg,2),     Msh%EdgNeigh(Msh%Nb_Edg,2), Msh%VBdr(Msh%Nb_Ver))
    !     ALLOCATE(Msh%Cells(Msh%Nb_Cell))

    !     ! assign dual vertex 
    !     DO i =1,Msh_P%Nb_Cell
    !         iCell = Msh_P%Cells(i)
    !         Msh%Vref(i)                     = iCell%Cref
    !         Msh%NbNeigh(i)                  = iCell%NbSom
    !         Msh%VNeigh(i,1:iCell%NbSom)     = iCell%CNeigh(1:iCell%NbSom)
    !         Msh%Coord(i,1:2)                = iCell%Center(1:2)
    !         Msh%Ver2Cell(i,1:iCell%NbSom)   = iCell%Sommets(1:iCell%NbSom)
    !     END DO

    !     DO i=1,Msh_P%Nb_VBdr
    !         j = i+Msh_P%Nb_Cell
    !         Ver = Msh_P%VBdr(i)
    !         Msh%VBdr(i) = j
    !         Msh%Vref(j)                         = Msh_P%Vref(Ver)
    !         Msh%NbNeigh(j)                      = Msh_P%NbNeigh(Ver)
    !         Msh%VNeigh(j,1:Msh_P%NbNeigh(Ver))  = Msh_P%VNeigh(Ver,1:Msh_P%NbNeigh(Ver))
    !         Msh%Coord(j,1:2)                    = Msh_P%Coord(Ver,1:2)
    !         Msh%Ver2Cell(j,1:Msh_P%NbNeigh(Ver))= Msh_P%Ver2Cell(Ver,1:Msh_P%NbNeigh(Ver))
    !     END DO

    !     j =0
    !     DO i=1,Msh_P%Nb_Ver; IF(.NOT. Msh_P%VIsOnBdr(i)) THEN
    !         j = j +1

    !         ! if (present(Verb)) then; if(Verb .AND. Verbose) then;   
    !         !     write(*,"(a,i3,a,i3,a)") "adding Cell ",i," The ",j,"e Cell to be added"
    !         ! end if;   end if  
        
    !         iCell           = Msh%Cells(j)
    !         iCell%index     = j
    !         iCell%Cref      = i
    !         iCell%NbSom     = Msh_P%NbNeigh(i)
    !         iCell%CIsOnBdr  = ANY(Msh_P%CIsOnBdr(Msh_P%Ver2Cell(i,1:iCell%NbSom)))  !Si le vertex primal était liée à une cellule du bord -> la cellule dual associée est au bord

    !         ALLOCATE(iCell%Sommets(iCell%NbSom),    iCell%CNeigh(iCell%NbSom),  iCell%Cell2Edg(iCell%NbSom))

    !         iCell%Sommets(1:iCell%NbSom)    = Msh_P%Ver2Cell(i,1:iCell%NbSom)
    !         iCell%CNeigh(1:iCell%NbSom)     = Msh_P%VNeigh(i,1:iCell%NbSom)
    !         iCell%Center(:)                 = Msh_P%Coord(i,:)
    !         Msh%Cells(j)                    = iCell
    !     END IF; END DO 

    !     ! Reorder the cells's vertex
    !     DO i=1,Msh%Nb_Cell
    !         iCell = Msh%Cells(i)

    !         if (present(Verb)) then; if(Verb .AND. Verbose) then;   
    !         end if;   end if  

    !         CALL Gift_wrapping(iCell,Msh,Verb=.FALSE.)
    !     END DO

    !     ! Filling
    !     ! On regarde tout les vertex du bords et l'ont donne aux cellule voisines le controle de ce vertex
    !     ! en fonction de la plus proche. On rajoute à cela les points limites de ces cellules.
    !     ! pour les attributions, on regarde tout d'abord le vertex le plus proche du vertex du bords
    !     ! puis l'on rajoute les vertex au travers de médianes.

    !     ! Clipping 
    !     ! On regarde toutes les cellules du bord et l'on continue les segments qui les relies à des voisins du bord.
    !     ! On crée de nouveau sommets à l'intersection de ce segment et du bord ou de l'autre segment crée par la mm technique
    !     ! sur l'autre côté de la cellules en fonction du quel arrive en premier.

    !     DO i=1,Msh%Nb_VBdr
    !         iVer = Msh%VBdr(i)
    !         ! 
    !         DO j=1,Msh%NbNeigh(iVer)

    !         END DO
    !     END DO

    !     if (present(Verb)) then; if(Verb .AND. Verbose) then;   
    !         print *, "Calculating neighbors for the dual mesh"
    !     end if;   end if  
        
    !     CALL Calc_Centroid(Msh)
    !     CALL msh_neighbors(Msh,Verb)


    ! END SUBROUTINE


    SUBROUTINE Gift_Wrapping(nCell,Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Cell, Mesh
        !----------------------------------------------------------- 
        !   Returns The convex set based on the Cell's vertex
        !   If the Cell was already convex it won't change it
        !   Changes the order of the vertex if it wasn't
        !   If a point is inside the convex set, it gets ignored /!\
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(MESH), INTENT(INOUT) :: Msh
        TYPE(Cell), INTENT(INOUT) :: nCell
        LOGICAL,    INTENT(IN), OPTIONAL :: Verb
        REAL(prec),DIMENSION(nCell%NbSom,2) :: Coord_Cell
        REAL(prec),DIMENSION(2) :: Coord_i,Coord_j, Coord_start, vect, vect_next,vect_prev
        INTEGER, DIMENSION(nCell%NbSom) :: Convex_hull
        INTEGER :: Ver_i,Ver_j, Start_Point,Next_Point, Start_ind, Next_ind
        INTEGER :: i,j, NbPoints

        ! print *,"==============="

        IF(nCell%NbSom == 0) THEN
            print *, "Error: Cell", nCell%index, "has no vertices."
            return
        END IF

        IF(nCell%NbSom == 1) THEN
            RETURN
        END IF

        IF(nCell%NbSom == 2) THEN  
            vect      = nCell%StarCenter(:) - Msh%Coord(nCell%Sommets(1),:)
            vect_next = Msh%Coord(nCell%Sommets(2),:) - nCell%StarCenter(:)
            IF(det(vect,vect_next) < 0._prec) THEN
                Convex_hull(1:2) = nCell%Sommets(1:2)
            ELSE
                Convex_hull(1:2) = nCell%Sommets(2:1:-1)
            END IF
        END IF

        IF(nCell%NbSom > 2) THEN
        Convex_hull = 0
        Coord_Cell = Msh%Coord(nCell%Sommets(1:nCell%NbSom),1:2)
        
        Coord_start(1) = Minval(Coord_Cell(:,1))
        Start_ind   = FINDLOC(Coord_Cell(:,1),Coord_start(1),DIM=1)
        Start_Point = nCell%Sommets(Start_ind)

        Ver_i           = Start_Point
        Convex_hull(1)  = Start_Point
        Coord_Start     = Msh%Coord(Start_Point,:) 

        vect_prev   = 0._prec
        Next_ind    = mod(FINDLOC(nCell%Sommets(:),Ver_i,DIM=1),nCell%NbSom) + 1
        Next_Point  = nCell%Sommets(Next_ind)

        i = 2;      NbPoints = 1

        if (present(Verb)) then; if(Verb .AND. Verbose) then;   
            print *,Start_Point, nCell%NbSom
            print *, nCell%Sommets(:)
            print *,'a',Msh%Coord(nCell%Sommets(1:nCell%NbSom),:)
        end if;   end if  
        
        DO WHILE(Next_Point .NE. Start_Point)
            if (present(Verb)) then; if(Verb .AND. Verbose) then;   
                print *,'----------------', nCell%index, '--------------'
            end if;   end if  

            Coord_i = Msh%Coord(Ver_i,:)
            
            Next_ind = mod(FINDLOC(nCell%Sommets(:),Ver_i,DIM=1),nCell%NbSom) + 1
            Next_Point = nCell%Sommets(Next_ind)

            Coord_j = Msh%Coord(Next_Point,:)
            vect_Next = Coord_j- Coord_i
            DO j=1,nCell%NbSom
                Ver_j   = nCell%Sommets(j) 
                Coord_j = Msh%Coord(Ver_j,:)
                vect = Coord_j- Coord_i


                if (present(Verb)) then; if(Verb .AND. Verbose) then;   
                    print *,Ver_i,ver_j, Next_Point,  norm2(vect-vect_prev), norm2(vect-vect_prev) .GT. eps0
                end if;   end if  

                ! IF it is to the left of the previous guess and it's not the same vector as the last
                IF((det(vect,vect_next)<eps0 .AND. Ver_j .NE. Ver_i) .AND.  norm2(vect-vect_prev) .GT. eps0) THEN
                    Next_Point = Ver_j
                    vect_next  = vect
                END IF
            END DO

            vect_prev = vect_next
            Ver_i = Next_Point

            IF(Next_Point == Start_Point) Exit

            Convex_hull(i)= Ver_i
            i = i+1;    NbPoints = NbPoints + 1
        END DO
        
        nCell%Sommets(1:NbPoints) = Convex_hull(1:NbPoints)
        nCell%NbSom = NbPoints
        END IF
        Msh%Cells(nCell%index) = nCell

    END SUBROUTINE Gift_Wrapping

    SUBROUTINE Correct_Mesh(Msh,verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh
        !----------------------------------------------------------- 
        !   TODO 
        !   Cleaning up the mesh of 'bad' properties
        !   Overlapping cells/ Overlapping center/ Crossing edges ...
        !----------------------------------------------------------- 
        IMPLICIT NONE

        TYPE(MESH), INTENT(INOUT) :: Msh
        TYPE(Cell) :: iCell, jCell
        INTEGER :: i,j,k
        REAL(prec), DIMENSION(2) :: iCenter, jCenter 
        LOGICAL,INTENT(IN), OPTIONAL :: verb

        print *,"CLEANING MESH"

        ! Check If two centers are overlapping
        
        Do i =1,Msh%Nb_Cell
            iCell = Msh%Cells(i)
            iCenter = iCell%Centroid(:)

            DO j=1, iCell%NbSom
                ! print *,i,j,iCell%CNeigh(j)
                IF(iCell%CNeigh(j) .NE. 0) THEN
                jCell = Msh%Cells(iCell%CNeigh(j))
                    jCenter = jCell%Centroid(:)

                    ! if (present(Verb)) then; if(Verb .AND. Verbose) then;   
                    !     print *, iCell%index,jCell%index
                    !     print *, jCenter, iCenter,norm2(jCenter- iCenter)
                    ! end if;   end if  

                    IF(norm2(jCenter- iCenter) .LT. 10e-3) THEN

                        if (present(Verb)) then; if(Verb .AND. Verbose) then;   
                            print *,"FUSING CELLS :",iCell%index,jCell%index
                        end if;   end if  
                        CALL Fuse_cells(iCell%index,jCell%index,Msh,verb=.false.)
                        iCell = Msh%Cells(iCell%index)
                        iCenter= iCell%Centroid
                    END IF
                END IF
            END DO
        END DO

    END SUBROUTINE Correct_Mesh

    SUBROUTINE Normal_Correction_OnBdr(Msh,Verb)
        !----------------------------------------------------------- 
        !   RETURN : NONE
        !   ENTRY  : Mesh, Logical
        !----------------------------------------------------------- 
        !   changes the boundary edges to have all normal components of the edges look in the same direction
        !----------------------------------------------------------- 
        IMPLICIT NONE
        TYPE(Mesh), INTENT(INOUT) :: Msh
        LOGICAL, INTENT(IN), OPTIONAL :: Verb

        TYPE(Cell) :: Cell_
        REAL(Prec), DIMENSION(2) :: vect_dir, norm, pt_test
        REAL(prec), DIMENSION(3) :: coord
        INTEGER, DIMENSION(2) :: Edg
        INTEGER :: i, iCell,i_edg, Ver

        DO i=1,Msh%Nb_EBdr
            Edg = Msh%Bdr(i,:); 
            ! print *,i,":",Edg
            i_edg = Hash_find(Edg(1),Edg(2),Msh)

            Vect_dir = Msh%Coord(Edg(2),:) - Msh%Coord(Edg(1),:)
            norm(1) = vect_dir(2); norm(2) = -vect_dir(1)

            iCell = Msh%EdgNeigh(i_edg,1); 
            
            if (present(Verb).AND. (Msh%EdgNeigh(i_edg,2) .NE. 0)) then; if(Verb .AND. Verbose) then;   
                write(*,'(a,i3,a,2f8.4)') "ERROR Edge ",i," : ", Edg(1),Edg(2)," with normal ",norm
            end if;   end if  

            Cell_ = Msh%Cells(iCell)
            
            Ver = Edg2Ver(Edg,Cell_); Ver = FINDLOC(Cell_%Sommets(:),Ver,DIM=1)

            pt_test = (Msh%Coord(Edg(1),:) + Msh%Coord(Edg(2),:))*0.5_prec + norm
            coord = Coord_Bary_FromTri(Cell_,pt_test)

            IF(coord(Ver) .LT. 1) THEN; 
                Msh%Bdr(i,1) = Edg(2); 
                Msh%Bdr(i,2) = Edg(1); 
            ENDIF

        END DO
    END SUBROUTINE
    
END MODULE mod_mesh