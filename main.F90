Program main
    use mod_Delaunay
    use mod_Quad
    use mod_function
    IMPLICIT NONE

    TYPE(MESH) :: Msh,Msh_Vor, Msh_Ll1,Msh_Ll2
    REAL(prec) :: quad
    INTEGER :: i
    CHARACTER(LEN=30) :: frmt
    nan = IEEE_VALUE(nan, IEEE_QUIET_NAN)
    Msh%DIM = 2
    Msh%max_neigh_Cell=3
    Verbose = .TRUE.

    print *, "Reading mesh file..."
    CALL ReadMesh("Meshes/carre_2h.mesh",Msh)
    print *, "Mesh file read successfully."
 
    CALL Write_vtk("carre_primal.vtk",Msh)
    CALL Voronoi(Msh, Msh_Vor,Bdr_Cell=.TRUE.,Verb=.True.)
    CALL Write_vtk("carre_comp.vtk",Msh_Vor)

    Order_quad = 2
    CALL Calc_Surface(Msh)
    CALL Calc_Surface(Msh_Vor)
    CALL Quad_init(Msh)
    CALL Quad_init(Msh_Vor)

    print *, Quad_Mesh(Msh,ncos2,6)       ,"Msh Primal"
    print *, Quad_Mesh(Msh_Vor,ncos2,6)   ,"Msh Voronoi"

    CALL COPY_Mesh(Msh_Vor,Msh_Ll1)

    DO i =1,10
        ! print *, "Lloyd iteration ", i
        CALL Lloyd(Msh_Ll1, Msh_Ll2,Msh, Verb=.FALSE.)
        CALL DEALLOCATE_Mesh(Msh_Ll1)
        CALL COPY_Mesh(Msh_Ll2,Msh_Ll1)
        Write(frmt,'(A,I3,A)') "carre_out_",i,".vtk"
        IF(mod(i,1)==0 ) THEN ; 
        CALL Write_vtk(frmt,Msh_Ll2)
        CALL Quad_init(Msh_Ll2)
        print *, Quad_Mesh(Msh_Ll2,ncos2,6), i
        END IF
    END DO


    print *, "Writing mesh file..."
    CALL Write_vtk("carre_out.vtk",Msh)
    print *, "Mesh file written successfully."

END program