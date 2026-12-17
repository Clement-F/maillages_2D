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
    CALL ReadMesh("Meshes/carre_test.mesh",Msh)
    print *, "Mesh file read successfully."
 

    CALL Voronoi(Msh, Msh_Vor,Bdr_Cell=.TRUE.,Verb=.True.)
    CALL Write_vtk("carre_comp.vtk",Msh_Vor)

    CALL Write_vtk("carre_comp.vtk",Msh_Vor)

    CALL COPY_Mesh(Msh_Vor,Msh_Ll1)
    DO i =1,10
        print *, "Lloyd iteration ", i
        CALL Lloyd(Msh_Ll1, Msh_Ll2,Msh, Verb=.FALSE.)
        CALL DEALLOCATE_Mesh(Msh_Ll1)
        CALL COPY_Mesh(Msh_Ll2,Msh_Ll1)
        Write(frmt,'(A,I3,A)') "carre_out_",i,".vtk"
        IF(mod(i,1)==0 )CALL Write_vtk(frmt,Msh_Ll2)
    END DO

    Order_quad = 2
    CALL Quad_init
    CALL Calc_Surface(Msh_Vor)
    CALL Calc_Surface(Msh)

    quad = Quad_Mesh(Msh,parabol,6)
    print *, quad 
    quad = Quad_Mesh(Msh_Vor,parabol,6)
    print *, quad 

    print *, "Writing mesh file..."
    CALL Write_vtk("carre_out.vtk",Msh)
    print *, "Mesh file written successfully."

END program