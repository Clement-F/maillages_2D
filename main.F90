Program main
    use mod_Delaunay
    IMPLICIT NONE

    TYPE(MESH) :: Msh,Msh_Vor, Msh_Ll
    INTEGER :: i
    CHARACTER(LEN=30) :: frmt
    nan = IEEE_VALUE(nan, IEEE_QUIET_NAN)
    Msh%DIM = 2
    Msh%max_neigh_Cell=3
    Verbose = .TRUE.

    print *, "Reading mesh file..."
    ! CALL ReadMesh("Meshes/hafl.mesh",Msh)
    CALL ReadMsh("Meshes/half_cyl_30.msh",Msh)
    print *, "Mesh file read successfully."
 
    CALL WriteMesh("carre_primal.mesh",Msh, Verb=.False.)
    CALL Write_vtk("carre_primal.vtk",Msh, Verb=.False.)

    CALL Voronoi(Msh, Msh_Vor,Bdr_Cell=.TRUE.,Verb=.False.)

    CALL Write_vtk("carre_comp.vtk",Msh_Vor)
    CALL Lloyd(Msh_Vor, Msh_Ll,Msh, Verb=.False.)

    DO i =1,1001
        print *, "Lloyd iteration ", i
        CALL Lloyd(Msh_Vor, Msh_Ll,Msh, Verb=.False.)
        CALL DEALLOCATE_Mesh(Msh_Vor)
        CALL COPY_Mesh(Msh_Ll,Msh_Vor)
        Write(frmt,'(A,I4,A)') "carre_out_",i,".vtk"
        IF(mod(i,100)==0 .OR. i .LE.5 )CALL Write_vtk(frmt,Msh_Ll)
        ! IF(i .LT. 5)CALL DEALLOCATE_Mesh(Msh_Ll)
    END DO

    print *, "Writing mesh file..."
    CALL Write_vtk("carre_out.vtk",Msh_Ll)
    print *, "Mesh file written successfully."

END program