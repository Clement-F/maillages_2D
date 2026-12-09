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
    ! CALL ReadMesh("Meshes/ls89.mesh",Msh)
    CALL ReadMsh("Meshes/refined_square_3.msh",Msh)
    print *, "Mesh file read successfully."

    ! CALL Correct_Mesh(Msh,verb=.TRUE.)
    ! CALL Msh_Neighbors(Msh)

    CALL Write_vtk("carre_p.vtk",Msh)
    CALL Voronoi(Msh,Msh_Vor,Bdr_Cell= .True. ,verb=.TRUE.)
    CALL Write_vtk("carre_Vor.vtk",Msh_Vor)


    ! CALL Fuse_Cells(10,12,Msh_Vor,Verb=.TRUE.)
    ! CALL Msh_Neighbors(Msh_Vor)
    CALL Lloyd(Msh_Vor, Msh_Ll,Msh, Verb=.TRUE.)

    print *, "Writing mesh file..."
    CALL Write_vtk("carre_out.vtk",Msh_Vor)
    print *, "Mesh file written successfully."

END program