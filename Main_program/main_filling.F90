Program main
    use mod_Delaunay
    IMPLICIT NONE

    TYPE(MESH) :: Msh,Msh_Vor, Msh_Ll
    INTEGER :: i

    nan = IEEE_VALUE(nan, IEEE_QUIET_NAN)
    Msh%DIM = 2
    Msh%max_neigh_Cell=3

    print *, "Reading mesh file..."
    CALL ReadMesh("Meshes/ls89.mesh",Msh)
    print *, "Mesh file read successfully."

    CALL Mesh_Creation(Msh,Msh_Ll)

    print *, "Writing mesh file..."
    CALL Write_vtk("ls89_filled.vtk",Msh_Ll)
    print *, "Mesh file written successfully."

END program