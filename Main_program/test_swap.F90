Program main
    use mod_Delaunay
    IMPLICIT NONE

    TYPE(MESH) :: Msh,Msh_Vor, Msh_Ll
    LOGICAL :: tf

    nan = IEEE_VALUE(nan, IEEE_QUIET_NAN)
    Msh%DIM = 2
    Msh%max_neigh_Cell=3

    print *, "Reading mesh file..."
    CALL ReadMesh("Meshes/carre_test.mesh",Msh)
    print *, "Mesh file read successfully."
    CALL Write_vtk("carre_comp.vtk",Msh)
 

    CALL Edge_swap(Msh,11,13, (/10,11/),tf)
    ! CALL Out_Cell(Msh%Cells(11)); CALL Out_Cell(Msh%Cells(13))
    ! print *, "=========================================="
    CALL Edge_swap(Msh,11,13, (/9,12/),tf)
    ! CALL Out_Cell(Msh%Cells(11)); CALL Out_Cell(Msh%Cells(13))

    CALL Force_Edge(Msh,(/7,5/))
    CALL Force_Edge(Msh,(/4,5/))

    print *, "Writing mesh file..."
    CALL Write_vtk("carre_out.vtk",Msh)
    print *, "Mesh file written successfully."

END program