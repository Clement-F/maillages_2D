Program main
    use mod_Delaunay
    IMPLICIT NONE

    TYPE(MESH) :: Msh,Msh_Vor, Msh_Ll
    INTEGER :: i

    nan = IEEE_VALUE(nan, IEEE_QUIET_NAN)
    Msh%DIM = 2
    Msh%max_neigh_Cell=3

    print *, "Reading mesh file..."
    CALL ReadMesh("Meshes/refined_square_1.mesh",Msh)
    print *, "Mesh file read successfully."
 

    CALL Voronoi(Msh, Msh_Vor)

    CALL Write_vtk("carre_comp.vtk",Msh_Vor)

    DO i =1,100
        CALL Lloyd(Msh_Vor, Msh_Ll,Msh)
        CALL DEALLOCATE_Mesh(Msh_Vor)
        CALL COPY_Mesh(Msh_Ll,Msh_Vor)
        IF(mod(i,10)==0)CALL Write_vtk("carre_out_"//Char(i)//".vtk",Msh_Ll)
        IF(i .LT. 5)CALL DEALLOCATE_Mesh(Msh_Ll)
    END DO

    print *, "Writing mesh file..."
    CALL Write_vtk("carre_out.vtk",Msh_Ll)
    print *, "Mesh file written successfully."

END program