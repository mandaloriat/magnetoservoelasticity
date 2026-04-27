from dolfin import File


def write_pvd(field, output_path: str) -> None:
    vtk = File(output_path)
    vtk << field
