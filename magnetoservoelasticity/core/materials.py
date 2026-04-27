from typing import Iterable, Sequence

import numpy
from dolfin import Function


def build_piecewise_scalar_field(function_space, markers, values: Sequence[float]) -> Function:
    """Map region marker ids to scalar material values."""
    field = Function(function_space)
    marker_array = numpy.asarray(markers.array(), dtype=numpy.int32)
    field.vector()[:] = numpy.choose(marker_array, values)
    return field


def build_piecewise_vector_field(
    function_space,
    markers,
    x_values: Iterable[float],
    y_values: Iterable[float],
    z_values: Iterable[float],
) -> Function:
    """Map region marker ids to vector material values in DG0 vector space."""
    field = Function(function_space)
    marker_array = numpy.asarray(markers.array(), dtype=numpy.int32)

    field.vector()[0 : len(field.vector()) - 2 : 3] = numpy.choose(marker_array, x_values)
    field.vector()[1 : len(field.vector()) - 1 : 3] = numpy.choose(marker_array, y_values)
    field.vector()[2 : len(field.vector()) : 3] = numpy.choose(marker_array, z_values)
    return field
