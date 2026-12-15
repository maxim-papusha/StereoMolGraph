from itertools import islice

import numpy as np
import pytest

from stereomolgraph import StereoMolGraph
from stereomolgraph.algorithms.circular import (
    circular_fingerprint,
    circular_generator,
    circular_stereo_fingerprint,
    circular_stereo_generator,
)


@pytest.mark.parametrize(
    ("fingerprint", "generator"),
    [
        (circular_fingerprint, circular_generator),
        (circular_stereo_fingerprint, circular_stereo_generator),
    ],
)
def test_final_fingerprint_uses_requested_radius(fingerprint, generator):
    graph = StereoMolGraph()
    for atom, symbol in enumerate(("H", "C", "Cl")):
        graph.add_atom(atom, symbol)
    graph.add_bond(0, 1)
    graph.add_bond(1, 2)

    radius = 1
    expected = next(islice(generator(graph), radius, None)).copy()
    actual = fingerprint(
        graph, radius=radius, n_bits=0, accumulate=False, include_hydrogens=True
    )

    np.testing.assert_array_equal(actual, expected)
