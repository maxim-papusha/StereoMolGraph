import numpy as np
import pytest

from stereomolgraph.algorithms.circular import (
    circular_fingerprint,
    circular_generator,
    circular_stereo_fingerprint,
    circular_stereo_generator,
)
from stereomolgraph.graphs import MolGraph, StereoMolGraph


def test_circular_fingerprint_deduplicates_a_three_membered_ring():
    graph = MolGraph()
    for atom, element in [(42, "C"), (17, "O"), (12, "C")]:
        graph.add_atom(atom, element)
    graph.add_bond(42, 17)
    graph.add_bond(17, 12)
    graph.add_bond(12, 42)

    gen = circular_generator(graph)
    atom_types = next(gen).copy()
    radius_one = next(gen).copy()
    # Three singleton atom sets at radius zero, one shared ring at radius one.
    expected = np.append(atom_types, radius_one.min())
    counts = circular_fingerprint(
        graph, radius=1, n_bits=64, deduplicate_atom_sets=True
    )
    np.testing.assert_array_equal(counts, np.bincount(expected % 64, minlength=64))

    kwargs = {"radius": 1, "n_bits": 0, "include_hydrogens": True, "accumulate": False}
    np.testing.assert_array_equal(circular_fingerprint(graph, **kwargs), radius_one)
    np.testing.assert_array_equal(
        circular_fingerprint(graph, deduplicate_atom_sets=True, **kwargs),
        [radius_one.min()],
    )


@pytest.mark.parametrize("accumulate", [True, False])
def test_stereo_fingerprint_deduplicates_atom_sets_at_each_radius(accumulate):
    graph = StereoMolGraph()
    for atom, element in [(42, "C"), (17, "O"), (12, "C"), (63, "O")]:
        graph.add_atom(atom, element)
    graph.add_bond(42, 17)
    graph.add_bond(12, 63)

    gen = circular_stereo_generator(graph)
    next(gen)
    radius_one = next(gen).copy()
    radius_two = next(gen).copy()
    assert radius_one[0] != radius_one[1]

    # Each C–O occurrence contributes once per radius, even with equal colors.
    colors_by_radius = [radius_one, radius_two] if accumulate else [radius_two]
    representatives = np.array([colors.min() for colors in colors_by_radius])
    expected = np.repeat(representatives, 2)
    kwargs = {"radius": 2, "accumulate": accumulate}
    raw = circular_stereo_fingerprint(
        graph, n_bits=0, deduplicate_atom_sets=True, **kwargs
    )
    np.testing.assert_array_equal(raw, expected)

    n_bits = 2048
    expected_counts = np.bincount(expected % n_bits, minlength=n_bits)
    counts = circular_stereo_fingerprint(
        graph, n_bits=n_bits, deduplicate_atom_sets=True, **kwargs
    )
    np.testing.assert_array_equal(counts, expected_counts)
    bits = circular_stereo_fingerprint(
        graph, n_bits=n_bits, count=False, deduplicate_atom_sets=True, **kwargs
    )
    np.testing.assert_array_equal(bits, expected_counts > 0)
    assert circular_stereo_fingerprint(graph, **kwargs).sum() == 2 * len(expected)


def test_stereo_fingerprint_filters_hydrogen_centers_before_deduplication():
    graph = StereoMolGraph()
    for atom, element in [(2, "H"), (7, "O"), (3, "C")]:
        graph.add_atom(atom, element)
    graph.add_bond(2, 7)
    graph.add_bond(7, 3)

    kwargs = {"n_bits": 0, "accumulate": False, "deduplicate_atom_sets": True}
    # At radius one the oxygen's set includes H, while the carbon's does not.
    assert circular_stereo_fingerprint(graph, radius=1, **kwargs).size == 2

    gen = circular_stereo_generator(graph)
    next(gen)
    next(gen)
    radius_two = next(gen)
    heavy = circular_stereo_fingerprint(graph, radius=2, **kwargs)
    np.testing.assert_array_equal(heavy, [radius_two[1:].min()])
    all_centers = circular_stereo_fingerprint(
        graph, radius=2, include_hydrogens=True, **kwargs
    )
    np.testing.assert_array_equal(all_centers, [radius_two.min()])
