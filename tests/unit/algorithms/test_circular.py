import numpy as np

from stereomolgraph.algorithms.circular import (
    circular_fingerprint,
    circular_stereo_fingerprint,
)
from stereomolgraph.graphs import MolGraph, StereoMolGraph


def test_ring_keeps_singletons_and_one_minimum_identifier():
    graph = MolGraph()
    for atom, element in [(42, "C"), (17, "O"), (12, "C")]:
        graph.add_atom(atom, element)
    graph.add_bond(42, 17)
    graph.add_bond(17, 12)
    graph.add_bond(12, 42)

    raw = circular_fingerprint(graph, radius=1, n_bits=0, accumulate=False)
    result = circular_fingerprint(graph, radius=1, n_bits=0, deduplicate_atom_sets=True)
    np.testing.assert_array_equal(result, [6, 8, 6, raw.min()])


def test_stereo_keeps_distinct_occurrences_at_each_radius():
    graph = StereoMolGraph()
    for atom, element in enumerate("COCO"):
        graph.add_atom(atom, element)
    graph.add_bond(0, 1)
    graph.add_bond(2, 3)

    # Two distinct C-O pairs each contribute once at radii one and two.
    counts = circular_stereo_fingerprint(graph, radius=2, deduplicate_atom_sets=True)
    assert counts.sum() == 4
    assert circular_stereo_fingerprint(graph, radius=2).sum() == 8


def test_hydrogens_contribute_to_atom_sets_even_when_excluded_as_centers():
    graph = StereoMolGraph()
    for atom, element in enumerate("HCC"):
        graph.add_atom(atom, element)
    graph.add_bond(0, 1)
    graph.add_bond(1, 2)

    options = dict(n_bits=0, accumulate=False, deduplicate_atom_sets=True)
    assert circular_stereo_fingerprint(graph, radius=1, **options).size == 2

    # At radius two both carbon centers cover the whole graph.
    raw = circular_stereo_fingerprint(
        graph, radius=2, n_bits=0, accumulate=False, include_hydrogens=True
    )
    result = circular_stereo_fingerprint(graph, radius=2, **options)
    np.testing.assert_array_equal(result, [raw[1:].min()])
