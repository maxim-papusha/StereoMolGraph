import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph.algorithms.circular import (
    circular_fingerprint,
    circular_stereo_fingerprint,
    circular_stereo_generator,
    color_refine_hash_smg,
    color_refine_smg,
)
from stereomolgraph.graphs import MolGraph, StereoMolGraph
from stereomolgraph.stereodescriptors import AtropBond


def _stereo_graph(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    return StereoMolGraph.from_rdmol(mol, stereo_complete=True)


def test_bond_stereo_respects_radius():
    # Atom 1 is the alkene carbon next to F, three bonds from the changed atom.
    def colors(smiles):
        gen = circular_stereo_generator(_stereo_graph(smiles))
        return [next(gen)[1] for _ in range(4)]

    left, right = colors("F/C=C/CC"), colors("F/C=C/CO")
    assert left[:3] == right[:3]
    assert left[3] != right[3]


def test_first_radius_distinguishes_bond_types_with_the_same_permutations():
    graph = _stereo_graph("F/C=C/Cl")
    planar = next(iter(graph.bond_stereo.values()))
    before = circular_stereo_fingerprint(graph, radius=1, n_bits=None)
    graph.set_bond_stereo(AtropBond(planar.atoms, 1))
    after = circular_stereo_fingerprint(graph, radius=1, n_bits=None)
    assert before[1] != after[1]


def test_refinement_waits_for_bond_stereo_after_an_unchanged_first_radius():
    # The E and Z fragments have the same three atom classes until radius two.
    graph = _stereo_graph(r"F/C=C/F.F/C=C\F")
    assert np.unique(color_refine_smg(graph)).size == 6


def test_refinement_keeps_bond_stereo_when_all_atom_colors_are_distinct():
    # All colors are distinct at radius one. The bond sees the different
    # carbon ligands (cyano and ethynyl) only at radius three.
    left = _stereo_graph("F/C(Cl)=C(/C#N)C#C")
    right = _stereo_graph(r"F/C(Cl)=C(\C#N)C#C")
    assert color_refine_hash_smg(left) != color_refine_hash_smg(right)


@pytest.fixture
def three_membered_ring():
    graph = StereoMolGraph()
    for atom, element in [(42, "C"), (17, "O"), (12, "C")]:
        graph.add_atom(atom, element)
    graph.add_bond(42, 17)
    graph.add_bond(17, 12)
    graph.add_bond(12, 42)
    return graph


def test_ring_aggregates_different_roots_of_the_same_atom_set(three_membered_ring):
    graph = three_membered_ring
    raw = circular_fingerprint(graph, radius=1, n_bits=0, accumulate=False)
    result = circular_fingerprint(graph, radius=1, n_bits=0, deduplicate_atom_sets=True)
    np.testing.assert_array_equal(result, [6, 8, 6, raw.min()])

    def layer(mode):
        return circular_fingerprint(
            graph, radius=1, n_bits=None, accumulate=False, deduplicate_atom_sets=mode
        )

    np.testing.assert_array_equal(layer("min"), [raw.min()])
    np.testing.assert_array_equal(np.sort(layer("unique")), np.unique(raw))
    assert layer("multiset").size == 1
    with pytest.raises(ValueError, match="deduplicate_atom_sets"):
        layer("unknown")


def test_multiset_preserves_stereo_when_the_smallest_identifier_is_shared():
    # All three ring carbons cover the molecule. Only the CHBr color changes.
    left = _stereo_graph("Br[C@H]1CC1(F)F")
    right = _stereo_graph("Br[C@@H]1CC1(F)F")

    def fingerprint(graph, mode):
        ids = circular_stereo_fingerprint(
            graph, radius=2, n_bits=None, deduplicate_atom_sets=mode
        )
        return sorted(ids)

    assert fingerprint(left, True) == fingerprint(right, True)
    assert fingerprint(left, "multiset") != fingerprint(right, "multiset")


@pytest.mark.parametrize("mode", [True, "multiset"])
def test_stereo_keeps_distinct_occurrences_at_each_radius(mode):
    graph = StereoMolGraph()
    for atom, element in enumerate("COCO"):
        graph.add_atom(atom, element)
    graph.add_bond(0, 1)
    graph.add_bond(2, 3)

    # Two distinct C-O pairs each contribute once at radii one and two.
    counts = circular_stereo_fingerprint(graph, radius=2, deduplicate_atom_sets=mode)
    assert counts.sum() == 4
    assert circular_stereo_fingerprint(graph, radius=2).sum() == 8


def test_hydrogens_contribute_to_environments_even_when_excluded_as_centers():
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

    # The middle carbon already covered both bonds at radius one.
    options = dict(n_bits=0, accumulate=False, deduplicate_bond_sets=True)
    assert circular_stereo_fingerprint(graph, radius=1, **options).size == 2
    assert circular_stereo_fingerprint(graph, radius=2, **options).size == 0


def test_stereo_bond_sets_keep_each_ring_path_at_its_first_radius(three_membered_ring):
    def layer(radius, **options):
        return circular_stereo_fingerprint(
            three_membered_ring, radius=radius, n_bits=None, accumulate=False, **options
        )

    # All centers cover the same atoms at radius one, but different bond pairs.
    assert layer(1, deduplicate_atom_sets=True).size == 1
    np.testing.assert_array_equal(layer(1, deduplicate_bond_sets=True), layer(1))
    # The entire ring first appears at radius two.
    np.testing.assert_array_equal(
        layer(2, deduplicate_bond_sets=True), [layer(2).min()]
    )
    assert layer(3, deduplicate_bond_sets=True).size == 0
    with pytest.raises(ValueError, match="deduplicate"):
        layer(1, deduplicate_atom_sets=True, deduplicate_bond_sets=True)


def test_bond_sets_keep_separate_occurrences_and_radius_zero():
    graph = MolGraph()
    for atom, element in enumerate("COCOF"):
        graph.add_atom(atom, element)
    graph.add_bond(0, 1)
    graph.add_bond(2, 3)

    # Each C-O bond contributes once. The isolated F contributes only at zero.
    counts = circular_fingerprint(graph, radius=3, n_bits=1, deduplicate_bond_sets=True)
    assert counts.tolist() == [5 + 2]
