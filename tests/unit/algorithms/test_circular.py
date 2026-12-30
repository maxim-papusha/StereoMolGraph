import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph.algorithms.circular import (
    _numpy_int_tuple_hash,
    circular_fingerprint,
    circular_generator,
    circular_stereo_fingerprint,
    circular_stereo_generator,
    color_refine_hash_smg,
    color_refine_smg,
    label_hash,
    reaction_circular_generator,
)
from stereomolgraph.graphs import (
    Change,
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.stereodescriptors import AtropBond, PlanarBond, Tetrahedral


def test_custom_labels_use_ordered_integer_values_and_presence_flags():
    graph = MolGraph()
    graph.add_atom(7, "C")
    graph.add_atom(3, "C", charge=None)
    graph.add_atom(4, "C", charge=0)
    graph.add_atom(9, "C", charge=np.int64(-1))

    labels = label_hash(graph, ("charge", "atom_type"))
    np.testing.assert_array_equal(labels, label_hash(graph, ("atom_type", "charge")))
    assert labels[0] == labels[1]
    assert len(set(labels)) == 3
    assert labels[3] == _numpy_int_tuple_hash(np.array([1, 6, 1, -1], dtype=np.int64))


def test_custom_labels_require_signed_64_bit_integers():
    graph = MolGraph()
    graph.add_atom(0, "C", charge=0.5)
    with pytest.raises(TypeError, match="charge"):
        label_hash(graph, ("charge",))
    graph.set_atom_attribute(0, "charge", 2**63)
    with pytest.raises(OverflowError):
        label_hash(graph, ("charge",))


def test_reaction_sides_refine_independently_from_the_same_initial_labels():
    reaction = CondensedReactionGraph()
    reaction.add_atom(0, "C")
    reaction.add_atom(1, "O")
    reaction.add_formed_bond(0, 1)
    labels = np.array([3, 5], dtype=np.int64)
    gen = reaction_circular_generator(reaction, atom_labels=labels)
    next(gen)
    first = next(gen)
    np.testing.assert_array_equal(labels, [3, 5])

    product = circular_generator(reaction.product(), atom_labels=labels)
    next(product)
    refined = next(product)
    # The reactant is disconnected, and the TS and product both have one bond.
    expected = _numpy_int_tuple_hash(np.column_stack((labels, refined, refined)))
    np.testing.assert_array_equal(first, expected)


@pytest.mark.parametrize("cls", [CondensedReactionGraph, StereoCondensedReactionGraph])
def test_reaction_connectivity_uses_bond_attributes_only(cls):
    graph = cls()
    graph.add_atom(0, "C")
    graph.add_atom(1, "O")
    graph.add_formed_bond(0, 1)
    annotated = graph.copy()
    annotated.set_atom_attribute(0, "reaction", Change.BROKEN)
    assert hash(annotated.freeze()) == hash(graph.freeze())


@pytest.mark.parametrize(
    "cls",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_empty_graph_hash_is_deterministic(cls):
    assert hash(cls().freeze()) == 0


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


def test_boundary_bond_stereo_does_not_change_the_root_color():
    graph = _stereo_graph("F/C=C/Cl")
    # From F, the far alkene carbon is at radius two, its ligands at three.
    fragment = graph.subgraph({1, *graph.bonded_to(1)})
    assert graph.bond_stereo and not fragment.bond_stereo

    def root_colors(g):
        gen = circular_stereo_generator(g)
        root = tuple(g.atoms).index(0)
        return [next(gen)[root] for _ in range(3)]

    assert root_colors(graph) == root_colors(fragment)


def test_bond_types_with_the_same_permutations_first_differ_at_radius_two():
    graph = _stereo_graph("F/C=C/Cl")
    planar = next(iter(graph.bond_stereo.values()))
    before = circular_stereo_fingerprint(graph, radius=2, n_bits=None).reshape(2, -1)
    graph.set_bond_stereo(AtropBond(planar.atoms, 1))
    after = circular_stereo_fingerprint(graph, radius=2, n_bits=None).reshape(2, -1)
    np.testing.assert_array_equal(before[0], after[0])
    assert before[1, 1] != after[1, 1]


def test_placeholder_stereo_can_be_excluded_for_subgraph_lookup():
    graph = StereoMolGraph()
    for atom, element in enumerate(("S", "N", "N", "C", "F", "Cl")):
        graph.add_atom(atom, element)
    for a, b in [(0, 1), (1, 2), (2, 3), (0, 4), (0, 5)]:
        graph.add_bond(a, b)
    plain = graph.copy()
    graph.set_atom_stereo(Tetrahedral((0, 1, 4, 5, None), 1))
    graph.set_bond_stereo(PlanarBond((0, None, 1, 2, 3, None), 0))

    fp = circular_stereo_fingerprint
    expected = fp(plain, radius=2, n_bits=None)
    default = fp(graph, radius=2, n_bits=None)
    changed = (default != expected).reshape(2, -1)
    assert changed[0, 0]  # S at radius one
    assert changed[1, 2]  # The far N at radius two
    np.testing.assert_array_equal(
        fp(graph, radius=2, n_bits=None, include_placeholder_stereo=False), expected
    )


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


def test_stereo_bond_sets_keep_each_ring_path_at_its_first_radius():
    graph = StereoMolGraph()
    for atom, element in [(42, "C"), (17, "O"), (12, "C")]:
        graph.add_atom(atom, element)
    graph.add_bond(42, 17)
    graph.add_bond(17, 12)
    graph.add_bond(12, 42)

    def layer(radius, deduplicate):
        return circular_stereo_fingerprint(
            graph,
            radius=radius,
            n_bits=None,
            accumulate=False,
            deduplicate_bond_sets=deduplicate,
        )

    # Three distinct bond pairs at radius one, then one complete ring.
    np.testing.assert_array_equal(layer(1, True), layer(1, False))
    np.testing.assert_array_equal(layer(2, True), [layer(2, False).min()])
    assert layer(3, True).size == 0


def test_hydrogens_contribute_to_bond_sets_even_when_excluded_as_centers():
    graph = StereoMolGraph()
    for atom, element in enumerate("HCC"):
        graph.add_atom(atom, element)
    graph.add_bond(0, 1)
    graph.add_bond(1, 2)

    # The middle carbon already covered both bonds at radius one.
    options = dict(n_bits=0, accumulate=False, deduplicate_bond_sets=True)
    assert circular_stereo_fingerprint(graph, radius=1, **options).size == 2
    assert circular_stereo_fingerprint(graph, radius=2, **options).size == 0


def test_stereo_folding_skips_initial_atom_labels():
    graph = StereoMolGraph()
    for atom, element in [(12, "C"), (7, "O"), (42, "F")]:
        graph.add_atom(atom, element)
    graph.add_bond(12, 7)

    # Only C and O refine. The isolated F keeps its initial label at every radius.
    gen = circular_stereo_generator(graph)
    next(gen)
    refined = np.concatenate([next(gen)[:2].copy() for _ in range(2)])
    expected = np.bincount(refined % 37, minlength=37)
    fp = circular_stereo_fingerprint
    assert not fp(graph, radius=0, n_bits=37).any()
    np.testing.assert_array_equal(fp(graph, radius=2, n_bits=None), refined)
    np.testing.assert_array_equal(fp(graph, radius=2, n_bits=37), expected)
    np.testing.assert_array_equal(
        fp(graph, radius=2, n_bits=37, count=False), expected > 0
    )
    assert fp(graph, radius=2, n_bits=1, deduplicate_bond_sets=True).tolist() == [1]


def test_bond_sets_keep_separate_occurrences_and_radius_zero():
    graph = MolGraph()
    for atom, element in enumerate("COCOF"):
        graph.add_atom(atom, element)
    graph.add_bond(0, 1)
    graph.add_bond(2, 3)

    # Each C-O bond contributes once. The isolated F contributes only at zero.
    counts = circular_fingerprint(graph, radius=3, n_bits=1, deduplicate_bond_sets=True)
    assert counts.tolist() == [5 + 2]
