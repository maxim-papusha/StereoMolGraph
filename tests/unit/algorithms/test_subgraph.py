from itertools import permutations

import numpy as np
import pytest

from stereomolgraph.algorithms.isomorphism import (
    vf2pp_all_isomorphisms,
    vf2pp_all_subgraphs,
)
from stereomolgraph.graphs import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import PlanarBond, SquarePlanar, Tetrahedral


def _graph(symbols, bonds=(), graph_type=MolGraph):
    graph = graph_type()
    for atom, symbol in enumerate(symbols):
        graph.add_atom(atom, symbol)
    for bond in bonds:
        graph.add_bond(*bond)
    return graph


def test_empty_pattern_and_label_counts():
    target = _graph("CO")
    assert list(vf2pp_all_subgraphs(MolGraph(), target)) == [{}]
    assert not list(vf2pp_all_subgraphs(_graph("COO"), target))
    assert not list(vf2pp_all_subgraphs(_graph("CC"), target))
    assert not list(vf2pp_all_subgraphs(_graph("N"), target))


@pytest.mark.parametrize("search", [vf2pp_all_isomorphisms, vf2pp_all_subgraphs])
def test_validate_arguments_before_rejecting_by_size(search):
    larger, smaller = _graph("CO"), _graph("C")
    labels = (np.array([6]), np.array([6]))
    with pytest.raises(ValueError, match="atom_labels"):
        list(search(larger, smaller, atom_labels=labels))
    with pytest.raises(ValueError, match="Stereo changes"):
        list(search(larger, smaller, stereo_change=True))


def test_path_in_chain_and_triangle():
    pattern = _graph("OCC", [(0, 1), (1, 2)])
    target = _graph("OCCN", [(0, 1), (1, 2), (2, 3)])
    assert list(vf2pp_all_subgraphs(pattern, target)) == [{0: 0, 1: 1, 2: 2}]

    target.add_bond(0, 2)
    assert not list(vf2pp_all_subgraphs(pattern, target))
    # Both target carbons are adjacent to O, including the end of the path.
    triangle = target.subgraph([0, 1, 2])
    for graph in (target, triangle):
        mappings = vf2pp_all_subgraphs(pattern, graph, induced=False)
        assert sorted((m[0], m[1], m[2]) for m in mappings) == [(0, 1, 2), (0, 2, 1)]
    assert not list(vf2pp_all_subgraphs(triangle, pattern, induced=False))


def test_monomorphism_requires_pattern_loops():
    pattern = _graph("C", [(0, 0)])
    target = _graph("CC", [(0, 1)])
    assert not list(vf2pp_all_subgraphs(pattern, target, induced=False))
    target.add_bond(1, 1)
    assert list(vf2pp_all_subgraphs(pattern, target, induced=False)) == [{0: 1}]


def test_disconnected_pattern():
    pattern = _graph("CC")
    target = _graph("CCC", [(0, 1), (1, 2)])
    induced = vf2pp_all_subgraphs(pattern, target)
    assert sorted((m[0], m[1]) for m in induced) == [(0, 2), (2, 0)]
    mappings = vf2pp_all_subgraphs(pattern, target, induced=False)
    assert sorted((m[0], m[1]) for m in mappings) == list(permutations(range(3), 2))


@pytest.mark.parametrize("induced", [True, False])
def test_bond_changes_and_atom_labels(induced):
    pattern = _graph("CO", graph_type=CondensedReactionGraph)
    pattern.add_formed_bond(0, 1)
    target = pattern.copy()
    target.add_atom(2, "C")
    target.add_formed_bond(1, 2)
    target.add_atom(3, "C")
    target.add_broken_bond(1, 3)

    labels = (np.array([6, 8]), np.array([6, 8, 7, 6]))
    mappings = vf2pp_all_subgraphs(pattern, target, labels, induced=induced)
    assert sorted(m[0] for m in mappings) == [0, 3]
    assert list(
        vf2pp_all_subgraphs(pattern, target, labels, induced=induced, bond_change=True)
    ) == [{0: 0, 1: 1}]


@pytest.fixture
def tetrahedron():
    return _graph("CFNOH", [(0, i) for i in range(1, 5)], StereoMolGraph)


@pytest.mark.parametrize(
    "required, candidate, exact, includes",
    [
        (1, 1, True, True),
        (1, -1, False, False),
        (1, None, False, False),
        (None, 1, False, True),
        (None, -1, False, True),
        (None, None, True, True),
    ],
)
def test_mapped_stereo(tetrahedron, required, candidate, exact, includes):
    pattern = tetrahedron
    target = pattern.copy()
    pattern.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), required))
    # An even ligand permutation preserves the configuration.
    target.set_atom_stereo(Tetrahedral((0, 2, 3, 1, 4), candidate))
    mapping = {i: 10 - i for i in pattern.atoms}
    target.add_atom(20, "C")
    target.add_bond(2, 20)
    target = target.relabel_atoms({**mapping, 20: 20})

    assert list(vf2pp_all_subgraphs(pattern, target)) == [mapping]
    for mode, matches in (("exact", exact), ("includes", includes)):
        result = vf2pp_all_subgraphs(pattern, target, stereo=mode)
        assert list(result) == ([mapping] if matches else [])


def test_absent_and_undefined_stereo(tetrahedron):
    pattern = tetrahedron
    target = pattern.copy()
    target.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), 1))
    assert not list(vf2pp_all_isomorphisms(pattern, target, stereo=True))
    assert not list(vf2pp_all_subgraphs(pattern, target, stereo="exact"))
    assert list(vf2pp_all_subgraphs(pattern, target, stereo="includes"))
    with pytest.warns(DeprecationWarning, match="vf2pp_all_subgraphs"):
        assert list(vf2pp_all_isomorphisms(pattern, target, stereo=True, subgraph=True))

    target.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), None))
    assert not list(vf2pp_all_subgraphs(target, pattern, stereo="includes"))
    pattern.set_atom_stereo(SquarePlanar((0, 1, 2, 3, 4), 0))
    assert not list(vf2pp_all_subgraphs(target, pattern, stereo="includes"))


def test_partial_stereo_and_lone_pair(tetrahedron):
    target = tetrahedron
    target.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), 1))
    pattern = target.subgraph(range(4))
    assert list(vf2pp_all_subgraphs(pattern, target, stereo="exact"))
    pattern.set_atom_stereo(Tetrahedral((0, 1, 2, 3, None), None))
    assert not list(vf2pp_all_subgraphs(pattern, target, stereo="includes"))


def test_invalid_stereo(tetrahedron):
    with pytest.raises(ValueError, match="stereo must"):
        list(vf2pp_all_subgraphs(tetrahedron, tetrahedron, stereo="unknown"))
    pattern = tetrahedron.copy()
    pattern.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 99), 1))
    with pytest.raises(ValueError, match="missing atom 99"):
        list(vf2pp_all_subgraphs(pattern, tetrahedron, stereo="includes"))


def test_reaction_stages(tetrahedron):
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    pattern = StereoCondensedReactionGraph(tetrahedron)
    target = pattern.copy()
    target.add_broken_bond(2, 3)
    pattern.set_atom_stereo_change(formed=stereo)
    target.set_atom_stereo_change(broken=stereo.invert(), formed=stereo)
    options = dict(induced=False, stereo_change=True, bond_change=True)

    assert list(vf2pp_all_subgraphs(pattern, target, stereo="includes", **options))
    assert not list(vf2pp_all_subgraphs(pattern, target, stereo="exact", **options))
    target.set_atom_stereo_change(formed=stereo.invert())
    assert not list(vf2pp_all_subgraphs(pattern, target, stereo="includes", **options))
    target.set_atom_stereo_change(fleeting=stereo)
    assert not list(vf2pp_all_subgraphs(pattern, target, stereo="includes", **options))
    assert list(vf2pp_all_subgraphs(pattern, target, induced=False, stereo="includes"))


def test_extracted_bond_stereo_rejects_reverse():
    reactant = _graph("FNNO", [(0, 1), (1, 2), (2, 3)], StereoMolGraph)
    product = reactant.copy()
    reactant.set_bond_stereo(PlanarBond((0, None, 1, 2, 3, None), 0))
    product.set_bond_stereo(PlanarBond((0, None, 1, 2, None, 3), 0))
    reaction = StereoCondensedReactionGraph.from_graphs(reactant, product)
    pattern = reaction.subgraph(iter(reaction.active_atoms(stereo=True)))
    reverse = reaction.reverse_reaction()

    assert list(
        vf2pp_all_subgraphs(pattern, reaction, stereo="exact", stereo_change=True)
    )
    assert not list(
        vf2pp_all_subgraphs(pattern, reverse, stereo="includes", stereo_change=True)
    )


def test_extraction_retains_each_complete_stage(tetrahedron):
    reaction = StereoCondensedReactionGraph(tetrahedron)
    reaction.add_atom(5, "Cl")
    reaction.add_formed_bond(0, 5)
    broken = Tetrahedral((0, 1, 2, 3, 4), 1)
    fleeting = Tetrahedral((0, 1, 2, 3, None), 1)
    formed = Tetrahedral((0, 1, 2, 3, 5), -1)
    reaction.set_atom_stereo_change(broken=broken, formed=formed, fleeting=fleeting)

    assert reaction.subgraph(range(5)).get_atom_stereo_change(0) == {
        Change.BROKEN: broken,
        Change.FLEETING: fleeting,
    }
    assert not reaction.subgraph(range(3)).atom_stereo_changes
