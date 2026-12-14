from typing import Any, cast

import pytest

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph import experimental
from stereomolgraph.algorithms.isomers import (
    generate_fleeting_stereoisomers,
    generate_stereoisomers,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import AtropBond, Tetrahedral


def _undefined_tetrahedral_graph() -> StereoMolGraph:
    graph = StereoMolGraph()
    graph.add_atom(0, "C")
    graph.add_atom(1, "Cl")
    graph.add_atom(2, "Br")
    graph.add_atom(3, "F")
    graph.add_atom(4, "I")

    for atom in (1, 2, 3, 4):
        graph.add_bond(0, atom)

    graph.set_atom_stereo(cast(Any, Tetrahedral((0, 1, 2, 3, 4), None)))
    return graph


def _undefined_fleeting_tetrahedral_graph() -> StereoCondensedReactionGraph:
    graph = StereoCondensedReactionGraph()
    graph.add_atom(0, "C")
    graph.add_atom(1, "Cl")
    graph.add_atom(2, "Br")
    graph.add_atom(3, "F")
    graph.add_atom(4, "I")

    for atom in (1, 2, 3, 4):
        graph.add_bond(0, atom)

    graph.set_atom_stereo_change(fleeting=cast(Any, Tetrahedral((0, 1, 2, 3, 4), None)))
    return graph


def test_generate_stereoisomers_enantiomers_true_no_duplicates():
    graph = _undefined_tetrahedral_graph()

    stereoisomers = list(generate_stereoisomers(graph, enantiomers=True))
    unique_isomers = {g.copy(frozen=True) for g in stereoisomers}

    assert len(stereoisomers) == 2
    assert len(unique_isomers) == 2
    configurations = set()
    for graph in stereoisomers:
        stereo = graph.get_atom_stereo(0)
        assert stereo is not None
        configurations.add((stereo.atoms, stereo.parity))

    assert configurations == {((0, 1, 2, 3, 4), 1), ((0, 2, 1, 3, 4), 1)}


def test_generate_stereoisomers_enantiomers_false_one_representative():
    graph = _undefined_tetrahedral_graph()

    stereoisomers = list(generate_stereoisomers(graph, enantiomers=False))
    unique_isomers = {g.copy(frozen=True) for g in stereoisomers}

    assert len(stereoisomers) == 1
    assert len(unique_isomers) == 1


@pytest.mark.parametrize(
    ("graph_type", "generate"),
    [
        (StereoMolGraph, generate_stereoisomers),
        (StereoCondensedReactionGraph, generate_fleeting_stereoisomers),
    ],
)
def test_enantiomer_pair_with_symmetry_equivalent_fixed_sites(graph_type, generate):
    graph = graph_type()
    graph.add_atom(0, "N")
    # Two equivalent CHFCl arms carry opposite configurations. The CHBrI arm
    # stays in place when the fixed arms are exchanged.
    for center, ligands in [
        (1, ("H", "F", "Cl")),
        (5, ("H", "F", "Cl")),
        (9, ("H", "Br", "I")),
    ]:
        graph.add_atom(center, "C")
        graph.add_bond(0, center)
        for atom, element in enumerate(ligands, start=center + 1):
            graph.add_atom(atom, element)
            graph.add_bond(center, atom)

    fixed = (Tetrahedral((1, 0, 2, 3, 4), 1), Tetrahedral((5, 0, 6, 7, 8), -1))
    for stereo in fixed:
        graph.set_atom_stereo(stereo)
    undefined = Tetrahedral((9, 0, 10, 11, 12), None)
    if isinstance(graph, StereoCondensedReactionGraph):
        graph.set_atom_stereo_change(fleeting=undefined)
    else:
        graph.set_atom_stereo(undefined)

    first, second = generate(graph, enantiomers=True)
    assert first != second
    assert first.enantiomer() == second

    (representative,) = generate(graph, enantiomers=False)
    assert representative in (first, second)
    for isomer in (first, second, representative):
        assert all(isomer.get_atom_stereo(s.central_atom) == s for s in fixed)


def _graph_with_atom_and_bond_stereo() -> tuple[StereoMolGraph, AtropBond]:
    graph = _undefined_tetrahedral_graph()
    for atom, element in enumerate(("H", "Cl", "C", "C", "F", "I"), start=5):
        graph.add_atom(atom, element)
    for a, b in ((5, 7), (6, 7), (7, 8), (8, 9), (8, 10)):
        graph.add_bond(a, b)
    atrop = AtropBond((5, 6, 7, 8, 9, 10), None)
    graph.set_bond_stereo(atrop)
    return graph, atrop


@pytest.mark.parametrize("enantiomers", [False, True])
def test_generate_stereoisomers_preserves_fixed_atom_stereo(enantiomers):
    graph, atrop = _graph_with_atom_and_bond_stereo()
    fixed = Tetrahedral((0, 1, 2, 3, 4), 1)
    graph.set_atom_stereo(fixed)

    isomers = list(
        generate_stereoisomers(graph, enantiomers, bonds=iter((atrop.bond,)))
    )

    assert len(isomers) == 2
    assert all(isomer.get_atom_stereo(0) == fixed for isomer in isomers)
    assert {isomer.get_bond_stereo(atrop.bond) for isomer in isomers} == {
        AtropBond(atrop.atoms, 1),
        AtropBond(atrop.atoms, -1),
    }


def test_generate_stereoisomers_preserves_fixed_bond_stereo():
    graph, atrop = _graph_with_atom_and_bond_stereo()
    fixed = AtropBond(atrop.atoms, 1)
    graph.set_bond_stereo(fixed)

    isomers = list(generate_stereoisomers(graph, atoms=iter((0,))))

    assert len(isomers) == 2
    assert all(isomer.get_bond_stereo(atrop.bond) == fixed for isomer in isomers)
    assert {isomer.get_atom_stereo(0) for isomer in isomers} == {
        Tetrahedral((0, 1, 2, 3, 4), 1),
        Tetrahedral((0, 1, 2, 3, 4), -1),
    }


def test_generate_fleeting_stereoisomers_enantiomers_true_no_duplicates():
    graph = _undefined_fleeting_tetrahedral_graph()

    stereoisomers = list(generate_fleeting_stereoisomers(graph, enantiomers=True))
    unique_isomers = {g.copy(frozen=True) for g in stereoisomers}

    assert len(stereoisomers) == 2
    assert len(unique_isomers) == 2
    configurations = set()
    for graph in stereoisomers:
        stereo_change = graph.get_atom_stereo_change(0)
        assert stereo_change is not None
        fleeting = stereo_change[Change.FLEETING]
        assert fleeting is not None
        configurations.add((fleeting.atoms, fleeting.parity))

    assert configurations == {((0, 1, 2, 3, 4), 1), ((0, 2, 1, 3, 4), 1)}


def test_generate_fleeting_stereoisomers_enantiomers_false_one_representative():
    graph = _undefined_fleeting_tetrahedral_graph()

    stereoisomers = list(generate_fleeting_stereoisomers(graph, enantiomers=False))
    unique_isomers = {g.copy(frozen=True) for g in stereoisomers}

    assert len(stereoisomers) == 1
    assert len(unique_isomers) == 1


def test_generate_fleeting_stereoisomers_preserves_defined_atrop_bond():
    molecule, atrop = _graph_with_atom_and_bond_stereo()
    graph = StereoCondensedReactionGraph(molecule)
    fixed = AtropBond(atrop.atoms, 1)
    graph.set_bond_stereo_change(fleeting=fixed)
    graph.set_atom_stereo_change(fleeting=Tetrahedral((0, 1, 2, 3, 4), None))

    isomers = list(
        generate_fleeting_stereoisomers(graph, enantiomers=True, bonds=(atrop.bond,))
    )

    assert len(isomers) == 2
    assert all(
        isomer.bond_stereo_changes[atrop.bond][Change.FLEETING] == fixed
        for isomer in isomers
    )
    assert {isomer.atom_stereo_changes[0][Change.FLEETING] for isomer in isomers} == {
        Tetrahedral((0, 1, 2, 3, 4), 1),
        Tetrahedral((0, 1, 2, 3, 4), -1),
    }


@pytest.mark.parametrize("enantiomers", [False, True])
def test_generate_fleeting_stereoisomers_preserves_broken_and_formed(enantiomers):
    molecule, atrop = _graph_with_atom_and_bond_stereo()
    graph = StereoCondensedReactionGraph(molecule)
    broken = AtropBond(atrop.atoms, 1)
    formed = AtropBond(atrop.atoms, -1)
    graph.set_bond_stereo_change(broken=broken, fleeting=atrop, formed=formed)

    isomers = list(generate_fleeting_stereoisomers(graph, enantiomers=enantiomers))

    assert len(isomers) == 2
    stages = [isomer.bond_stereo_changes[atrop.bond] for isomer in isomers]
    assert all(s[Change.BROKEN] == broken for s in stages)
    assert all(s[Change.FORMED] == formed for s in stages)
    assert {s[Change.FLEETING] for s in stages} == {broken, formed}


@pytest.mark.parametrize(
    ("make_graph", "generate", "legacy", "default_count"),
    [
        (
            _undefined_tetrahedral_graph,
            generate_stereoisomers,
            experimental.generate_stereoisomers,
            2,
        ),
        (
            _undefined_fleeting_tetrahedral_graph,
            generate_fleeting_stereoisomers,
            experimental.generate_fleeting_stereoisomers,
            1,
        ),
    ],
)
def test_experimental_flag_migration(make_graph, generate, legacy, default_count):
    graph = make_graph()
    for old_args, new_args, count in [
        ((), (), default_count),
        ((False,), (True,), 2),
        ((True,), (False,), 1),
    ]:
        with pytest.warns(DeprecationWarning, match=generate.__name__):
            old_isomers = list(legacy(graph, *old_args))
        assert len(old_isomers) == count
        assert old_isomers == list(generate(graph, *new_args))
