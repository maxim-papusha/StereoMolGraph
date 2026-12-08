from typing import Any, cast

import pytest

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.experimental import (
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


def test_generate_stereoisomers_enantiomers_false_no_duplicates():
    graph = _undefined_tetrahedral_graph()

    stereoisomers = list(generate_stereoisomers(graph, enantiomers=False))
    unique_isomers = {g.copy(frozen=True) for g in stereoisomers}

    assert len(stereoisomers) == 2
    assert len(unique_isomers) == 2
    configurations = set()
    for graph in stereoisomers:
        stereo = graph.get_atom_stereo(0)
        assert stereo is not None
        configurations.add((stereo.atoms, stereo.parity))

    assert configurations == {((0, 1, 2, 3, 4), 1), ((0, 2, 1, 3, 4), 1)}


def test_generate_stereoisomers_enantiomers_true_one_representative():
    graph = _undefined_tetrahedral_graph()

    stereoisomers = list(generate_stereoisomers(graph, enantiomers=True))
    unique_isomers = {g.copy(frozen=True) for g in stereoisomers}

    assert len(stereoisomers) == 1
    assert len(unique_isomers) == 1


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


def test_generate_fleeting_stereoisomers_enantiomers_false_no_duplicates():
    graph = _undefined_fleeting_tetrahedral_graph()

    stereoisomers = list(generate_fleeting_stereoisomers(graph, enantiomers=False))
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


def test_generate_fleeting_stereoisomers_enantiomers_true_one_representative():
    graph = _undefined_fleeting_tetrahedral_graph()

    stereoisomers = list(generate_fleeting_stereoisomers(graph, enantiomers=True))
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
        generate_fleeting_stereoisomers(graph, enantiomers=False, bonds=(atrop.bond,))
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
