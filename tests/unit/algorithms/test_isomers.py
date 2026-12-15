import pytest

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph, experimental
from stereomolgraph.algorithms.isomers import (
    generate_fleeting_stereoisomers,
    generate_stereoisomers,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import AtropBond, Tetrahedral


def _graph(graph_type=StereoMolGraph):
    graph = graph_type()
    for i, element in enumerate("C Cl Br F I H Cl C C F I".split()):
        graph.add_atom(i, element)
    for i in range(1, 5):
        graph.add_bond(0, i)
    for a, b in ((5, 7), (6, 7), (7, 8), (8, 9), (8, 10)):
        graph.add_bond(a, b)
    return graph


def test_molecular_mirror_pairs_and_explicit_selection():
    graph = _graph()
    atom = Tetrahedral((0, 1, 2, 3, 4))
    bond = AtropBond((5, 6, 7, 8, 9, 10))
    graph.set_atom_stereo(atom)
    graph.set_bond_stereo(bond)

    first, mirror, other, other_mirror = generate_stereoisomers(graph)
    assert not first.frozen
    assert mirror == first.enantiomer()
    assert mirror.bond_stereo[bond.bond] == first.bond_stereo[bond.bond].invert()
    assert other_mirror == other.enantiomer()
    assert list(generate_stereoisomers(graph, enantiomers=False)) == [first, other]

    # Reassign only the named site, leaving its partner fixed.
    by_atom = list(generate_stereoisomers(first, atoms=iter([0])))
    by_bond = list(generate_stereoisomers(first, bonds=iter([bond.bond])))
    assert {g.get_atom_stereo(0) for g in by_atom} == atom.get_isomers()
    assert all(g.bond_stereo == first.bond_stereo for g in by_atom)
    assert {g.get_bond_stereo(bond.bond) for g in by_bond} == bond.get_isomers()
    assert all(g.atom_stereo == first.atom_stereo for g in by_bond)


def test_ordinary_generation_preserves_reaction_stages():
    graph = _graph(StereoCondensedReactionGraph)
    site = Tetrahedral((0, 1, 2, 3, 4))
    broken = AtropBond((5, 6, 7, 8, 9, 10), 1)
    graph.set_atom_stereo(site)
    graph.set_bond_stereo_change(broken=broken, formed=broken.invert())

    first, second = generate_stereoisomers(graph)
    assert {first.atom_stereo[0], second.atom_stereo[0]} == site.get_isomers()
    for isomer in (first, second):
        assert isomer.bond_stereo_changes == graph.bond_stereo_changes


def test_fleeting_generation_preserves_assigned_stages():
    graph = _graph(StereoCondensedReactionGraph)
    fixed = Tetrahedral((0, 1, 2, 3, 4), 1)
    bond = AtropBond((5, 6, 7, 8, 9, 10))
    broken, formed = bond.get_isomers()
    graph.set_atom_stereo_change(fleeting=fixed)
    graph.set_bond_stereo_change(broken=broken, fleeting=bond, formed=formed)

    results = list(generate_fleeting_stereoisomers(graph, enantiomers=True, atoms=[0]))
    assert len(results) == 2
    for isomer in results:
        assert isomer.frozen
        assert isomer.atom_stereo_changes[0][Change.FLEETING] == fixed
        stages = isomer.bond_stereo_changes[bond.bond]
        assert stages[Change.BROKEN] == broken
        assert stages[Change.FORMED] == formed
    assert {g.bond_stereo_changes[bond.bond][Change.FLEETING] for g in results} == {
        broken,
        formed,
    }
    mirror = results[0].enantiomer().bond_stereo_changes[bond.bond]
    assert mirror[Change.BROKEN] == formed
    assert mirror[Change.FORMED] == broken
    assert graph.bond_stereo_changes[bond.bond][Change.FLEETING] == bond


@pytest.mark.parametrize(
    "graph_type, generate, default_count",
    [
        (StereoMolGraph, generate_stereoisomers, 2),
        (StereoCondensedReactionGraph, generate_fleeting_stereoisomers, 1),
    ],
)
def test_equivalent_fixed_sites_and_legacy_flags(graph_type, generate, default_count):
    graph = graph_type()
    graph.add_atom(0, "N")
    # Mirroring exchanges the two fixed CHFCl arms.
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
    site = Tetrahedral((9, 0, 10, 11, 12))
    if isinstance(graph, StereoCondensedReactionGraph):
        graph.set_atom_stereo_change(fleeting=site)
    else:
        graph.set_atom_stereo(site)

    first, second = generate(graph, enantiomers=True)
    assert first != second
    assert first.enantiomer() == second
    assert list(generate(graph, enantiomers=False)) == [first]
    for isomer in (first, second):
        assert all(isomer.get_atom_stereo(s.central_atom) == s for s in fixed)

    assert len(list(generate(graph))) == default_count
    legacy = getattr(experimental, generate.__name__)
    for old, new in [((), ()), ((False,), (True,)), ((True,), (False,))]:
        with pytest.warns(DeprecationWarning, match=generate.__name__):
            assert list(legacy(graph, *old)) == list(generate(graph, *new))


def test_empty_graph_yields_one_isomer():
    (isomer,) = generate_stereoisomers(StereoMolGraph())
    assert isomer.n_atoms == 0
