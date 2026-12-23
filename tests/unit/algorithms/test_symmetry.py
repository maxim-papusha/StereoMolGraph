"""Compare pruned orbits and symmetry numbers with exhaustive stereo-aware VF2++."""

from types import MappingProxyType

import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph import StereoMolGraph
from stereomolgraph.algorithms import isomorphism
from stereomolgraph.algorithms._automorphism import stabilizer_orbit
from stereomolgraph.algorithms.isomorphism import (
    _automorphism_generators,
    vf2pp_all_isomorphisms,
)
from stereomolgraph.algorithms.symmetry import (
    atom_automorphism_classes,
    bond_automorphism_classes,
    bond_symmetry_number,
    external_symmetry_number,
    symmetry_number,
)
from stereomolgraph.stereodescriptors import Tetrahedral, TrigonalBipyramidal


def _check_generators(graph):
    """Verify group generation as well as the coarser atom partition."""
    atoms = tuple(graph.atoms)
    exhaustive = list(vf2pp_all_isomorphisms(graph, graph, stereo=True))
    expected = atom_automorphism_classes(graph, mappings=iter(exhaustive))
    assert atom_automorphism_classes(graph, prune_automorphisms=True) == expected
    assert bond_automorphism_classes(
        graph, prune_automorphisms=True
    ) == bond_automorphism_classes(graph, exhaustive)
    assert symmetry_number(graph, prune_automorphisms=True) == len(exhaustive)
    assert symmetry_number(graph) == len(exhaustive)

    generators = list(_automorphism_generators(graph))
    generated = {atoms}
    pending = [atoms]
    while pending:
        permutation = pending.pop()
        for generator in generators:
            image = tuple(generator[atom] for atom in permutation)
            if image not in generated:
                generated.add(image)
                pending.append(image)
    assert generated == {tuple(m[a] for a in atoms) for m in exhaustive}
    return expected


def test_generators_respect_symmetry_number_labels():
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles("C")))
    # Distinguish one H, leaving the other three free to permute.
    labels = np.array([6, 2, 1, 1, 1], dtype=np.int64)
    generators = list(_automorphism_generators(graph, atom_labels=labels))
    assert all(perm[1] == 1 for perm in generators)
    assert stabilizer_orbit([2], generators, []) == {2, 3, 4}

    assert symmetry_number(graph, atom_labels=labels, prune_automorphisms=True) == 6


def test_disconnected_cycles_with_sparse_ids():
    graph = StereoMolGraph()
    triangle = (40, -7, 12)
    square = (9, 0, 8, 21)
    for cycle in (triangle, square):
        for atom in cycle:
            graph.add_atom(atom, "C")
        for source, target in zip(cycle, cycle[1:] + cycle[:1]):
            graph.add_bond(source, target)

    orbits = _check_generators(graph.freeze())
    assert orbits[40] == set(triangle)
    assert orbits[9] == set(square)


@pytest.mark.parametrize("parity", [1, None])
def test_trigonal_bipyramidal_ligand_orbits(parity):
    graph = StereoMolGraph()
    graph.add_atom(0, "P")
    for atom in range(1, 6):
        graph.add_atom(atom, "F")
        graph.add_bond(0, atom)
    graph.set_atom_stereo(TrigonalBipyramidal((0, 1, 2, 3, 4, 5), parity))

    orbits = _check_generators(graph)
    if parity is None:
        assert orbits[1] == {1, 2, 3, 4, 5}
    else:
        assert orbits[1] == {1, 2}
        assert orbits[3] == {3, 4, 5}


def test_assigned_and_undefined_stereo_stay_separate():
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles("CC")))
    graph.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), 1))
    graph.set_atom_stereo(Tetrahedral((1, 0, 5, 6, 7), None))

    orbits = _check_generators(graph)
    assert orbits[0] == {0}
    assert orbits[2] == {2, 3, 4}
    assert orbits[5] == {5, 6, 7}


@pytest.mark.parametrize("smiles", ["F/C=C/F", "F/C=C\\F", "F[C@](Cl)(Br)I", "O.O"])
def test_molecular_orbits(smiles):
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    _check_generators(graph)


@pytest.mark.parametrize(
    "smiles, bond, internal, external",
    [
        ("CC", (0, 1), 3, 6),
        ("CC(C)(C)C", (1, 2), 3, 12),
        ("CC(C)CCC", (0, 1), 3, 1),
        ("CC(C)CCC", (1, 3), 1, 1),
        ("CC(=O)C", (0, 1), 3, 2),
        ("CO", (0, 1), 3, 3),
        ("C=C", (0, 1), 1, 4),
        # The two rotor factors in p-cresol are coupled.
        ("Cc1ccc(O)cc1", (0, 1), 6, 1),
        ("Cc1ccc(O)cc1", (4, 5), 2, 1),
    ],
)
def test_bond_and_external_symmetry_numbers(smiles, bond, internal, external):
    graph = StereoMolGraph.from_rdmol(
        Chem.AddHs(Chem.MolFromSmiles(smiles)), stereo_complete=True
    ).freeze()
    stereo = dict(graph.stereo)
    bond = frozenset(bond)
    for prune in (False, True):
        assert bond_symmetry_number(graph, bond, prune_automorphisms=prune) == internal
        assert external_symmetry_number(graph, prune_automorphisms=prune) == external
        assert graph.stereo == stereo


@pytest.mark.parametrize(
    "smiles", ["C(c1cc(CF)cc(CF)c1)F", "C(c1cc(cc(CF)c1)CF)F", "Cc1cc(C)cc(C)c1"]
)
def test_external_symmetry_matches_exhaustive_for_each_atom_order(smiles):
    graph = StereoMolGraph.from_rdmol(
        Chem.AddHs(Chem.MolFromSmiles(smiles)), stereo_complete=True
    )
    expected = external_symmetry_number(graph)
    assert external_symmetry_number(graph, prune_automorphisms=True) == expected


def test_bond_orientation_after_backtracking_over_a_disconnected_component():
    graph = StereoMolGraph()
    # Cyclopropane and propane with sparse IDs. Reversing the traversal must
    # preserve candidate order at the start of the second component.
    a, b, c, d, e, f = 272, 1152, 1552, 128, 512, 240
    for atom in (a, b, c, d, e, f):
        graph.add_atom(atom, "C")
    for bond in ((a, b), (b, c), (c, a), (d, e), (d, f)):
        graph.add_bond(*bond)
    source, target = frozenset((a, b)), frozenset((b, c))
    matches = [
        p
        for p in vf2pp_all_isomorphisms(graph, graph, stereo=True)
        if frozenset((p[a], p[b])) == target
    ]
    assert isomorphism._last_bond_automorphism(graph, source, target) == matches[-1]


@pytest.mark.parametrize("prune", [False, True])
def test_symmetry_numbers_use_supplied_mappings(prune):
    graph = StereoMolGraph.from_rdmol(
        Chem.AddHs(Chem.MolFromSmiles("CC")), stereo_complete=True
    )
    # Exchanging the methyl groups preserves the bond but moves its endpoints.
    identity = MappingProxyType({a: a for a in graph.atoms})
    swap = MappingProxyType({0: 1, 1: 0, 2: 5, 3: 6, 4: 7, 5: 2, 6: 3, 7: 4})
    bond = frozenset({0, 1})
    maps = [identity, swap]
    assert bond_symmetry_number(graph, bond, iter(maps), prune_automorphisms=prune) == 1
    assert external_symmetry_number(graph, iter(maps), prune_automorphisms=prune) == 2


def test_pruning_reduces_the_number_of_completed_matches(monkeypatch):
    graph = StereoMolGraph.from_rdmol(
        Chem.AddHs(Chem.MolFromSmiles("CC(C)(C)C")), stereo_complete=True
    )
    search = isomorphism._vf2pp_search
    completed = 0

    def observe_search(*args):
        nonlocal completed
        for mapping in search(*args):
            completed += 1
            yield mapping

    monkeypatch.setattr(isomorphism, "_vf2pp_search", observe_search)
    orbits = atom_automorphism_classes(graph, prune_automorphisms=True)
    assert orbits[0] == {0, 2, 3, 4}
    assert orbits[5] == set(range(5, 17))
    assert 0 < completed < 972
    completed = 0
    assert symmetry_number(graph, prune_automorphisms=True) == 972
    assert 0 < completed < 972
    completed = 0
    assert bond_symmetry_number(graph, frozenset({1, 2}), prune_automorphisms=True) == 3
    assert 0 < completed < 972
    completed = 0
    assert external_symmetry_number(graph, prune_automorphisms=True) == 12
    assert 0 < completed < 972


def test_supplied_mappings_override_automatic_search():
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles("C")))
    swap = {0: 0, 1: 2, 2: 1, 3: 3, 4: 4}
    orbits = atom_automorphism_classes(
        graph, mappings=iter([swap]), prune_automorphisms=True
    )
    assert orbits == {0: {0}, 1: {1, 2}, 2: {1, 2}, 3: {3}, 4: {4}}
    assert orbits[1] is not orbits[2]
    assert atom_automorphism_classes(graph, mappings=[]) == {
        a: {a} for a in graph.atoms
    }


@pytest.mark.parametrize("prune", [False, True])
def test_empty_graph_has_identity_only(prune):
    graph = StereoMolGraph()
    assert atom_automorphism_classes(graph, prune_automorphisms=prune) == {}
    assert symmetry_number(graph, prune_automorphisms=prune) == 1
    assert list(vf2pp_all_isomorphisms(graph, graph, stereo=True)) == [{}]
