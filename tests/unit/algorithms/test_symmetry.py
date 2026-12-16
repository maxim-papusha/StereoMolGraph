"""Compare pruned atom orbits with the exhaustive stereo-aware VF2++ search."""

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
