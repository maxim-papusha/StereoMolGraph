"""Regression tests for isotope-aware molecular graphs."""

import os
import pickle
import subprocess
import sys
from collections import defaultdict

import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.algorithms.circular import (
    circular_fingerprint,
    circular_stereo_fingerprint,
    color_refine_crg,
    label_hash,
)
from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms
from stereomolgraph.graphs.crg import Change


@pytest.mark.parametrize(
    "graph_type",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_isotopes_contribute_to_graph_identity(graph_type):
    graph = graph_type()
    graph.add_atom(0, "C", isotope=13)
    graph.add_atom(1, "H", isotope=2)
    graph.add_bond(0, 1)
    relabeled = graph.relabel_atoms({0: 12, 1: 11})

    assert graph == relabeled
    assert hash(graph.freeze()) == hash(relabeled.freeze())

    different = relabeled.copy()
    different.set_atom_attribute(12, "isotope", 0)
    assert graph != different


@pytest.mark.parametrize("operation", ["subgraph", "relabel", "compose"])
def test_derived_graph_can_edit_isotope_without_changing_frozen_source(operation):
    source = MolGraph()
    source.add_atom(0, "C", isotope=13)
    original_hash = hash(source.freeze())

    if operation == "subgraph":
        derived = source.subgraph(iter(source.atoms))
        atom = 0
    elif operation == "relabel":
        atom = 10
        derived = source.relabel_atoms({0: atom})
    else:
        derived = MolGraph.compose([source])
        atom = 0

    assert derived == source
    derived.set_atom_attribute(atom, "isotope", 12)
    assert source.get_atom_isotope(0) == 13
    assert hash(source.copy(frozen=True)) == original_hash


def test_freezing_detaches_atom_and_bond_attributes():
    graph = CondensedReactionGraph()
    graph.add_atom(0, "C", isotope=13)
    graph.add_atom(1, "H")
    graph.add_formed_bond(0, 1)
    bond = frozenset({0, 1})
    atom_attrs = graph.atoms_with_attributes[0]
    bond_attrs = graph.bonds_with_attributes[bond]

    graph.freeze()
    atom_attrs["isotope"] = 12
    bond_attrs["reaction"] = Change.BROKEN

    assert graph.get_atom_isotope(0) == 13
    assert graph.get_formed_bonds() == {bond}
    with pytest.raises(TypeError):
        graph.atoms_with_attributes[0]["isotope"] = 12
    with pytest.raises(TypeError):
        graph.bonds_with_attributes[bond]["reaction"] = Change.BROKEN


def test_unpickling_refreshes_legacy_frozen_graph_caches():
    graph = MolGraph()
    graph.add_atom(0, "C")
    graph.freeze()
    expected_hash = hash(graph)
    graph._atom_attrs = defaultdict(dict, graph._atom_attrs)
    graph._color_cache = np.zeros(1, dtype=np.int64)
    graph._hash_cache = expected_hash + 1

    restored = pickle.loads(pickle.dumps(graph))
    assert hash(restored) == expected_hash
    assert restored == graph.copy()
    with pytest.raises(KeyError):
        restored.get_atom_type(99)
    assert list(restored.atoms) == [0]


def test_isotope_defaults_and_validation():
    graph = MolGraph()
    graph.add_atom(0, "C")
    assert graph.get_atom_isotope(0) == 0

    graph.set_atom_attribute(0, "isotope", 13)
    assert graph.isotopes == (13,)
    graph.set_atom_attribute(0, "isotope", 0)
    assert "isotope" not in graph.get_atom_attributes(0)
    for invalid in (-1, True, 1.5, "13"):
        with pytest.raises(ValueError):
            graph.set_atom_attribute(0, "isotope", invalid)

    with pytest.raises(KeyError):
        graph.get_atom_isotope(99)
    with pytest.raises(KeyError):
        graph.set_atom_attribute(99, "isotope", 2)
    assert list(graph.atoms) == [0]


@pytest.mark.parametrize(
    "fingerprint", [circular_fingerprint, circular_stereo_fingerprint]
)
def test_fingerprints_preserve_central_and_neighbor_isotopes(fingerprint):
    graph = StereoMolGraph()
    graph.add_atom(0, "Ca", isotope=40)
    graph.add_atom(1, "H", isotope=1)
    graph.add_bond(0, 1)

    original = fingerprint(graph, radius=1, accumulate=False)
    graph.set_atom_attribute(0, "isotope", 48)
    assert not np.array_equal(fingerprint(graph, radius=1, accumulate=False), original)

    graph.set_atom_attribute(0, "isotope", 40)
    graph.set_atom_attribute(1, "isotope", 2)
    assert not np.array_equal(fingerprint(graph, radius=1, accumulate=False), original)


def test_subgraph_matching_requires_isotopes_with_custom_labels():
    query = MolGraph()
    query.add_atom(0, "H", isotope=2)
    target = MolGraph()
    target.add_atom(10, "H")
    target.add_atom(11, "H")
    target.add_bond(10, 11)
    labels = (np.zeros(1, dtype=np.int64), np.zeros(2, dtype=np.int64))

    assert not list(vf2pp_all_isomorphisms(query, target, labels, subgraph=True))
    target.set_atom_attribute(10, "isotope", 2)
    mappings = vf2pp_all_isomorphisms(query, target, labels, subgraph=True)
    assert list(mappings) == [{0: 10}]


def test_invariant_hashes_are_independent_of_python_hash_seed():
    script = """
from stereomolgraph import CondensedReactionGraph
from stereomolgraph.algorithms.circular import label_hash
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import PlanarBond, Tetrahedral

graph = CondensedReactionGraph()
graph.add_atom(0, "C", isotope=13, reaction=Change.FORMED)
graph.add_atom(1, "H", isotope=2, labels=frozenset({"left", "right"}))
graph.add_formed_bond(0, 1)
labels = label_hash(graph, ("labels", "isotope", "atom_type"))
assert labels.tolist() == label_hash(graph, ("atom_type", "isotope", "labels")).tolist()
print(labels, hash(graph.freeze()))
print(hash(Tetrahedral((0, 1, None, 2, 3), 1)))
print(hash(PlanarBond((0, None, 1, 2, 3, None), 0)))
"""
    results = [
        subprocess.check_output(
            [sys.executable, "-c", script],
            env={**os.environ, "PYTHONHASHSEED": str(seed)},
            text=True,
        )
        for seed in (11, 19)
    ]
    assert results[0] == results[1]


@pytest.mark.parametrize("graph_type", [MolGraph, StereoMolGraph])
def test_rdkit_roundtrip_preserves_isotope_placement_and_tetrahedral_stereo(graph_type):
    molecule = Chem.AddHs(Chem.MolFromSmiles("[13C@H]([2H])([3H])F"))
    expected = [
        (atom.GetAtomicNum(), atom.GetIsotope()) for atom in molecule.GetAtoms()
    ]
    graph = graph_type.from_rdmol(molecule)

    assert [
        (graph.get_atom_type(atom), graph.get_atom_isotope(atom))
        for atom in graph.atoms
    ] == expected
    converted = graph.to_rdmol(generate_bond_orders=False)
    assert [
        (atom.GetAtomicNum(), atom.GetIsotope()) for atom in converted.GetAtoms()
    ] == expected
    if isinstance(graph, StereoMolGraph):
        assert graph != graph.enantiomer()
        assert graph_type.from_rdmol(converted) == graph


@pytest.mark.parametrize("legacy_perception", [False, True])
def test_rdkit_roundtrip_preserves_isotope_defined_alkenes(legacy_perception):
    previous_perception = Chem.GetUseLegacyStereoPerception()
    Chem.SetUseLegacyStereoPerception(legacy_perception)
    try:
        smiles = ("[12CH3]/C([13CH3])=C(C)/F", "[12CH3]/C([13CH3])=C(C)\\F")
        molecules = [Chem.AddHs(Chem.MolFromSmiles(smile)) for smile in smiles]
        graphs = [StereoMolGraph.from_rdmol(molecule) for molecule in molecules]

        assert graphs[0] != graphs[1]
        for graph, molecule in zip(graphs, molecules, strict=True):
            assert Chem.MolToSmiles(graph.to_rdmol()) == Chem.MolToSmiles(molecule)
            connectivity = graph.to_rdmol(generate_bond_orders=False)
            assert StereoMolGraph.from_rdmol(connectivity) == graph
    finally:
        Chem.SetUseLegacyStereoPerception(previous_perception)


def test_rdkit_export_rejects_isotopes_outside_its_range():
    graph = MolGraph()
    graph.add_atom(0, "C", isotope=65535)
    molecule = graph.to_rdmol(generate_bond_orders=False)
    assert molecule.GetAtomWithIdx(0).GetIsotope() == 65535

    graph.set_atom_attribute(0, "isotope", 65536)
    with pytest.raises(ValueError, match="65536.*65535"):
        graph.to_rdmol(generate_bond_orders=False)


def test_reaction_graph_preserves_and_checks_isotopes():
    reactant = StereoMolGraph()
    reactant.add_atom(0, "C", isotope=13)
    reactant.add_atom(1, "H", isotope=2)
    product = reactant.copy()
    product.add_bond(0, 1)
    reaction = StereoCondensedReactionGraph.from_graphs(reactant, product)
    assert reaction.reactant(keep_attributes=False).isotopes == (13, 2)
    assert reaction.product(keep_attributes=False).isotopes == (13, 2)

    labels = label_hash(reaction)
    expected_labels = labels.copy()
    np.testing.assert_array_equal(
        color_refine_crg(reaction, atom_labels=labels), color_refine_crg(reaction)
    )
    np.testing.assert_array_equal(labels, expected_labels)

    mismatched = product.copy()
    mismatched.set_atom_attribute(0, "isotope", 12)
    with pytest.raises(ValueError, match="Reactant and product.*isotopes"):
        StereoCondensedReactionGraph.from_graphs(reactant, mismatched)
    with pytest.raises(ValueError, match="Transition state.*isotopes"):
        StereoCondensedReactionGraph.from_graphs(reactant, product, ts_graph=mismatched)
