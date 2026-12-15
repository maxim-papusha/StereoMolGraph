"""Regression tests for isotope-aware molecular graphs."""

import pickle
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
from stereomolgraph.algorithms.circular import label_hash
from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms
from stereomolgraph.algorithms.symmetry import symmetry_number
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


def test_isotope_labels_are_independent_of_attribute_order():
    graph = MolGraph()
    graph.add_atom(0, "C")
    graph.add_atom(1, "C", isotope=13)

    labels = label_hash(graph)
    assert labels[0] != labels[1]
    assert np.array_equal(labels, label_hash(graph, ("isotope", "atom_type")))
    assert label_hash(graph, ("atom_type",)).tolist() == [6, 6]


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


def test_deuterating_methane_reduces_symmetry():
    graph = StereoMolGraph.from_rdmol(Chem.AddHs(Chem.MolFromSmiles("C")))
    assert symmetry_number(graph) == 24
    graph.set_atom_attribute(1, "isotope", 2)
    assert symmetry_number(graph) == 6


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

    mismatched = product.copy()
    mismatched.set_atom_attribute(0, "isotope", 12)
    with pytest.raises(ValueError, match="Reactant and product.*isotopes"):
        StereoCondensedReactionGraph.from_graphs(reactant, mismatched)
    with pytest.raises(ValueError, match="Transition state.*isotopes"):
        StereoCondensedReactionGraph.from_graphs(reactant, product, ts_graph=mismatched)
