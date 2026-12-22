"""Regression tests for isotope-aware molecular graphs."""

import os
import subprocess
import sys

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
    label_hash,
)
from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms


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

    unlabeled = relabeled.copy()
    unlabeled.set_atom_attribute(12, "isotope", 0)
    assert graph != unlabeled


def test_derived_graphs_do_not_share_isotopes_with_frozen_source():
    source = MolGraph()
    source.add_atom(0, "C", isotope=13)
    source.freeze()

    with pytest.raises(TypeError):
        source.atoms_with_attributes[0]["isotope"] = 12

    for derived in (
        source.subgraph(iter(source.atoms)),
        source.relabel_atoms({0: 10}),
        MolGraph.compose([source]),
    ):
        (atom,) = derived.atoms
        derived.set_atom_attribute(atom, "isotope", 12)
        assert source.get_atom_isotope(0) == 13


def test_isotope_defaults_and_validation():
    graph = MolGraph()
    graph.add_atom(0, "C")
    assert graph.get_atom_isotope(0) == 0
    with pytest.raises(KeyError, match="99"):
        graph.get_atom_isotope(99)
    assert not graph.has_atom(99)
    assert graph.atom_types == (6,)

    graph.set_atom_attribute(0, "isotope", 13)
    assert graph.isotopes == (13,)
    graph.set_atom_attribute(0, "isotope", 0)
    assert "isotope" not in graph.get_atom_attributes(0)
    for invalid in (-1, True, 1.5, "13", 65536):
        with pytest.raises(ValueError):
            graph.set_atom_attribute(0, "isotope", invalid)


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


def test_custom_labels_override_element_and_isotope_in_subgraph_matching():
    query = MolGraph()
    query.add_atom(0, "H", isotope=2)
    target = MolGraph()
    target.add_atom(10, "H", isotope=2)
    target.add_atom(11, "H")
    target.add_atom(12, "O")
    target.add_bond(10, 12)
    target.add_bond(11, 12)

    mappings = vf2pp_all_isomorphisms(query, target, subgraph=True)
    assert list(mappings) == [{0: 10}]

    labels = (np.array([0]), np.array([1, 0, 0]))
    mappings = vf2pp_all_isomorphisms(query, target, labels, subgraph=True)
    assert {mapping[0] for mapping in mappings} == {11, 12}


def test_custom_atom_labels_require_integers_and_distinguish_missing_values():
    graph = MolGraph()
    graph.add_atom(0, "C", charge=np.int64(0))
    graph.add_atom(1, "C")
    labels = label_hash(graph, ("charge",))
    assert labels[0] != labels[1]

    graph.set_atom_attribute(1, "charge", "0")
    with pytest.raises(TypeError, match="charge.*integer"):
        label_hash(graph, ("charge",))


def test_invariant_hashes_are_independent_of_python_hash_seed():
    script = """
from stereomolgraph import CondensedReactionGraph
from stereomolgraph.algorithms.circular import label_hash
from stereomolgraph.stereodescriptors import PlanarBond, Tetrahedral

graph = CondensedReactionGraph()
graph.add_atom(0, "C", isotope=13, charge=-1)
graph.add_atom(1, "H", isotope=2)
graph.add_formed_bond(0, 1)
labels = label_hash(graph, ("charge", "isotope", "atom_type"))
assert labels.tolist() == label_hash(graph, ("atom_type", "isotope", "charge")).tolist()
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
    graph = graph_type.from_rdmol(molecule)
    converted = graph.to_rdmol(generate_bond_orders=False)

    assert graph.isotopes == tuple(atom.GetIsotope() for atom in molecule.GetAtoms())
    assert tuple(atom.GetIsotope() for atom in converted.GetAtoms()) == graph.isotopes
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
