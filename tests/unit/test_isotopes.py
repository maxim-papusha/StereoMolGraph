"""Regression tests for isotope-aware molecular graphs."""

import numpy as np
import pytest
from rdkit import Chem

from stereomolgraph import MolGraph, StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.algorithms.circular import (
    circular_fingerprint,
    circular_stereo_fingerprint,
)
from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms


def test_isotope_lookup_does_not_create_atoms():
    graph = MolGraph()
    graph.add_atom(0, "C")
    assert graph.get_atom_isotope(0) == 0
    with pytest.raises(KeyError):
        graph.get_atom_isotope(99)
    assert graph.atom_types == (6,)


def test_isotope_matching_and_custom_labels():
    query = MolGraph()
    query.add_atom(0, "H", isotope=2)
    target = query.relabel_atoms({0: 1})
    target.set_atom_attribute(1, "isotope", 0)
    assert query != target

    target.add_atom(2, "O")
    assert not list(vf2pp_all_isomorphisms(query, target, subgraph=True))
    labels = (np.array([0]), np.array([1, 0]))
    mappings = vf2pp_all_isomorphisms(query, target, labels, subgraph=True)
    assert list(mappings) == [{0: 2}]


@pytest.mark.parametrize(
    "fingerprint", [circular_fingerprint, circular_stereo_fingerprint]
)
def test_fingerprints_preserve_central_and_neighbor_isotopes(fingerprint):
    graph = StereoMolGraph()
    graph.add_atom(0, "Ca", isotope=40)
    graph.add_atom(1, "H")
    graph.add_bond(0, 1)

    original = fingerprint(graph, radius=1, accumulate=False)
    graph.set_atom_attribute(0, "isotope", 48)
    assert not np.array_equal(fingerprint(graph, radius=1, accumulate=False), original)

    graph.set_atom_attribute(0, "isotope", 40)
    graph.set_atom_attribute(1, "isotope", 2)
    assert not np.array_equal(fingerprint(graph, radius=1, accumulate=False), original)


@pytest.mark.parametrize(
    "smiles",
    ["[13C@H]([2H])([3H])F", "[12CH3]/C([13CH3])=C(C)/F", "[12CH3]C([13CH3])=C(C)F"],
)
def test_rdkit_isotope_stereo_roundtrip(smiles):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    graph = StereoMolGraph.from_rdmol(molecule)
    assert Chem.MolToSmiles(graph.to_rdmol()) == Chem.MolToSmiles(molecule)
    connectivity = graph.to_rdmol(generate_bond_orders=False)
    assert StereoMolGraph.from_rdmol(connectivity) == graph


def test_reaction_preserves_isotopes_without_extra_attributes():
    reactant = StereoMolGraph()
    reactant.add_atom(0, "C", isotope=13)
    reactant.add_atom(1, "H")
    product = reactant.copy()
    product.add_bond(0, 1)

    reaction = StereoCondensedReactionGraph.from_graphs(reactant, product)
    assert reaction.reactant(keep_attributes=False).isotopes == (13, 0)
    assert reaction.product(keep_attributes=False).isotopes == (13, 0)

    product.set_atom_attribute(0, "isotope", 12)
    with pytest.raises(ValueError, match="isotopes"):
        StereoCondensedReactionGraph.from_graphs(reactant, product)
