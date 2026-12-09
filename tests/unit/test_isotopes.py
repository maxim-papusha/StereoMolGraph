"""Regression tests for isotope-aware molecular graphs."""

import json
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
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import PlanarBond, Tetrahedral


@pytest.mark.parametrize(
    "graph_type",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_isotope_aware_equality_and_hash(graph_type):
    labeled = graph_type()
    labeled.add_atom(0, "C", isotope=13)
    labeled.add_atom(1, "H", isotope=2)
    labeled.add_bond(0, 1)

    renumbered = graph_type()
    renumbered.add_atom(11, "H", isotope=2)
    renumbered.add_atom(12, "C", isotope=13)
    renumbered.add_bond(12, 11)
    assert labeled.isotopes == (13, 2)
    assert labeled == renumbered
    assert hash(labeled.freeze()) == hash(renumbered.freeze())

    ordinary = graph_type()
    ordinary.add_atom(0, "C")
    ordinary.add_atom(1, "H")
    ordinary.add_bond(0, 1)
    assert labeled != ordinary


@pytest.mark.parametrize(
    "graph_type",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
@pytest.mark.parametrize(
    ("derive", "derived_atom"),
    [
        pytest.param(lambda graph: graph.subgraph(iter(graph.atoms)), 0, id="subgraph"),
        pytest.param(lambda graph: graph.relabel_atoms({0: 10}), 10, id="relabel"),
        pytest.param(lambda graph: type(graph).compose([graph]), 0, id="compose"),
    ],
)
def test_derived_isotope_edits_preserve_frozen_graph_hash(
    graph_type, derive, derived_atom
):
    source = graph_type()
    source.add_atom(0, "C", isotope=13)
    source.add_atom(1, "H")
    source.add_bond(0, 1)
    if isinstance(source, StereoMolGraph):
        for atom, element in enumerate(("F", "Cl", "Br"), start=2):
            source.add_atom(atom, element)
            source.add_bond(0, atom)
        source.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), 1))
    if isinstance(source, CondensedReactionGraph):
        source.set_bond_attribute(0, 1, "reaction", Change.FORMED)
    source.freeze()
    equivalent = source.copy(frozen=True)
    original_hash = hash(source)

    derived = derive(source)
    assert derived == source
    derived.set_atom_attribute(derived_atom, "isotope", 12)
    if isinstance(derived, CondensedReactionGraph):
        derived.set_bond_attribute(derived_atom, 1, "reaction", Change.BROKEN)
        assert source.get_bond_attribute(0, 1, "reaction") == Change.FORMED

    assert derived.get_atom_isotope(derived_atom) == 12
    assert source.get_atom_isotope(0) == 13
    assert source == equivalent
    assert hash(source) == hash(source.copy(frozen=True)) == original_hash


def test_frozen_graph_isotope_is_protected_through_atom_attributes():
    graph = MolGraph()
    graph.add_atom(0, "C", isotope=13)
    mutable_attributes = graph.atoms_with_attributes[0]
    original_hash = hash(graph.freeze())

    mutable_attributes["isotope"] = 12
    with pytest.raises(TypeError):
        graph.atoms_with_attributes[0]["isotope"] = 12

    assert graph.get_atom_isotope(0) == 13
    assert hash(graph.copy(frozen=True)) == original_hash


def test_frozen_reaction_bond_is_protected_through_bond_attributes():
    graph = CondensedReactionGraph()
    graph.add_atom(0, "C", isotope=13)
    graph.add_atom(1, "H")
    graph.add_formed_bond(0, 1)
    bond = frozenset({0, 1})
    mutable_attributes = graph.bonds_with_attributes[bond]
    original_hash = hash(graph.freeze())

    mutable_attributes["reaction"] = Change.BROKEN
    with pytest.raises(TypeError):
        graph.bonds_with_attributes[bond]["reaction"] = Change.BROKEN

    assert graph.get_formed_bonds() == {bond}
    assert hash(graph.copy(frozen=True)) == original_hash


def test_relabeling_an_isolated_isotope_retains_its_graph_identity():
    graph = MolGraph()
    graph.add_atom(0, "C", isotope=13)
    relabeled = graph.relabel_atoms({0: 10})

    assert relabeled == graph
    assert hash(relabeled.freeze()) == hash(graph.freeze())


@pytest.mark.parametrize(
    "graph_type", [CondensedReactionGraph, StereoCondensedReactionGraph]
)
def test_pickle_restores_frozen_graph_without_legacy_caches(graph_type):
    graph = graph_type()
    for atom, element in enumerate(("C", "H", "F", "Cl", "Br")):
        graph.add_atom(atom, element, isotope=13 if atom == 0 else 0)
        if atom:
            graph.add_formed_bond(0, atom)
    stereo = Tetrahedral((0, 1, 2, 3, 4), 1)
    if isinstance(graph, StereoCondensedReactionGraph):
        graph.set_atom_stereo_change(formed=stereo)
    graph.freeze()
    # Emulate an older pickle with default factories and outdated cached values.
    graph._atom_attrs = defaultdict(dict, graph._atom_attrs)
    graph._bond_attrs = defaultdict(dict, graph._bond_attrs)
    graph._hash_cache = 42
    graph._color_cache = np.zeros(len(graph), dtype=np.int64)

    restored = pickle.loads(pickle.dumps(graph))
    reference = graph.copy(frozen=True)
    assert restored == reference
    assert hash(restored) == hash(reference)
    if isinstance(restored, StereoCondensedReactionGraph):
        assert restored.get_atom_stereo_change(0) == {Change.FORMED: stereo}
    with pytest.raises(KeyError):
        restored.subgraph([99])
    with pytest.raises(KeyError):
        restored.get_bond_attributes(0, 99)
    assert list(restored.atoms) == list(reference.atoms)
    assert restored.bonds == reference.bonds


@pytest.mark.parametrize("legacy", [False, True])
def test_isotope_access_requires_existing_atom(legacy):
    graph = MolGraph()
    graph.add_atom(0, "H", isotope=2)
    if legacy:
        graph._atom_attrs = defaultdict(dict, graph._atom_attrs)

    for isotope in (0, 2):
        with pytest.raises(KeyError):
            graph.set_atom_attribute(99, "isotope", isotope)

    frozen_graph = graph.copy(frozen=True)
    original_hash = hash(frozen_graph)
    with pytest.raises(KeyError):
        frozen_graph.get_atom_isotope(99)

    assert list(graph.atoms) == list(frozen_graph.atoms) == [0]
    assert hash(graph.freeze()) == original_hash


def test_unspecified_isotope_and_validation():
    graph = MolGraph()
    graph.add_atom(0, "C")
    assert graph.get_atom_isotope(0) == 0
    assert "isotope" not in graph.get_atom_attributes(0)

    graph.set_atom_attribute(0, "isotope", 13)
    assert graph.get_atom_isotope(0) == 13
    graph.set_atom_attribute(0, "isotope", 0)
    assert graph.get_atom_isotope(0) == 0
    assert "isotope" not in graph.get_atom_attributes(0)

    for invalid in (-1, None, True, 1.5, "13"):
        with pytest.raises(ValueError):
            graph.set_atom_attribute(0, "isotope", invalid)


def test_initial_isotope_labels():
    graph = MolGraph()
    graph.add_atom(0, "C")
    graph.add_atom(1, "C", isotope=12)
    graph.add_atom(2, "C", isotope=13)
    expected = [6, 6 + 12 * 256, 6 + 13 * 256]
    assert label_hash(graph).tolist() == expected
    assert label_hash(graph, ("isotope", "atom_type")).tolist() == expected
    assert label_hash(graph, ("atom_type",)).tolist() == [6, 6, 6]


def test_isomorphism_requires_exact_isotopes_with_custom_colors():
    a = MolGraph()
    b = MolGraph()
    a.add_atom(0, "H", isotope=1)
    b.add_atom(0, "H", isotope=2)
    labels = (np.zeros(1, dtype=np.int64), np.zeros(1, dtype=np.int64))
    assert not list(vf2pp_all_isomorphisms(a, b, atom_labels=labels))


@pytest.mark.parametrize("custom_labels", [False, True], ids=["default", "custom"])
@pytest.mark.parametrize(
    ("target_isotope", "expected"),
    [pytest.param(0, [], id="missing"), pytest.param(2, [{0: 10}], id="present")],
)
def test_subgraph_matching_requires_query_isotope(
    custom_labels, target_isotope, expected
):
    query = MolGraph()
    query.add_atom(0, "H", isotope=2)
    target = MolGraph()
    target.add_atom(10, "H", isotope=target_isotope)
    target.add_atom(11, "H")
    target.add_bond(10, 11)
    labels = None
    if custom_labels:
        labels = (np.zeros(1, dtype=np.int64), np.zeros(2, dtype=np.int64))

    matches = vf2pp_all_isomorphisms(query, target, atom_labels=labels, subgraph=True)

    assert list(matches) == expected


def test_methane_deuteration_reduces_automorphisms():
    graph = MolGraph()
    graph.add_atom(0, "C")
    for atom in range(1, 5):
        graph.add_atom(atom, "H")
        graph.add_bond(0, atom)
    assert len(list(vf2pp_all_isomorphisms(graph, graph))) == 24
    graph.set_atom_attribute(1, "isotope", 2)
    assert len(list(vf2pp_all_isomorphisms(graph, graph))) == 6


def test_isotopic_tetrahedral_enantiomers():
    graph = StereoMolGraph()
    graph.add_atom(0, "C")
    for atom, element, isotope in (
        (1, "H", 1),
        (2, "H", 2),
        (3, "H", 3),
        (4, "F", 0),
    ):
        graph.add_atom(atom, element, isotope=isotope)
        graph.add_bond(0, atom)
    graph.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), 1))
    assert graph != graph.enantiomer()


@pytest.mark.parametrize("graph_type", [MolGraph, StereoMolGraph])
def test_rdkit_isotope_roundtrip(graph_type):
    rd_mol = Chem.AddHs(Chem.MolFromSmiles("[2H][13CH3]"))
    expected = [(a.GetAtomicNum(), a.GetIsotope()) for a in rd_mol.GetAtoms()]
    graph = graph_type.from_rdmol(rd_mol)
    assert [
        (int(graph.get_atom_type(a)), graph.get_atom_isotope(a)) for a in graph.atoms
    ] == expected

    converted = graph.to_rdmol(generate_bond_orders=False)
    result = [(a.GetAtomicNum(), a.GetIsotope()) for a in converted.GetAtoms()]
    assert result == expected


@pytest.mark.parametrize("generate_bond_orders", [False, True])
def test_rdkit_preserves_isotope_defined_stereochemistry(generate_bond_orders):
    rd_mol = Chem.AddHs(Chem.MolFromSmiles("[C@H]([2H])([3H])F"))
    graph = StereoMolGraph.from_rdmol(rd_mol)
    assert graph != graph.enantiomer()

    converted = graph.to_rdmol(generate_bond_orders=generate_bond_orders)
    assert StereoMolGraph.from_rdmol(converted) == graph


@pytest.mark.parametrize(
    "smiles", ["[1H]/C([2H])=C([2H])/[1H]", "[1H]/C([2H])=C([2H])\\[1H]"]
)
def test_rdkit_smiles_preserves_isotope_defined_double_bond_stereochemistry(smiles):
    rd_mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    graph = StereoMolGraph.from_rdmol(rd_mol)

    assert Chem.MolToSmiles(graph.to_rdmol()) == Chem.MolToSmiles(rd_mol)


@pytest.mark.parametrize("legacy_perception", [False, True])
def test_rdkit_import_distinguishes_isotope_defined_alkenes(legacy_perception):
    previous_perception = Chem.GetUseLegacyStereoPerception()
    Chem.SetUseLegacyStereoPerception(legacy_perception)
    try:
        smiles = ("[12CH3]/C([13CH3])=C(C)/F", "[12CH3]/C([13CH3])=C(C)\\F")
        mols = [Chem.AddHs(Chem.MolFromSmiles(smile)) for smile in smiles]
        graphs = [StereoMolGraph.from_rdmol(mol) for mol in mols]

        assert graphs[0] != graphs[1]
        assert [Chem.MolToSmiles(graph.to_rdmol()) for graph in graphs] == [
            Chem.MolToSmiles(mol) for mol in mols
        ]
    finally:
        Chem.SetUseLegacyStereoPerception(previous_perception)


@pytest.mark.parametrize("graph_type", [MolGraph, StereoMolGraph])
def test_rdkit_export_rejects_isotopes_outside_its_range(graph_type):
    graph = graph_type()
    graph.add_atom(0, "C", isotope=65535)
    converted = graph.to_rdmol(generate_bond_orders=False)
    assert converted.GetAtomWithIdx(0).GetIsotope() == 65535

    graph.set_atom_attribute(0, "isotope", 65536)
    with pytest.raises(ValueError, match="65536.*65535"):
        graph.to_rdmol(generate_bond_orders=False)


@pytest.mark.parametrize(
    "graph_type", [CondensedReactionGraph, StereoCondensedReactionGraph]
)
def test_reaction_graph_isotopes(graph_type):
    base_type = (
        StereoMolGraph if graph_type is StereoCondensedReactionGraph else MolGraph
    )
    reactant = base_type()
    reactant.add_atom(0, "C", isotope=13)
    reactant.add_atom(1, "H", isotope=2)
    product = reactant.copy()
    product.add_bond(0, 1)

    reaction = graph_type.from_graphs(reactant, product, ts_graph=product)
    assert reaction.isotopes == (13, 2)
    assert reaction.reactant(keep_attributes=False).isotopes == (13, 2)
    assert reaction.product(keep_attributes=False).isotopes == (13, 2)


@pytest.mark.parametrize(
    "graph_type", [CondensedReactionGraph, StereoCondensedReactionGraph]
)
def test_reaction_graph_rejects_mismatched_isotopes(graph_type):
    reactant = StereoMolGraph()
    reactant.add_atom(12, "C", isotope=13)
    reactant.add_atom(13, "C", isotope=12)
    mismatched = reactant.relabel_atoms({12: 13, 13: 12})

    with pytest.raises(ValueError, match="Reactant and product.*isotopes"):
        graph_type.from_graphs(reactant, mismatched)
    with pytest.raises(ValueError, match="Transition state.*isotopes"):
        graph_type.from_graphs(reactant, reactant, ts_graph=mismatched)


def test_reaction_graph_hash_treats_stored_zero_as_unspecified_isotope():
    ordinary = CondensedReactionGraph()
    ordinary.add_atom(0, "C")
    explicit_zero = ordinary.copy()
    explicit_zero.atoms_with_attributes[0]["isotope"] = 0

    assert ordinary == explicit_zero
    assert hash(ordinary.freeze()) == hash(explicit_zero.freeze())


@pytest.mark.parametrize(
    "graph_type",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_json_roundtrip_preserves_isotopes_by_atom_id(graph_type):
    graph = graph_type()
    graph.add_atom(8, "C", isotope=13)
    graph.add_atom(3, "H")
    graph.add_atom(5, "H", isotope=2)
    graph.add_bond(8, 3)
    graph.add_bond(8, 5)
    if isinstance(graph, CondensedReactionGraph):
        graph.add_fleeting_bond(3, 5)

    restored = JSONHandler.json_deserialize(JSONHandler.json_serialize(graph))

    isotopes_by_atom = {a: restored.get_atom_isotope(a) for a in restored.atoms}
    assert isotopes_by_atom == {3: 0, 5: 2, 8: 13}
    if isinstance(restored, CondensedReactionGraph):
        assert restored.get_fleeting_bonds() == {frozenset({3, 5})}
        assert not restored.reactant().has_bond(3, 5)
        assert not restored.product().has_bond(3, 5)
    assert restored == graph
    assert hash(restored) == hash(graph.freeze())


@pytest.mark.parametrize(
    ("isotopes", "message"),
    [
        ([[4, 13], [4, 12]], "Duplicate isotope entry for atom 4"),
        ([["4", 13], [4, 12]], "Duplicate isotope entry for atom 4"),
        ([[99, 13]], "reference unknown atoms"),
        ([[4.5, 13]], "Invalid isotope atom ID"),
    ],
)
def test_json_rejects_ambiguous_isotope_entries(isotopes, message):
    payload = {"MolGraph": {"Atoms": [[4, "C"]], "Isotopes": isotopes}}
    with pytest.raises(ValueError, match=message):
        JSONHandler.json_deserialize(json.dumps(payload))


def test_json_accepts_numeric_string_atom_ids_in_isotope_entries():
    payload = {"MolGraph": {"Atoms": [["4", "C"]], "Isotopes": [["4", 13]]}}
    graph = JSONHandler.json_deserialize(json.dumps(payload))
    assert graph.get_atom_isotope(4) == 13


def test_json_retains_fleeting_bond_stereo_and_legacy_topology():
    graph = StereoCondensedReactionGraph()
    graph.add_atom(0, "H", isotope=2)
    graph.add_atom(1, "C", isotope=13)
    graph.add_atom(2, "C")
    graph.add_atom(3, "F")
    graph.add_bond(0, 1)
    graph.add_bond(2, 3)
    graph.add_fleeting_bond(1, 2)
    stereo = PlanarBond((0, None, 1, 2, 3, None), 0)
    graph.set_bond_stereo_change(fleeting=stereo)

    payload = JSONHandler.as_dict(graph)
    assert [1, 2] in payload["StereoCondensedReactionGraph"]["Bonds"]

    restored = JSONHandler.json_deserialize(json.dumps(payload))
    assert restored.get_bond_stereo_change((1, 2)) == {Change.FLEETING: stereo}
    assert restored == graph
