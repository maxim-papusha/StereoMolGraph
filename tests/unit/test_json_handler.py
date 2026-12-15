import json
from pathlib import Path

import pytest

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.coords import Geometry
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import PlanarBond, RigidBond33, Tetrahedral


def _build_sample_molgraph() -> MolGraph:
    mol = MolGraph()
    for idx, atom_type in enumerate("CHHHCHCHH"):
        mol.add_atom(idx, atom_type)
    for a1, a2 in (
        (0, 1),
        (0, 2),
        (0, 3),
        (0, 4),
        (4, 5),
        (4, 6),
        (5, 7),
        (5, 8),
    ):
        mol.add_bond(a1, a2)
    return mol


def _build_sample_crg() -> CondensedReactionGraph:
    crg = CondensedReactionGraph()
    for idx, atom_type in enumerate("HNOH"):
        crg.add_atom(idx, atom_type)
    crg.add_bond(0, 1, reaction=Change.FORMED)
    crg.add_bond(1, 2)
    crg.add_bond(2, 3, reaction=Change.BROKEN)
    crg.add_bond(1, 3)
    return crg


@pytest.fixture
def sample_molgraph() -> MolGraph:
    return _build_sample_molgraph()


@pytest.fixture
def sample_stereo_molgraph(sample_molgraph: MolGraph) -> StereoMolGraph:
    smg = StereoMolGraph(sample_molgraph)
    smg.set_atom_stereo(Tetrahedral((0, 1, 2, 3, 4), -1))
    return smg


@pytest.fixture
def sample_crg() -> CondensedReactionGraph:
    return _build_sample_crg()


@pytest.fixture
def sample_scrg(data_path: Path) -> StereoCondensedReactionGraph:
    reactant = Geometry.from_xyz_file(
        data_path / "methylamine_phosgenation_trans_r.xyz"
    )
    product = Geometry.from_xyz_file(data_path / "methylamine_phosgenation_trans_p.xyz")
    transition_state = Geometry.from_xyz_file(
        data_path / "methylamine_phosgenation_trans_ts.xyz"
    )
    return StereoCondensedReactionGraph.from_geometries(
        reactant,
        product,
        transition_state,
    )


def test_json_roundtrip_molgraph(sample_molgraph: MolGraph) -> None:
    serialized = JSONHandler.json_serialize(sample_molgraph)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, MolGraph)
    assert deserialized == sample_molgraph


def test_json_roundtrip_stereo_molgraph(
    sample_stereo_molgraph: StereoMolGraph,
) -> None:
    serialized = JSONHandler.json_serialize(sample_stereo_molgraph)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, StereoMolGraph)
    assert deserialized == sample_stereo_molgraph


def test_json_roundtrip_planar_bond_with_null_atoms(
    sample_molgraph: MolGraph,
) -> None:
    smg = StereoMolGraph(sample_molgraph)
    smg.set_bond_stereo(PlanarBond((0, None, 4, 5, 7, None), 0))

    serialized = JSONHandler.json_serialize(smg)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, StereoMolGraph)
    assert deserialized == smg


def test_json_roundtrip_rigid_bond33() -> None:
    smg = StereoMolGraph()
    for atom in range(8):
        smg.add_atom(atom, "C")

    for a1, a2 in (
        (0, 3),
        (1, 3),
        (2, 3),
        (3, 4),
        (4, 5),
        (4, 6),
        (4, 7),
    ):
        smg.add_bond(a1, a2)

    smg.set_bond_stereo(RigidBond33((0, 1, 2, 3, 4, 5, 6, 7), 0))

    serialized = JSONHandler.json_serialize(smg)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, StereoMolGraph)
    assert deserialized == smg


def test_json_roundtrip_condensed_reaction_graph(
    sample_crg: CondensedReactionGraph,
) -> None:
    serialized = JSONHandler.json_serialize(sample_crg)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, CondensedReactionGraph)
    assert deserialized == sample_crg
    assert deserialized.get_formed_bonds() == sample_crg.get_formed_bonds()
    assert deserialized.get_broken_bonds() == sample_crg.get_broken_bonds()


def test_json_roundtrip_stereo_condensed_reaction_graph(
    sample_scrg: StereoCondensedReactionGraph,
) -> None:
    serialized = JSONHandler.json_serialize(sample_scrg)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, StereoCondensedReactionGraph)
    assert deserialized == sample_scrg

    assert deserialized.reactant() == sample_scrg.reactant()
    assert deserialized.product() == sample_scrg.product()

    for atom in sample_scrg.atom_stereo_changes:
        assert (
            deserialized.atom_stereo_changes[atom].keys()
            == sample_scrg.atom_stereo_changes[atom].keys()
        )

    for bond in sample_scrg.bond_stereo_changes:
        assert (
            deserialized.bond_stereo_changes[bond].keys()
            == sample_scrg.bond_stereo_changes[bond].keys()
        )


def test_json_roundtrip_from_dict(sample_molgraph: MolGraph) -> None:
    as_dict = JSONHandler.as_dict(sample_molgraph)
    serialized = json.dumps(as_dict)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, MolGraph)
    assert deserialized == sample_molgraph


@pytest.mark.parametrize(
    "graph_type",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_json_roundtrip_atom_and_bond_attributes(graph_type: type[MolGraph]) -> None:
    graph = graph_type()
    graph.add_atom(8, "C", isotope=13, charge=-1)
    graph.set_atom_attribute(
        8, "metadata", {"labels": ["carbon", None], "active": True}
    )
    graph.set_atom_attribute(8, "atom", "sample")
    graph.add_atom(3, "H")
    graph.add_atom(5, "H", isotope=2)
    graph.add_atom(0, "F")
    graph.add_bond(8, 3, bond_order=1)
    graph.set_bond_attribute(8, 3, "atom1", 8)
    graph.add_bond(8, 5)
    if isinstance(graph, CondensedReactionGraph):
        graph.add_formed_bond(3, 0, evidence=["formed"])
        graph.add_broken_bond(5, 0, evidence=["broken"])
        graph.add_fleeting_bond(3, 5, evidence=["fleeting"])
    else:
        graph.set_bond_attribute(8, 3, "reaction", "custom")

    serialized = JSONHandler.json_serialize(graph.freeze())
    restored = JSONHandler.json_deserialize(serialized)

    assert type(restored) is graph_type
    assert restored.atoms_with_attributes == graph.atoms_with_attributes
    assert restored.bonds_with_attributes == graph.bonds_with_attributes
    assert restored == graph
    assert hash(restored) == hash(graph)


@pytest.mark.parametrize(
    ("isotopes", "message"),
    [
        ([["4", 13], [4, 12]], "Duplicate isotope entry for atom 4"),
        ([[99, 13]], "reference unknown atoms"),
        ([[4.5, 13]], "Invalid atom ID"),
    ],
)
def test_json_rejects_ambiguous_legacy_isotope_entries(isotopes, message) -> None:
    payload = {"MolGraph": {"Atoms": [[4, "C"]], "Isotopes": isotopes}}
    with pytest.raises(ValueError, match=message):
        JSONHandler.json_deserialize(json.dumps(payload))


def test_json_accepts_numeric_string_atom_ids_in_legacy_isotope_entries() -> None:
    payload = {"MolGraph": {"Atoms": [["4", "C"]], "Isotopes": [["4", 13]]}}
    graph = JSONHandler.json_deserialize(json.dumps(payload))
    assert graph.get_atom_isotope(4) == 13


def test_json_retains_fleeting_bond_stereo_and_legacy_topology() -> None:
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
