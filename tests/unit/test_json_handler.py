import json
from pathlib import Path

import pytest

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.algorithms.canon import canon_atom_num
from stereomolgraph.coords import Geometry
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import RigidBond33, PlanarBond, Tetrahedral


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


def test_legacy_signed_stereo_and_lone_pair_roundtrip():
    legacy = """{"StereoMolGraph": {
        "Atoms": [[7, "F"], [2, "N"], [-1, "Cl"], [5, "Br"]],
        "Bonds": [[7, 2], [2, 5], [2, -1]],
        "Atom Stereo": {"2": {"Tetrahedral": [[2, 7, -1, 5, null], -1]}}
    }}"""
    graph = JSONHandler.json_deserialize(legacy)
    original = graph.get_atom_stereo(2)
    assert original.atoms == (2, 7, -1, 5, None)
    assert original.parity == -1
    serialized = JSONHandler.json_serialize(graph)
    equivalent = graph.copy()
    equivalent.set_atom_stereo(Tetrahedral((2, -1, 7, 5, None), 1))
    assert JSONHandler.json_serialize(equivalent) == serialized
    equivalent.set_atom_stereo(Tetrahedral((2, -1, 7, 5, None), -1))
    assert JSONHandler.json_serialize(equivalent) != serialized
    restored = JSONHandler.json_deserialize(serialized)
    assert restored.get_atom_stereo(2) == original
    assert JSONHandler.json_serialize(restored) == serialized
    assert original.atoms == (2, 7, -1, 5, None)
    assert original.parity == -1


def test_numeric_site_order_and_stereo_change_order():
    graph = StereoCondensedReactionGraph()
    for start in (10, 2):
        for atom in reversed(range(start, start + 7)):
            graph.add_atom(atom, "C")
        a, b, c, d, e, f, g = range(start, start + 7)
        for i, j in ((a, b), (a, c), (a, d), (d, e), (e, f), (f, g)):
            graph.add_bond(j, i)
        center = Tetrahedral((a, b, c, d, None), -1)
        bond = PlanarBond((d, None, e, f, g, None), None)
        graph.set_atom_stereo(center)
        graph.set_bond_stereo(bond)
        graph.set_atom_stereo_change(
            broken=center, fleeting=center, formed=center.invert()
        )
        graph.set_bond_stereo_change(broken=bond, fleeting=bond, formed=bond)

    serialized = JSONHandler.json_serialize(graph)
    data = json.loads(serialized)["StereoCondensedReactionGraph"]
    assert data["Atoms"] == sorted(data["Atoms"])
    assert data["Bonds"] == sorted(sorted(bond) for bond in graph.bonds)
    assert list(data["Changes"]) == ["BROKEN", "FLEETING", "FORMED"]
    for section in (data, *data["Changes"].values()):
        assert [atom for atom, _ in section["Atom Stereo"]] == [2, 10]
        assert [bond for bond, _ in section["Bond Stereo"]] == [[6, 7], [14, 15]]
    assert data["Bond Stereo"][0][1]["PlanarBond"][1] is None
    restored = JSONHandler.json_deserialize(serialized)
    assert restored.bond_stereo == graph.bond_stereo
    assert restored.atom_stereo_changes == graph.atom_stereo_changes
    assert restored.bond_stereo_changes == graph.bond_stereo_changes
    assert JSONHandler.json_serialize(restored) == serialized


def test_changed_bonds_are_sorted_within_each_stage_and_written_once():
    graph = CondensedReactionGraph()
    for atom in (10, 4, 3, 2):
        graph.add_atom(atom, "C")
    graph.add_bond(4, 2)
    graph.add_fleeting_bond(10, 3)
    graph.add_fleeting_bond(10, 2)
    graph.add_formed_bond(4, 3)
    graph.add_broken_bond(10, 4)

    serialized = JSONHandler.json_serialize(graph)
    data = json.loads(serialized)["CondensedReactionGraph"]
    assert list(data) == ["Atoms", "Bonds", "Changes"]
    assert data["Bonds"] == [[2, 4]]
    assert data["Changes"] == {
        "BROKEN": {"Bonds": [[4, 10]]},
        "FLEETING": {"Bonds": [[2, 10], [3, 10]]},
        "FORMED": {"Bonds": [[3, 4]]},
    }
    restored = JSONHandler.json_deserialize(serialized)
    assert restored.bonds_with_attributes == graph.bonds_with_attributes
    assert JSONHandler.json_serialize(restored) == serialized


@pytest.mark.parametrize("explicit_fleeting", [False, True])
def test_legacy_reaction_converts_to_stage_sections(explicit_fleeting):
    legacy = {
        "Atoms": [[i, "C"] for i in range(1, 7)],
        "Bonds": [[1, 2], [2, 3], [3, 4]],
        "Broken Bonds": [[1, 5]],
        "Formed Bonds": [[1, 6]],
        "Atom Stereo Changes": {
            "1": {
                "FORMED": {"Tetrahedral": [[1, 2, 4, 6, None], 1]},
                "BROKEN": {"Tetrahedral": [[1, 2, 4, 5, None], -1]},
            }
        },
        "Bond Stereo Changes": {
            "[2, 3]": {"FLEETING": {"PlanarBond": [[1, None, 2, 3, 4, None], 0]}}
        },
    }
    if explicit_fleeting:
        legacy["Fleeting Bonds"] = [[2, 3]]
    graph = JSONHandler.json_deserialize(
        json.dumps({"StereoCondensedReactionGraph": legacy}), freeze=False
    )
    serialized = JSONHandler.json_serialize(graph)
    data = json.loads(serialized)["StereoCondensedReactionGraph"]
    assert list(data) == ["Atoms", "Bonds", "Changes"]
    broken, fleeting, formed = data["Changes"].values()
    assert broken["Bonds"] == [[1, 5]]
    assert formed["Bonds"] == [[1, 6]]
    for stage in (broken, formed):
        assert [atom for atom, _ in stage["Atom Stereo"]] == [1]
    assert fleeting["Bond Stereo"] == [
        [[2, 3], legacy["Bond Stereo Changes"]["[2, 3]"]["FLEETING"]]
    ]
    if explicit_fleeting:
        assert fleeting["Bonds"] == [[2, 3]]
        assert [2, 3] not in data["Bonds"]
    else:
        assert "Bonds" not in fleeting
        assert [2, 3] in data["Bonds"]

    restored = JSONHandler.json_deserialize(serialized)
    assert restored.bonds_with_attributes == graph.bonds_with_attributes
    assert restored.atom_stereo_changes == graph.atom_stereo_changes
    assert restored.bond_stereo_changes == graph.bond_stereo_changes
    assert JSONHandler.json_serialize(restored) == serialized


def test_reaction_stage_stereo_groups_by_bond_endpoints():
    graph = StereoCondensedReactionGraph()
    for atom in range(4):
        graph.add_atom(atom, "C")
    graph.add_bond(1, 2)
    stereo = PlanarBond((0, None, 1, 2, 3, None), 0)
    graph.set_bond_stereo_change(broken=stereo, formed=stereo)
    payload = JSONHandler.as_dict(graph)
    stages = payload["StereoCondensedReactionGraph"]["Changes"]
    # Legacy stage keys could use different spacing for the same bond.
    for stage, key in zip(stages.values(), ("[1, 2]", "[1,2]")):
        stage["Bond Stereo"] = {key: stage["Bond Stereo"][0][1]}
    restored = JSONHandler.json_deserialize(json.dumps(payload))
    assert restored.get_bond_stereo_change((1, 2)) == {
        Change.BROKEN: stereo,
        Change.FORMED: stereo,
    }


def test_canonical_json_after_relabeling_isolated_atom():
    graph = MolGraph()
    graph.add_atom(3, "S")
    graph = graph.relabel_atoms({3: 8})
    numbered = graph.relabel_atoms(dict(canon_atom_num(graph)))
    assert JSONHandler.as_dict(numbered) == {
        "MolGraph": {"Atoms": [(1, "S")], "Bonds": []}
    }


def test_json_roundtrip_molgraph(sample_molgraph: MolGraph) -> None:
    sample_molgraph.set_atom_attribute(0, "isotope", 13)
    sample_molgraph.set_atom_attribute(0, "charge", -1)
    sample_molgraph.set_bond_attribute(0, 1, "bond_order", 1)

    serialized = JSONHandler.json_serialize(sample_molgraph)
    payload = json.loads(serialized)["MolGraph"]
    assert payload["Atoms"][:2] == [[0, "C", 13], [1, "H"]]
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, MolGraph)
    assert deserialized == sample_molgraph
    assert deserialized.atoms_with_attributes == sample_molgraph.atoms_with_attributes
    assert deserialized.bonds_with_attributes == sample_molgraph.bonds_with_attributes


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
    payload = json.loads(serialized)["StereoMolGraph"]
    assert [bond for bond, _ in payload["Bond Stereo"]] == [[4, 5]]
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


@pytest.mark.parametrize("parity", [0, None])
def test_read_nonrotatable_bond_from_021(parity):
    data = {
        "Atoms": [[i, "C"] for i in range(8)],
        "Bonds": [[0, 3], [1, 3], [2, 3], [3, 4], [4, 5], [4, 6], [4, 7]],
        "Bond Stereo": {"[3, 4]": {"NonRotatableBond": [list(range(8)), parity]}},
    }
    graph = JSONHandler.json_deserialize(json.dumps({"StereoMolGraph": data}))
    expected = RigidBond33(tuple(range(8)), parity)
    assert graph.bond_stereo[frozenset((3, 4))] == expected
    assert "RigidBond33" in JSONHandler.json_serialize(graph)


def test_json_roundtrip_condensed_reaction_graph(
    sample_crg: CondensedReactionGraph,
) -> None:
    sample_crg.add_fleeting_bond(0, 3)
    serialized = JSONHandler.json_serialize(sample_crg)
    payload = json.loads(serialized)["CondensedReactionGraph"]
    assert payload["Changes"]["FLEETING"]["Bonds"] == [[0, 3]]
    assert [0, 3] not in payload["Bonds"]
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, CondensedReactionGraph)
    assert deserialized == sample_crg
    assert deserialized.get_formed_bonds() == sample_crg.get_formed_bonds()
    assert deserialized.get_broken_bonds() == sample_crg.get_broken_bonds()


def test_json_roundtrip_stereo_condensed_reaction_graph(
    sample_scrg: StereoCondensedReactionGraph,
) -> None:
    serialized = JSONHandler.json_serialize(sample_scrg)
    payload = json.loads(serialized)["StereoCondensedReactionGraph"]
    assert [atom for atom, _ in payload["Atom Stereo"]] == [7]
    stages = payload["Changes"].values()
    assert {a for stage in stages for a, _ in stage.get("Atom Stereo", [])} == {1, 3}
    assert {
        tuple(b) for stage in stages for b, _ in stage.get("Bond Stereo", [])
    } == {(1, 3)}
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

    payload["Atom Stereo"] = dict(payload["Atom Stereo"])
    for stage in stages:
        if "Atom Stereo" in stage:
            stage["Atom Stereo"] = dict(stage["Atom Stereo"])
    legacy = json.dumps({"StereoCondensedReactionGraph": payload})
    restored = JSONHandler.json_deserialize(legacy)
    assert JSONHandler.json_serialize(restored) == serialized


def test_json_roundtrip_from_dict(sample_molgraph: MolGraph) -> None:
    as_dict = JSONHandler.as_dict(sample_molgraph)
    serialized = json.dumps(as_dict)
    deserialized = JSONHandler.json_deserialize(serialized)

    assert isinstance(deserialized, MolGraph)
    assert deserialized == sample_molgraph
