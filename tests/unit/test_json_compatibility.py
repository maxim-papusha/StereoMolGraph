"""Old files must remain readable even when the current writer changes."""

import json

import pytest

from stereomolgraph import StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import PlanarBond, RigidBond33, Tetrahedral


@pytest.mark.parametrize("freeze", [True, False])
@pytest.mark.parametrize("key", ["[2, 3]", "[3,2]"])
def test_legacy_reaction_stereo(key, freeze):
    # The released writer used JSON-encoded bond endpoints as object keys.
    center = {"Tetrahedral": [[1, -1, 2, 4, None], -1]}
    planar = {"PlanarBond": [[1, None, 2, 3, 4, None], None]}
    data = {
        "Atoms": [[i, "C"] for i in (-1, 1, 2, 3, 4, 5, 6)],
        "Bonds": [[-1, 1], [1, 2], [2, 3], [3, 4], [1, 4]],
        "Broken Bonds": [[4, 5]],
        "Formed Bonds": [[4, 6]],
        "Atom Stereo": {"1": center},
        "Bond Stereo": {key: planar},
        "Atom Stereo Changes": {"1": {"BROKEN": center}},
        "Bond Stereo Changes": {key: {stage.name: planar for stage in Change}},
    }
    encoded = json.dumps({"StereoCondensedReactionGraph": data})
    graph = JSONHandler.json_deserialize(encoded, freeze=freeze)
    assert graph.frozen is freeze
    bond = frozenset((2, 3))
    for restored in (graph, _roundtrip(graph)):
        assert isinstance(restored, StereoCondensedReactionGraph)
        assert restored.get_broken_bonds() == {frozenset((4, 5))}
        assert restored.get_formed_bonds() == {frozenset((4, 6))}
        assert restored.atom_stereo[1] == Tetrahedral((1, -1, 2, 4, None), -1)
        assert restored.atom_stereo_changes[1] == {
            Change.BROKEN: restored.atom_stereo[1]
        }
        assert restored.bond_stereo[bond] == PlanarBond((1, None, 2, 3, 4, None), None)
        assert restored.bond_stereo_changes[bond] == {
            stage: restored.bond_stereo[bond] for stage in Change
        }


def _roundtrip(graph):
    return JSONHandler.json_deserialize(JSONHandler.json_serialize(graph))


@pytest.mark.parametrize("parity", [0, None])
def test_pre_022_nonrotatable_bond(parity):
    data = {
        "Atoms": [[i, "C"] for i in range(8)],
        "Bonds": [[0, 3], [1, 3], [2, 3], [3, 4], [4, 5], [4, 6], [4, 7]],
        "Bond Stereo": {"[3, 4]": {"NonRotatableBond": [list(range(8)), parity]}},
    }
    graph = JSONHandler.json_deserialize(json.dumps({"StereoMolGraph": data}))
    assert isinstance(graph, StereoMolGraph)
    assert "RigidBond33" in JSONHandler.json_serialize(graph)
    expected = RigidBond33(tuple(range(8)), parity)
    for result in (graph, _roundtrip(graph)):
        assert result.bond_stereo[frozenset((3, 4))] == expected


@pytest.mark.parametrize("section", ["Bond Stereo", "Bond Stereo Changes"])
@pytest.mark.parametrize("site", ["[1, 2]", "[2, 3, 2]", "2"])
def test_invalid_legacy_site_is_not_silently_discarded(section, site):
    descriptor = {"PlanarBond": [[1, None, 2, 3, 4, None], 0]}
    entry = {"BROKEN": descriptor} if section.endswith("Changes") else descriptor
    data = {
        "Atoms": [[i, "C"] for i in range(1, 5)],
        "Bonds": [[1, 2], [2, 3], [3, 4]],
        section: {site: entry},
    }
    with pytest.raises(ValueError, match="bond"):
        JSONHandler.json_deserialize(json.dumps({"StereoCondensedReactionGraph": data}))


@pytest.mark.parametrize("layout", ["atoms", "attributes", "isotopes"])
def test_isotopes_and_user_attributes(layout):
    data = {
        "Atoms": [[1, "C"], [2, "O"]],
        "Bonds": [[1, 2]],
        "Atom Attributes": [[1, {"charge": 1}]],
        "Bond Attributes": [[[1, 2], {"bond_order": 2}]],
    }
    if layout == "atoms":
        data["Atoms"][0].append(13)
    elif layout == "attributes":
        data["Atom Attributes"][0][1]["isotope"] = 13
    else:
        data["Isotopes"] = [[1, 13]]
    graph = JSONHandler.json_deserialize(json.dumps({"MolGraph": data}))
    for restored in (graph, _roundtrip(graph)):
        assert restored.get_atom_attributes(1)["isotope"] == 13
        assert restored.get_atom_attributes(1)["charge"] == 1
        assert restored.get_bond_attributes(1, 2)["bond_order"] == 2


def test_conflicting_isotope_sources():
    data = {"Atoms": [[1, "C", 13]], "Isotopes": [[1, 12]]}
    with pytest.raises(ValueError, match="isotope"):
        JSONHandler.json_deserialize(json.dumps({"MolGraph": data}))


def test_staged_changes_remain_grouped_at_each_site():
    planar = {"PlanarBond": [[1, None, 2, 3, 4, None], 0]}
    data = {
        "Atoms": [[i, "C"] for i in range(1, 7)],
        "Bonds": [[1, 2], [2, 3], [3, 4]],
        "Changes": {
            "BROKEN": {"Bonds": [[1, 5]], "Bond Stereo": {"[2,3]": planar}},
            "FLEETING": {"Bonds": [[5, 6]]},
            "FORMED": {"Bonds": [[4, 6]], "Bond Stereo": [[[3, 2], planar]]},
        },
    }
    graph = JSONHandler.json_deserialize(
        json.dumps({"StereoCondensedReactionGraph": data})
    )
    for restored in (graph, _roundtrip(graph)):
        assert restored.get_broken_bonds() == {frozenset((1, 5))}
        assert restored.get_fleeting_bonds() == {frozenset((5, 6))}
        assert restored.get_formed_bonds() == {frozenset((4, 6))}
        assert set(restored.bond_stereo_changes[frozenset((2, 3))]) == {
            Change.BROKEN,
            Change.FORMED,
        }
