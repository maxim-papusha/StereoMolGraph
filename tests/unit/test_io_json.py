"""Versioned JSON and migration from the experimental format."""

from io import StringIO

import pytest

from stereomolgraph import StereoMolGraph
from stereomolgraph.algorithms.canon import canon_atom_num
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.io import json
from stereomolgraph.stereodescriptors import Allene


def test_migrate_allene_with_isotope():
    payload = """{"StereoMolGraph": {
        "Atoms": [[0,"C"],[1,"C"],[2,"C"],[3,"H"],[4,"H"],[5,"Br"],[6,"F"]],
        "Isotopes": [[4,2]],
        "Bonds": [[0,1],[0,2],[1,3],[1,4],[2,5],[2,6]],
        "Atom Stereo": {"0": {"Allene": [[0,1,2,3,4,5,6],-1]}}
    }}"""
    with pytest.raises(ValueError, match="experimental.JSONHandler"):
        json.loads(payload)
    with pytest.warns(DeprecationWarning, match="stereomolgraph.io.json"):
        graph = JSONHandler.json_deserialize(payload, freeze=False)
    assert isinstance(graph, StereoMolGraph)
    assert not graph.frozen
    assert graph.get_atom_isotope(4) == 2
    assert graph.get_atom_stereo(0) == Allene(tuple(range(7)), -1)

    numbered = graph.relabel_atoms(dict(canon_atom_num(graph)))
    stream = StringIO()
    json.dump(numbered, stream)
    assert stream.getvalue() == json.dumps(numbered)
    restored = json.loads(stream.getvalue())
    assert restored.frozen
    assert restored == graph
    stream.seek(0)
    assert not json.load(stream, freeze=False).frozen


def test_experimental_writers_warn():
    graph = StereoMolGraph()
    with pytest.warns(DeprecationWarning, match="stereomolgraph.io.json.dumps"):
        JSONHandler.as_dict(graph)
    with pytest.warns(DeprecationWarning, match="stereomolgraph.io.json.dumps"):
        JSONHandler.json_serialize(graph)


def test_unsupported_version():
    with pytest.raises(ValueError, match="Unsupported graph JSON version"):
        json.loads('{"version": 2}')
