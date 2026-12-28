"""Versioned JSON and migration from the experimental format."""

import json as stdjson
from io import StringIO

import pytest

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.algorithms.canon import canon_atom_num
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.graphs.crg import Change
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


@pytest.mark.parametrize(
    "graph_cls",
    [MolGraph, StereoMolGraph, CondensedReactionGraph, StereoCondensedReactionGraph],
)
def test_stdlib_graph_codecs(graph_cls):
    graph = graph_cls()
    graph.add_atom(7, "C", isotope=13)
    graph.add_atom(3, "H")
    if isinstance(graph, CondensedReactionGraph):
        graph.add_bond(7, 3, reaction=Change.FORMED)
    else:
        graph.add_bond(7, 3)

    payload = json.dumps(graph)
    assert json.JSONEncoder().encode(graph) == payload
    assert stdjson.dumps(graph, cls=json.JSONEncoder) == payload
    decoder = json.JSONDecoder()
    restored = decoder.decode(payload)
    assert type(restored) is graph_cls
    assert restored.frozen
    assert json.dumps(restored) == payload
    result, end = decoder.raw_decode(payload + " next")
    assert result == graph
    assert end == len(payload)
    with pytest.raises(stdjson.JSONDecodeError):
        decoder.decode(payload + " next")


def test_stdlib_nested_graphs():
    metadata = {"version": 2, "type": "sample", "data": {"weight": 1.5}}
    record = {"graphs": [StereoMolGraph(), MolGraph()], "metadata": metadata}
    stream = StringIO()
    stdjson.dump(record, stream, cls=json.JSONEncoder, indent=2)
    assert "\n" in stream.getvalue()
    stream.seek(0)
    restored = stdjson.load(stream, cls=json.JSONDecoder, freeze=False)
    assert restored["metadata"] == metadata
    first, second = restored["graphs"]
    assert type(first) is StereoMolGraph and type(second) is MolGraph
    assert not first.frozen and not second.frozen


def test_stdlib_json_options():
    payload = stdjson.dumps([MolGraph(), {"value": 1.5}], cls=json.JSONEncoder)
    graph, value = stdjson.loads(
        payload,
        cls=json.JSONDecoder,
        parse_float=str,
        object_hook=lambda obj: obj.get("value", obj),
    )
    assert isinstance(graph, MolGraph)
    assert value == "1.5"
    with pytest.raises(TypeError):
        stdjson.dumps(object(), cls=json.JSONEncoder)
    with pytest.raises(ValueError, match="Unsupported graph JSON version"):
        stdjson.loads(
            '{"version": 2, "type": "MolGraph", "data": {"Atoms": []}}',
            cls=json.JSONDecoder,
        )
