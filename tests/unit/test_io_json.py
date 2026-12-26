"""Exercise the public API together with the original experimental import."""

from io import StringIO

from stereomolgraph import StereoMolGraph
from stereomolgraph.algorithms.canon import canon_atom_num
from stereomolgraph.experimental import JSONHandler
from stereomolgraph.io import json
from stereomolgraph.stereodescriptors import Allene


def test_legacy_allene_with_isotope():
    payload = """{"StereoMolGraph": {
        "Atoms": [[0,"C"],[1,"C"],[2,"C"],[3,"H"],[4,"H"],[5,"Br"],[6,"F"]],
        "Isotopes": [[4,2]],
        "Bonds": [[0,1],[0,2],[1,3],[1,4],[2,5],[2,6]],
        "Atom Stereo": {"0": {"Allene": [[0,1,2,3,4,5,6],-1]}}
    }}"""
    graph = json.load(StringIO(payload), freeze=False)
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
    assert json.JSONHandler is JSONHandler
    assert JSONHandler.json_deserialize(stream.getvalue()) == graph
