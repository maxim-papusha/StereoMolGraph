"""Serialize molecular and reaction graphs with their atom IDs and stereochemistry."""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Callable, Mapping
from typing import Any, TextIO

from stereomolgraph import (
    AtomId,
    Bond,
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.periodic_table import SYMBOLS
from stereomolgraph.stereodescriptors import (
    Allene,
    AtropBond,
    Octahedral,
    PlanarBond,
    RigidBond12,
    RigidBond13,
    RigidBond23,
    RigidBond33,
    SquarePlanar,
    Stereo,
    Tetrahedral,
    TrigonalBipyramidal,
)

__all__ = ["JSONDecoder", "JSONEncoder", "dump", "dumps", "load", "loads"]

_STAGES = (Change.BROKEN, Change.FLEETING, Change.FORMED)

_GRAPH_CLASSES: dict[str, type[MolGraph]] = {
    "MolGraph": MolGraph,
    "StereoMolGraph": StereoMolGraph,
    "CondensedReactionGraph": CondensedReactionGraph,
    "StereoCondensedReactionGraph": StereoCondensedReactionGraph,
}

_STEREO_CLASSES: dict[str, type] = {
    "Tetrahedral": Tetrahedral,
    "Allene": Allene,
    "TrigonalBipyramidal": TrigonalBipyramidal,
    "Octahedral": Octahedral,
    "SquarePlanar": SquarePlanar,
    "PlanarBond": PlanarBond,
    "AtropBond": AtropBond,
    "RigidBond12": RigidBond12,
    "RigidBond13": RigidBond13,
    "RigidBond23": RigidBond23,
    "RigidBond33": RigidBond33,
}


def _stereo_payload(stereo: Stereo) -> dict[str, Any]:
    """Normalize equivalent ligand orders while preserving configuration."""
    form = stereo.canonical_form()
    # Undefined parity sorts after defined values internally but stays null in JSON.
    parity = None if stereo.parity is None else form[0]
    return {type(stereo).__name__: (form[1:], parity)}


def _stereo_sections(
    atoms: Mapping[AtomId, Stereo], bonds: Mapping[Bond, Stereo]
) -> dict[str, Any]:
    """Use the same numeric site order in the graph and each reaction stage."""
    sections: dict[str, Any] = {}
    if atoms:
        sections["Atom Stereo"] = [
            (atom, _stereo_payload(atoms[atom])) for atom in sorted(atoms)
        ]
    if bonds:
        sections["Bond Stereo"] = [
            (sorted(bond), _stereo_payload(bonds[bond]))
            for bond in sorted(bonds, key=sorted)
        ]
    return sections


def _stage_stereo(
    graph: StereoCondensedReactionGraph, change: Change
) -> dict[str, Any]:
    atoms = {
        site: stereo
        for site, records in graph.atom_stereo_changes.items()
        if (stereo := records.get(change)) is not None
    }
    bonds = {
        site: stereo
        for site, records in graph.bond_stereo_changes.items()
        if (stereo := records.get(change)) is not None
    }
    return _stereo_sections(atoms, bonds)


def _stereo_entries(records: Any, section: str):
    for site, value in records:
        if section == "Bond Stereo":
            if not (
                isinstance(site, list)
                and len(site) == 2
                and all(type(i) is int for i in site)
                and site[0] != site[1]
            ):
                raise ValueError(f"Invalid stereo bond {site}")
        elif type(site) is not int:
            raise ValueError(f"Invalid stereo atom {site}")
        yield site, value


def _encode(graph: MolGraph) -> dict[str, Any]:
    """Order atoms, bonds and stereo sites numerically, preserving atom IDs."""
    data: dict[str, Any] = {"Atoms": [], "Bonds": []}
    for atom in sorted(graph.atoms):
        attrs = dict(graph.get_atom_attributes(atom))
        symbol = SYMBOLS[attrs.pop("atom_type")]
        mass = attrs.pop("isotope", 0)
        data["Atoms"].append((atom, symbol, mass) if mass else (atom, symbol))
        if attrs:
            data.setdefault("Atom Attributes", []).append((atom, attrs))

    bonds: dict[Change | None, list[list[int]]] = defaultdict(list)
    reaction = isinstance(graph, CondensedReactionGraph)
    for bond in sorted(sorted(bond) for bond in graph.bonds):
        attrs = dict(graph.get_bond_attributes(*bond))
        change = attrs.pop("reaction", None) if reaction else None
        bonds[change].append(bond)
        if attrs:
            data.setdefault("Bond Attributes", []).append((bond, attrs))

    data["Bonds"] = bonds[None]
    if isinstance(graph, StereoMolGraph):
        data.update(_stereo_sections(graph.atom_stereo, graph.bond_stereo))

    if reaction:
        stages = {}
        for change in _STAGES:
            stage: dict[str, Any] = {}
            if bonds[change]:
                stage["Bonds"] = bonds[change]
            if isinstance(graph, StereoCondensedReactionGraph):
                stage.update(_stage_stereo(graph, change))
            if stage:
                stages[change.name] = stage
        if stages:
            data["Changes"] = stages

    return data


def _stereo_from_payload(payload: Any, site: int | list[int]):
    if not payload:
        return None
    class_name, (atoms, parity) = next(iter(payload.items()))
    stereo_cls = _STEREO_CLASSES[class_name]
    stereo_atoms = tuple(None if atom is None else int(atom) for atom in atoms)
    stereo = stereo_cls(stereo_atoms, parity)
    if isinstance(site, list):
        if stereo.bond != frozenset(site):
            raise ValueError(f"Stereo descriptor does not match bond {site}")
    elif stereo.central_atom != site:
        raise ValueError(f"Stereo descriptor does not match atom {site}")
    return stereo


def _decode(graph_type: str, data: dict[str, Any], freeze: bool) -> MolGraph:
    graph = _GRAPH_CLASSES[graph_type]()

    for atom, symbol, *mass in data["Atoms"]:
        graph.add_atom(int(atom), symbol, *mass)
    for atom, attrs in data.get("Atom Attributes", []):
        for name, value in attrs.items():
            if name in ("atom_type", "isotope"):
                raise ValueError("Atom types and isotopes belong in the Atoms section")
            graph.set_atom_attribute(int(atom), name, value)

    for bond_entry in data.get("Bonds", []):
        graph.add_bond(*map(int, bond_entry))

    stages = data.get("Changes", {})
    if isinstance(graph, CondensedReactionGraph):
        for name, stage in stages.items():
            change = Change[name]
            for bond in stage.get("Bonds", []):
                graph.add_bond(*map(int, bond), reaction=change)

    for (atom1, atom2), attrs in data.get("Bond Attributes", []):
        for name, value in attrs.items():
            graph.set_bond_attribute(int(atom1), int(atom2), name, value)

    if isinstance(graph, StereoMolGraph):
        for section, setter in (
            ("Atom Stereo", graph.set_atom_stereo),
            ("Bond Stereo", graph.set_bond_stereo),
        ):
            for site, entry in _stereo_entries(data.get(section, []), section):
                stereo = _stereo_from_payload(entry, site)
                if stereo is not None:
                    setter(stereo)

    if isinstance(graph, StereoCondensedReactionGraph):
        # Each setter replaces all stages at a site, so collect them first.
        for section, site_attr, setter in (
            ("Atom Stereo", "central_atom", graph.set_atom_stereo_change),
            ("Bond Stereo", "bond", graph.set_bond_stereo_change),
        ):
            by_site = defaultdict(dict)
            for name, stage in stages.items():
                for site, entry in _stereo_entries(stage.get(section, []), section):
                    stereo = _stereo_from_payload(entry, site)
                    if stereo is not None:
                        key = getattr(stereo, site_attr)
                        by_site[key][Change[name].value] = stereo
            for records in by_site.values():
                setter(**records)

    if freeze:
        graph.freeze()
    return graph


def _document(graph: MolGraph) -> dict[str, Any]:
    return {"version": 1, "type": type(graph).__name__, "data": _encode(graph)}


def _from_document(document: Any, freeze: bool) -> MolGraph:
    if not isinstance(document, dict) or "version" not in document:
        raise ValueError(
            "Missing format version. Use experimental.JSONHandler for legacy files."
        )
    if type(document["version"]) is not int or document["version"] != 1:
        raise ValueError(f"Unsupported graph JSON version {document['version']!r}")
    return _decode(document["type"], document["data"], freeze)


class JSONEncoder(json.JSONEncoder):
    """Encode graphs as versioned objects, including inside lists and dictionaries."""

    def default(self, o: Any) -> Any:
        if isinstance(o, MolGraph):
            return _document(o)
        return super().default(o)


class JSONDecoder(json.JSONDecoder):
    """Restore versioned graphs in JSON documents, freezing them by default.

    A custom ``object_hook`` receives non-graph dictionaries. As in Python's
    ``json`` module, ``object_pairs_hook`` takes precedence over all object hooks.
    """

    def __init__(
        self,
        *,
        freeze: bool = True,
        object_hook: Callable[[dict[str, Any]], Any] | None = None,
        **kwargs: Any,
    ) -> None:
        def decode_object(obj: dict[str, Any]) -> Any:
            if (
                obj.keys() == {"version", "type", "data"}
                and isinstance(obj["type"], str)
                and obj["type"] in _GRAPH_CLASSES
            ):
                return _from_document(obj, freeze)
            return object_hook(obj) if object_hook is not None else obj

        super().__init__(object_hook=decode_object, **kwargs)


def dumps(graph: MolGraph) -> str:
    """Return a JSON string using the graph's current atom IDs."""
    return json.dumps(_document(graph))


def loads(payload: str, *, freeze: bool = True) -> MolGraph:
    """Read a graph from a JSON string. Pass ``freeze=False`` for a mutable graph."""
    return _from_document(json.loads(payload), freeze)


def dump(graph: MolGraph, fp: TextIO) -> None:
    """Write a graph to an open text stream."""
    json.dump(_document(graph), fp)


def load(fp: TextIO, *, freeze: bool = True) -> MolGraph:
    """Read a graph from an open text stream."""
    return loads(fp.read(), freeze=freeze)
