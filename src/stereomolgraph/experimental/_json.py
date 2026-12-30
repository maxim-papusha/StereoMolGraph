"""Deprecated reader and writer for unversioned experimental graph files."""

import json
from typing import Any

from typing_extensions import deprecated

from stereomolgraph import MolGraph
from stereomolgraph.graphs.crg import Change
from stereomolgraph.io.json import _decode, _encode


def _entries(records):
    if isinstance(records, dict):
        return [(json.loads(key), value) for key, value in records.items()]
    return records


def _normalize_atoms(data: dict[str, Any]) -> None:
    """Move separate isotope records and attributes into the atom entries."""
    atoms = {int(entry[0]): entry for entry in data.setdefault("Atoms", [])}

    def set_mass(atom, mass):
        if atom not in atoms:
            raise ValueError(f"Unknown atom {atom} in isotope entry")
        if len(atoms[atom]) != 2:
            raise ValueError(f"Duplicate isotope entry for atom {atom}")
        atoms[atom].append(mass)

    for atom, mass in data.get("Isotopes", []):
        set_mass(int(atom), mass)
    for atom, attrs in data.get("Atom Attributes", []):
        if "isotope" in attrs:
            set_mass(int(atom), attrs.pop("isotope"))


def _legacy_changes(data: dict[str, Any]) -> dict[str, Any]:
    """Convert separate bond lists and site-first stereo changes to stages."""
    stages = {}
    for change in Change:
        stage = {"Bonds": data.get(f"{change.name.title()} Bonds", [])}
        for section in ("Atom Stereo", "Bond Stereo"):
            records = data.get(f"{section} Changes", [])
            stage[section] = [
                (site, changes[change.name])
                for site, changes in _entries(records)
                if changes.get(change.name)
            ]
        stages[change.name] = stage
    return stages


def _normalize_stereo(data: dict[str, Any]) -> None:
    for section in ("Atom Stereo", "Bond Stereo"):
        if section not in data:
            continue
        data[section] = _entries(data[section])
        for _, descriptor in data[section]:
            if descriptor and "NonRotatableBond" in descriptor:
                descriptor["RigidBond33"] = descriptor.pop("NonRotatableBond")


@deprecated("Use stereomolgraph.io.json for new graph files.")
class JSONHandler:
    """Deprecated experimental format. Migrate with stereomolgraph.io.json.dump."""

    @staticmethod
    @deprecated("Use stereomolgraph.io.json.dumps to serialize a graph.")
    def as_dict(graph: MolGraph) -> dict[str, Any]:
        """Return the experimental graph representation."""
        return {type(graph).__name__: _encode(graph)}

    @staticmethod
    @deprecated("Use stereomolgraph.io.json.dumps instead.")
    def json_serialize(graph: MolGraph) -> str:
        """Serialize a graph in the experimental format."""
        return json.dumps({type(graph).__name__: _encode(graph)})

    @staticmethod
    @deprecated("Use stereomolgraph.io.json.loads for versioned graph files.")
    def json_deserialize(payload: str, freeze: bool = True) -> MolGraph:
        """Read an experimental graph, including files from earlier releases."""
        document = json.loads(payload)
        if len(document) != 1:
            raise ValueError("Expected one experimental graph")
        graph_type, data = next(iter(document.items()))
        _normalize_atoms(data)
        if "Changes" not in data:
            data["Changes"] = _legacy_changes(data)
        _normalize_stereo(data)
        for stage in data["Changes"].values():
            _normalize_stereo(stage)
        return _decode(graph_type, data, freeze)
