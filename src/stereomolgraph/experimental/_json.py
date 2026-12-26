from __future__ import annotations

import json
from collections import defaultdict
from typing import Any

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.periodic_table import SYMBOLS
from stereomolgraph.stereodescriptors import (
    AtropBond,
    Octahedral,
    PlanarBond,
    RigidBond12,
    RigidBond13,
    RigidBond23,
    RigidBond33,
    SquarePlanar,
    Tetrahedral,
    TrigonalBipyramidal,
)

_STAGES = (Change.BROKEN, Change.FLEETING, Change.FORMED)

STEREO_CLASSES: dict[str, type] = {
    "Tetrahedral": Tetrahedral,
    "TrigonalBipyramidal": TrigonalBipyramidal,
    "Octahedral": Octahedral,
    "SquarePlanar": SquarePlanar,
    "PlanarBond": PlanarBond,
    "AtropBond": AtropBond,
    "RigidBond12": RigidBond12,
    "RigidBond13": RigidBond13,
    "RigidBond23": RigidBond23,
    "RigidBond33": RigidBond33,
    "NonRotatableBond": RigidBond33,  # Name used through 0.0.21b.
}


def _stereo_entries(records: Any, section: str):
    """Read numeric entries and legacy objects keyed by JSON-encoded sites."""
    if isinstance(records, dict):
        records = ((json.loads(key), value) for key, value in records.items())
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


def _read_atoms(graph: MolGraph, data: dict[str, Any]) -> None:
    """Older files stored masses separately or as atom attributes."""
    masses = {}

    def record_mass(atom: int, mass: int) -> None:
        if atom in masses:
            raise ValueError(f"Duplicate isotope entry for atom {atom}")
        masses[atom] = mass

    for atom, mass in data.get("Isotopes", []):
        record_mass(int(atom), mass)
    for entry in data.get("Atoms", []):
        atom, symbol, *mass = entry
        graph.add_atom(int(atom), symbol)
        if mass:
            (number,) = mass
            record_mass(int(atom), number)
    for atom, attrs in data.get("Atom Attributes", []):
        for name, value in attrs.items():
            if name == "atom_type":
                raise ValueError("Atom types belong in the Atoms section")
            if name == "isotope":
                record_mass(int(atom), value)
            else:
                graph.set_atom_attribute(int(atom), name, value)
    for atom, mass in masses.items():
        if atom not in graph.atoms:
            raise ValueError(f"Unknown atom {atom} in isotope entry")
        graph.set_atom_attribute(atom, "isotope", mass)


def _legacy_changes(data: dict[str, Any]) -> dict[str, Any]:
    """Convert separate bond lists and site-first stereo changes to stages."""
    stages = {}
    for change in _STAGES:
        stage = {"Bonds": data.get(f"{change.name.title()} Bonds", [])}
        for section in ("Atom Stereo", "Bond Stereo"):
            records = data.get(f"{section} Changes", [])
            stage[section] = [
                (site, changes[change.name])
                for site, changes in _stereo_entries(records, section)
                if changes.get(change.name)
            ]
        stages[change.name] = stage
    return stages


class JSONHandler:
    """Serialize and deserialize StereoMolGraph-related graphs to JSON.

    Each atom is ``[id, symbol]`` or ``[id, symbol, mass_number]``.
    Attributes, stereo and stereo changes use ``[id, data]`` for atoms and
    ``[[i, j], data]`` for bonds. The reader accepts legacy string-keyed
    stereo objects and reaction changes grouped by stage.
    """

    @staticmethod
    def as_dict(graph: MolGraph) -> dict[str, Any]:
        graph_type = type(graph).__name__

        data: dict[str, Any] = {"Atoms": [], "Bonds": []}
        for atom in sorted(graph.atoms):
            attrs = dict(graph.get_atom_attributes(atom))
            entry = [atom, SYMBOLS[attrs.pop("atom_type")]]
            if isotope := attrs.pop("isotope", 0):
                entry.append(isotope)
            data["Atoms"].append(entry)
            if attrs:
                data.setdefault("Atom Attributes", []).append((atom, attrs))

        reaction_graph = isinstance(graph, CondensedReactionGraph)
        for bond in sorted(sorted(bond) for bond in graph.bonds):
            attrs = dict(graph.get_bond_attributes(*bond))
            change = attrs.pop("reaction", None) if reaction_graph else None
            section = f"{change.name.title()} Bonds" if change else "Bonds"
            data.setdefault(section, []).append(bond)
            if attrs:
                data.setdefault("Bond Attributes", []).append((bond, attrs))

        if isinstance(graph, StereoMolGraph):
            atom_stereos = []
            for atom, stereo in graph.atom_stereo.items():
                descriptor = {type(stereo).__name__: (stereo.atoms, stereo.parity)}
                atom_stereos.append((atom, descriptor))
            if atom_stereos:
                data["Atom Stereo"] = sorted(atom_stereos)

            bond_stereos = []
            for bond, stereo in graph.bond_stereo.items():
                descriptor = {type(stereo).__name__: (stereo.atoms, stereo.parity)}
                bond_stereos.append((sorted(bond), descriptor))
            if bond_stereos:
                data["Bond Stereo"] = sorted(bond_stereos)

        if isinstance(graph, StereoCondensedReactionGraph):
            atom_changes = []
            for atom, change_dict in graph.atom_stereo_changes.items():
                atom_change_dict: dict[str, Any] = {}
                for change, stereo in change_dict.items():
                    if stereo is not None:
                        atom_change_dict[change.name] = {
                            stereo.__class__.__name__: (
                                stereo.atoms,
                                stereo.parity,
                            )
                        }
                if atom_change_dict:
                    atom_changes.append((atom, atom_change_dict))
            if atom_changes:
                data["Atom Stereo Changes"] = sorted(atom_changes)

            bond_changes = []
            for bond, change_dict in graph.bond_stereo_changes.items():
                bond_change_dict: dict[str, Any] = {}
                for change, stereo in change_dict.items():
                    if stereo is not None:
                        bond_change_dict[change.name] = {
                            stereo.__class__.__name__: (
                                stereo.atoms,
                                stereo.parity,
                            )
                        }
                if bond_change_dict:
                    bond_changes.append((sorted(bond), bond_change_dict))
            if bond_changes:
                data["Bond Stereo Changes"] = sorted(bond_changes)

        return {graph_type: data}

    @classmethod
    def json_serialize(cls, graph: MolGraph) -> str:
        return json.dumps(cls.as_dict(graph))

    @staticmethod
    def _stereo_from_payload(payload: Any, site: int | list[int]):
        if not payload:
            return None
        class_name, (atoms, parity) = next(iter(payload.items()))
        stereo_cls = STEREO_CLASSES[class_name]
        stereo_atoms = tuple(None if atom is None else int(atom) for atom in atoms)
        stereo = stereo_cls(stereo_atoms, parity)
        if isinstance(site, list):
            if stereo.bond != frozenset(site):
                raise ValueError(f"Stereo descriptor does not match bond {site}")
        elif stereo.central_atom != site:
            raise ValueError(f"Stereo descriptor does not match atom {site}")
        return stereo

    @classmethod
    def json_deserialize(cls, payload: str, freeze: bool = True) -> MolGraph:
        graph_type, graph_payload = next(iter(json.loads(payload).items()))
        graph_cls = {
            "MolGraph": MolGraph,
            "StereoMolGraph": StereoMolGraph,
            "CondensedReactionGraph": CondensedReactionGraph,
            "StereoCondensedReactionGraph": StereoCondensedReactionGraph,
        }[graph_type]

        graph = graph_cls()

        _read_atoms(graph, graph_payload)

        for bond_entry in graph_payload.get("Bonds", []):
            graph.add_bond(*map(int, bond_entry))

        stages = graph_payload.get("Changes")
        if isinstance(graph, CondensedReactionGraph):
            if stages is None:
                stages = _legacy_changes(graph_payload)
            for name, stage in stages.items():
                change = Change[name]
                for bond in stage.get("Bonds", []):
                    # Some legacy files also list fleeting bonds in Bonds.
                    graph.add_bond(*map(int, bond), reaction=change)

        for (atom1, atom2), attrs in graph_payload.get("Bond Attributes", []):
            for name, value in attrs.items():
                graph.set_bond_attribute(int(atom1), int(atom2), name, value)

        if isinstance(graph, StereoMolGraph):
            for section, setter in (
                ("Atom Stereo", graph.set_atom_stereo),
                ("Bond Stereo", graph.set_bond_stereo),
            ):
                for site, entry in _stereo_entries(
                    graph_payload.get(section, []), section
                ):
                    stereo = cls._stereo_from_payload(entry, site)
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
                        stereo = cls._stereo_from_payload(entry, site)
                        if stereo is not None:
                            key = getattr(stereo, site_attr)
                            by_site[key][Change[name].value] = stereo
                for records in by_site.values():
                    setter(**records)

        if freeze:
            graph.freeze()
        return graph
