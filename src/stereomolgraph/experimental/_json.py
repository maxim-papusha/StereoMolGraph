from __future__ import annotations

import json
from typing import Any

from stereomolgraph import (
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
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

BondAutoCls = int
MappingId = int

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
}


def _atom_entries(records: Any):
    """Read numeric atom entries and older objects keyed by atom ID."""
    if isinstance(records, dict):
        return ((int(atom), entry) for atom, entry in records.items())
    return records


class JSONHandler:
    """Serialize and deserialize StereoMolGraph-related graphs to JSON.

    Each atom is ``[id, symbol]`` or ``[id, symbol, mass_number]``.
    Attributes, stereo and stereo changes use ``[id, data]`` for atoms and
    ``[[i, j], data]`` for bonds. Older atom stereo objects are accepted.
    Older string keys for bond stereo and its changes are unsupported.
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

        for atom_id, atom_type, *isotope in graph_payload.get("Atoms", []):
            graph.add_atom(int(atom_id), atom_type, *isotope)

        for bond_entry in graph_payload.get("Bonds", []):
            graph.add_bond(*map(int, bond_entry))

        if isinstance(graph, CondensedReactionGraph):
            for bond_entry in graph_payload.get("Formed Bonds", []):
                graph.add_formed_bond(*map(int, bond_entry))
            for bond_entry in graph_payload.get("Broken Bonds", []):
                graph.add_broken_bond(*map(int, bond_entry))
            for bond_entry in graph_payload.get("Fleeting Bonds", []):
                graph.add_fleeting_bond(*map(int, bond_entry))

        for atom, attrs in graph_payload.get("Atom Attributes", []):
            if "atom_type" in attrs or "isotope" in attrs:
                raise ValueError("Atom types and isotopes belong in the Atoms section")
            for name, value in attrs.items():
                graph.set_atom_attribute(atom, name, value)

        for (atom1, atom2), attrs in graph_payload.get("Bond Attributes", []):
            for name, value in attrs.items():
                graph.set_bond_attribute(atom1, atom2, name, value)

        if isinstance(graph, StereoMolGraph):
            for atom, entry in _atom_entries(graph_payload.get("Atom Stereo", [])):
                stereo_obj = cls._stereo_from_payload(entry, atom)
                if stereo_obj is not None:
                    graph.set_atom_stereo(stereo_obj)

            for bond, entry in graph_payload.get("Bond Stereo", []):
                stereo_obj = cls._stereo_from_payload(entry, bond)
                if stereo_obj is not None:
                    graph.set_bond_stereo(stereo_obj)

        if isinstance(graph, StereoCondensedReactionGraph):
            atom_changes = graph_payload.get("Atom Stereo Changes", [])
            for atom, change_dict in _atom_entries(atom_changes):
                broken = cls._stereo_from_payload(change_dict.get("BROKEN"), atom)
                formed = cls._stereo_from_payload(change_dict.get("FORMED"), atom)
                fleeting = cls._stereo_from_payload(change_dict.get("FLEETING"), atom)
                if any((broken, formed, fleeting)):
                    graph.set_atom_stereo_change(
                        broken=broken,
                        formed=formed,
                        fleeting=fleeting,
                    )

            for bond, change_dict in graph_payload.get("Bond Stereo Changes", []):
                broken = cls._stereo_from_payload(change_dict.get("BROKEN"), bond)
                formed = cls._stereo_from_payload(change_dict.get("FORMED"), bond)
                fleeting = cls._stereo_from_payload(change_dict.get("FLEETING"), bond)
                if any((broken, formed, fleeting)):
                    graph.set_bond_stereo_change(
                        broken=broken,
                        formed=formed,
                        fleeting=fleeting,
                    )
        if freeze:
            graph.freeze()
        return graph
