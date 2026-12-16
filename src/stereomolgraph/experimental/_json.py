from __future__ import annotations

import json
from collections.abc import Mapping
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
    Stereo,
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


def _stereo_payload(stereo: Stereo) -> dict[str, Any]:
    """Normalize equivalent ligand orders without changing the JSON schema."""
    form = stereo.canonical_form()
    # Undefined parity sorts after defined values internally but stays null in JSON.
    parity = None if stereo.parity is None else form[0]
    return {type(stereo).__name__: (form[1:], parity)}


def _change_payload(changes: Mapping[Change, Stereo | None]) -> dict[str, Any]:
    return {
        change.name: _stereo_payload(stereo)
        for change in (Change.BROKEN, Change.FLEETING, Change.FORMED)
        if (stereo := changes.get(change)) is not None
    }


class JSONHandler:
    """Serialize and deserialize StereoMolGraph-related graphs to JSON."""

    @staticmethod
    def as_dict(graph: MolGraph) -> dict[str, Any]:
        """Order atoms, bonds and stereo sites numerically, preserving atom IDs."""
        graph_type = type(graph).__name__

        atoms_dict = sorted(
            (
                atom,
                SYMBOLS[a_type],
            )
            for atom, a_type in zip(graph.atoms, graph.atom_types)
        )

        data: dict[str, Any] = {"Atoms": atoms_dict}

        if isinstance(graph, CondensedReactionGraph):
            formed_bonds = graph.get_formed_bonds()
            broken_bonds = graph.get_broken_bonds()
            fleeting_bonds = graph.get_fleeting_bonds()
            formed_or_broken_bonds = formed_bonds | broken_bonds

            # Keep fleeting bonds here so older readers still see their topology.
            bonds_dict = sorted(
                sorted(bond)
                for bond in graph.bonds
                if bond not in formed_or_broken_bonds
            )
            data["Bonds"] = bonds_dict
            data["Formed Bonds"] = sorted(tuple(sorted(bond)) for bond in formed_bonds)
            data["Broken Bonds"] = sorted(tuple(sorted(bond)) for bond in broken_bonds)
            if fleeting_bonds:
                data["Fleeting Bonds"] = sorted(sorted(bond) for bond in fleeting_bonds)
        else:
            bonds_dict = sorted(tuple(sorted(bond)) for bond in graph.bonds)
            data["Bonds"] = bonds_dict

        if isinstance(graph, StereoMolGraph):
            if graph.atom_stereo:
                data["Atom Stereo"] = {
                    atom: _stereo_payload(stereo)
                    for atom, stereo in sorted(graph.atom_stereo.items())
                }
            if graph.bond_stereo:
                # Sort endpoints numerically before encoding the legacy string keys.
                data["Bond Stereo"] = {
                    json.dumps(sorted(bond)): _stereo_payload(graph.bond_stereo[bond])
                    for bond in sorted(graph.bond_stereo, key=sorted)
                }

        if isinstance(graph, StereoCondensedReactionGraph):
            atom_changes = {
                atom: payload
                for atom, changes in sorted(graph.atom_stereo_changes.items())
                if (payload := _change_payload(changes))
            }
            if atom_changes:
                data["Atom Stereo Changes"] = atom_changes

            bond_changes = {
                json.dumps(sorted(bond)): payload
                for bond in sorted(graph.bond_stereo_changes, key=sorted)
                if (payload := _change_payload(graph.bond_stereo_changes[bond]))
            }
            if bond_changes:
                data["Bond Stereo Changes"] = bond_changes

        return {graph_type: data}

    @classmethod
    def json_serialize(cls, graph: MolGraph) -> str:
        """Serialize using the graph's current atom IDs.

        For canonical JSON, first apply the canonical numbering to a copy::

            from stereomolgraph.algorithms.canon import canon_atom_num

            numbered = graph.relabel_atoms(dict(canon_atom_num(graph)))
            payload = JSONHandler.json_serialize(numbered)

        Equivalent stereo descriptors serialize identically. Reading a payload
        preserves the configuration but may change ligand order and parity sign.
        """
        return json.dumps(cls.as_dict(graph))

    @staticmethod
    def _stereo_from_payload(payload: Any):
        if not payload:
            return None
        class_name, (atoms, parity) = next(iter(payload.items()))
        stereo_cls = STEREO_CLASSES[class_name]
        stereo_atoms = tuple(None if atom is None else int(atom) for atom in atoms)
        return stereo_cls(stereo_atoms, parity)

    @classmethod
    def json_deserialize(cls, payload: str, freeze=True) -> MolGraph:
        graph_type, graph_payload = next(iter(json.loads(payload).items()))
        graph_cls = {
            "MolGraph": MolGraph,
            "StereoMolGraph": StereoMolGraph,
            "CondensedReactionGraph": CondensedReactionGraph,
            "StereoCondensedReactionGraph": StereoCondensedReactionGraph,
        }[graph_type]

        graph = graph_cls()

        for atom_id, atom_type in graph_payload.get("Atoms", []):
            graph.add_atom(int(atom_id), atom_type)

        for bond_entry in graph_payload.get("Bonds", []):
            graph.add_bond(*map(int, bond_entry))

        if isinstance(graph, CondensedReactionGraph):
            for bond_entry in graph_payload.get("Formed Bonds", []):
                graph.add_formed_bond(*map(int, bond_entry))
            for bond_entry in graph_payload.get("Broken Bonds", []):
                graph.add_broken_bond(*map(int, bond_entry))
            for bond_entry in graph_payload.get("Fleeting Bonds", []):
                graph.add_fleeting_bond(*map(int, bond_entry))

        if isinstance(graph, StereoMolGraph):
            for entry in graph_payload.get("Atom Stereo", {}).values():
                stereo_obj = cls._stereo_from_payload(entry)
                if stereo_obj is not None:
                    graph.set_atom_stereo(stereo_obj)

            for entry in graph_payload.get("Bond Stereo", {}).values():
                stereo_obj = cls._stereo_from_payload(entry)
                if stereo_obj is not None:
                    graph.set_bond_stereo(stereo_obj)

        if isinstance(graph, StereoCondensedReactionGraph):
            for change_dict in graph_payload.get("Atom Stereo Changes", {}).values():
                broken = cls._stereo_from_payload(change_dict.get("BROKEN"))
                formed = cls._stereo_from_payload(change_dict.get("FORMED"))
                fleeting = cls._stereo_from_payload(change_dict.get("FLEETING"))
                if any((broken, formed, fleeting)):
                    graph.set_atom_stereo_change(
                        broken=broken,
                        formed=formed,
                        fleeting=fleeting,
                    )

            for change_dict in graph_payload.get("Bond Stereo Changes", {}).values():
                broken = cls._stereo_from_payload(change_dict.get("BROKEN"))
                formed = cls._stereo_from_payload(change_dict.get("FORMED"))
                fleeting = cls._stereo_from_payload(change_dict.get("FLEETING"))
                if any((broken, formed, fleeting)):
                    graph.set_bond_stereo_change(
                        broken=broken,
                        formed=formed,
                        fleeting=fleeting,
                    )
        if freeze:
            graph.freeze()
        return graph
