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


class JSONHandler:
    """Serialize and deserialize StereoMolGraph-related graphs to JSON.

    Optional atom and bond attributes, including isotopes, use JSON values.
    The "Atom Attributes" and "Bond Attributes" sections store pairs of an
    atom ID or bond endpoints and an attribute object. Atom types and bond
    changes in reaction graphs are encoded with the graph topology.
    Deserialization also accepts the earlier "Isotopes" section.
    """

    @staticmethod
    def _attribute_atom_id(atom_id: int | str) -> int:
        if type(atom_id) not in (int, str):
            raise ValueError(f"Invalid atom ID in attribute section: {atom_id!r}")
        return int(atom_id)

    @staticmethod
    def as_dict(graph: MolGraph) -> dict[str, Any]:
        graph_type = type(graph).__name__

        atoms = []
        atom_attributes = []
        for atom in sorted(graph.atoms):
            attrs = dict(graph.get_atom_attributes(atom))
            atoms.append((atom, SYMBOLS[attrs.pop("atom_type")]))
            if attrs:
                atom_attributes.append((atom, attrs))
        data: dict[str, Any] = {"Atoms": atoms}
        if atom_attributes:
            data["Atom Attributes"] = atom_attributes

        reaction_graph = isinstance(graph, CondensedReactionGraph)
        bond_attributes = []
        for bond, attrs in graph.bonds_with_attributes.items():
            extra_attrs = dict(attrs)
            if reaction_graph:
                extra_attrs.pop("reaction", None)
            if extra_attrs:
                bond_attributes.append((sorted(bond), extra_attrs))
        if bond_attributes:
            data["Bond Attributes"] = sorted(bond_attributes)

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
            atom_stereos: dict[Any, Any] = {}
            bond_stereos: dict[Any, Any] = {}

            for atom, stereo in graph.atom_stereo.items():
                atom_stereos[atom] = {
                    stereo.__class__.__name__: (stereo.atoms, stereo.parity)
                }
            if atom_stereos:
                data["Atom Stereo"] = atom_stereos

            for bond_fset, stereo in graph.bond_stereo.items():
                bond_key = json.dumps(sorted(bond_fset))
                bond_stereos[bond_key] = {
                    stereo.__class__.__name__: (stereo.atoms, stereo.parity)
                }
            if bond_stereos:
                data["Bond Stereo"] = bond_stereos

        if isinstance(graph, StereoCondensedReactionGraph):
            atom_changes: dict[Any, Any] = {}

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
                    atom_changes[atom] = atom_change_dict
            if atom_changes:
                data["Atom Stereo Changes"] = atom_changes

            bond_changes: dict[Any, Any] = {}
            for bond_fset, change_dict in graph.bond_stereo_changes.items():
                bond_key = json.dumps(sorted(bond_fset))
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
                    bond_changes[bond_key] = bond_change_dict
            if bond_changes:
                data["Bond Stereo Changes"] = bond_changes

        return {graph_type: data}

    @classmethod
    def json_serialize(cls, graph: MolGraph) -> str:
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
    def json_deserialize(cls, payload: str, freeze: bool = True) -> MolGraph:
        graph_type, graph_payload = next(iter(json.loads(payload).items()))
        graph_cls = {
            "MolGraph": MolGraph,
            "StereoMolGraph": StereoMolGraph,
            "CondensedReactionGraph": CondensedReactionGraph,
            "StereoCondensedReactionGraph": StereoCondensedReactionGraph,
        }[graph_type]

        graph = graph_cls()

        isotopes: dict[int, int] = {}
        for atom_id, mass in graph_payload.get("Isotopes", []):
            atom = cls._attribute_atom_id(atom_id)
            if atom in isotopes:
                raise ValueError(f"Duplicate isotope entry for atom {atom}")
            isotopes[atom] = mass
        for atom_id, atom_type in graph_payload.get("Atoms", []):
            atom = int(atom_id)
            graph.add_atom(atom, atom_type, isotope=isotopes.get(atom, 0))
        if unknown_atoms := isotopes.keys() - graph.atoms:
            raise ValueError(
                f"Isotope entries reference unknown atoms {sorted(unknown_atoms)}"
            )

        for bond_entry in graph_payload.get("Bonds", []):
            graph.add_bond(*map(int, bond_entry))

        if isinstance(graph, CondensedReactionGraph):
            for bond_entry in graph_payload.get("Formed Bonds", []):
                graph.add_formed_bond(*map(int, bond_entry))
            for bond_entry in graph_payload.get("Broken Bonds", []):
                graph.add_broken_bond(*map(int, bond_entry))
            for bond_entry in graph_payload.get("Fleeting Bonds", []):
                graph.add_fleeting_bond(*map(int, bond_entry))

        for atom_id, attrs in graph_payload.get("Atom Attributes", []):
            atom = cls._attribute_atom_id(atom_id)
            if "atom_type" in attrs:
                raise ValueError("Atom types belong in the Atoms section")
            if "isotope" in attrs:
                if atom in isotopes:
                    raise ValueError(f"Duplicate isotope entry for atom {atom}")
                isotopes[atom] = attrs["isotope"]
            for name, value in attrs.items():
                graph.set_atom_attribute(atom, name, value)

        for bond_entry, attrs in graph_payload.get("Bond Attributes", []):
            atom1, atom2 = map(cls._attribute_atom_id, bond_entry)
            for name, value in attrs.items():
                graph.set_bond_attribute(atom1, atom2, name, value)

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
