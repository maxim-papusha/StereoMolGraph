from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Mapping
from typing import Any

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


def _stereo_entries(records: Any):
    """Read numeric site entries and older objects keyed by JSON-encoded sites."""
    if isinstance(records, dict):
        return ((json.loads(site), entry) for site, entry in records.items())
    return records


def _legacy_changes(data: dict[str, Any]) -> dict[str, Any]:
    """Convert separate bond lists and site-first stereo changes to stages."""
    stages = {}
    for change in _STAGES:
        stage = {"Bonds": data.get(f"{change.name.title()} Bonds", [])}
        for section in ("Atom Stereo", "Bond Stereo"):
            records = data.get(f"{section} Changes", [])
            stage[section] = [
                (site, changes[change.name])
                for site, changes in _stereo_entries(records)
                if changes.get(change.name)
            ]
        stages[change.name] = stage
    return stages


class JSONHandler:
    """Serialize and deserialize StereoMolGraph-related graphs to JSON.

    Unchanged bonds and stereo are stored at the graph level. Each nonempty
    stage under "Changes" (BROKEN, FLEETING, FORMED) uses the same "Bonds",
    "Atom Stereo" and "Bond Stereo" sections. Stereo entries use ``[id, data]``
    for atoms and ``[[i, j], data]`` for bonds. Empty sections are omitted
    within stages. Legacy reaction files and string keys are accepted on input.
    """

    @staticmethod
    def as_dict(graph: MolGraph) -> dict[str, Any]:
        """Order atoms, bonds and stereo sites numerically, preserving atom IDs."""
        atoms = sorted(
            (atom, SYMBOLS[a_type])
            for atom, a_type in zip(graph.atoms, graph.atom_types)
        )
        bonds: dict[Change | None, list[list[int]]] = defaultdict(list)
        reaction = isinstance(graph, CondensedReactionGraph)
        for bond, attrs in graph.bonds_with_attributes.items():
            change = attrs.get("reaction") if reaction else None
            bonds[change].append(sorted(bond))

        data: dict[str, Any] = {"Atoms": atoms, "Bonds": sorted(bonds[None])}
        if isinstance(graph, StereoMolGraph):
            data.update(_stereo_sections(graph.atom_stereo, graph.bond_stereo))

        if reaction:
            stages = {}
            for change in _STAGES:
                stage: dict[str, Any] = {}
                if bonds[change]:
                    stage["Bonds"] = sorted(bonds[change])
                if isinstance(graph, StereoCondensedReactionGraph):
                    stage.update(_stage_stereo(graph, change))
                if stage:
                    stages[change.name] = stage
            if stages:
                data["Changes"] = stages

        return {type(graph).__name__: data}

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

        stages = graph_payload.get("Changes")
        if isinstance(graph, CondensedReactionGraph):
            if stages is None:
                stages = _legacy_changes(graph_payload)
            for name, stage in stages.items():
                change = Change[name]
                for bond in stage.get("Bonds", []):
                    # Some legacy files also list fleeting bonds in Bonds.
                    graph.add_bond(*map(int, bond), reaction=change)

        if isinstance(graph, StereoMolGraph):
            for section, setter in (
                ("Atom Stereo", graph.set_atom_stereo),
                ("Bond Stereo", graph.set_bond_stereo),
            ):
                for site, entry in _stereo_entries(graph_payload.get(section, [])):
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
                    for site, entry in _stereo_entries(stage.get(section, [])):
                        stereo = cls._stereo_from_payload(entry, site)
                        if stereo is not None:
                            key = getattr(stereo, site_attr)
                            by_site[key][Change[name].value] = stereo
                for records in by_site.values():
                    setter(**records)

        if freeze:
            graph.freeze()
        return graph
