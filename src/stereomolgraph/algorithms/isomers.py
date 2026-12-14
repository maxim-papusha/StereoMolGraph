from __future__ import annotations

import itertools
from typing import TYPE_CHECKING

from stereomolgraph import AtomId, Bond, StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.graphs.crg import Change

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator


def generate_stereoisomers(
    graph: StereoMolGraph,
    enantiomers: bool = True,
    atoms: None | Iterable[AtomId] = None,
    bonds: None | Iterable[Bond] = None,
) -> Iterator[StereoMolGraph]:
    """
    Generate all unique stereoisomers of a StereoMolGraph.

    By default, enumerate configurations for descriptors with undefined parity
    (``None``). The ``atoms`` and ``bonds`` arguments select specific sites.
    Every result preserves the stereo at non-selected sites.

    :param enantiomers: If True (default), yield both members of each mirror
        pair compatible with the fixed stereo. If False, yield one representative
        per pair, even when matching the mirror requires exchanging equivalent
        fixed sites.
    :param atoms: Optional subset of atoms to consider for stereoisomerism.
    :param bonds: Optional subset of bonds to consider for stereoisomerism.

    :yields: Unique stereoisomers of the input graph.
    """
    if atoms is None:
        atom_stereos = (
            stereo.get_isomers()
            for a in graph.atoms
            if ((stereo := graph.get_atom_stereo(a)) and stereo.parity is None)
        )
    else:
        atom_stereos = (
            stereo.get_isomers()
            for a in atoms
            if (stereo := graph.get_atom_stereo(a)) is not None
        )

    if bonds is None:
        bond_stereos = (
            stereo.get_isomers()
            for b in graph.bonds
            if ((stereo := graph.get_bond_stereo(b)) and stereo.parity is None)
        )
    else:
        bond_stereos = (
            stereo.get_isomers()
            for b in bonds
            if (stereo := graph.get_bond_stereo(b)) is not None
        )

    seen: set[StereoMolGraph] = set()

    for a_stereos, b_stereos in itertools.product(
        itertools.product(*atom_stereos), itertools.product(*bond_stereos)
    ):
        stereoisomer = graph.copy()
        for a_stereo in a_stereos:
            stereoisomer.set_atom_stereo(a_stereo)
        for b_stereo in b_stereos:
            stereoisomer.set_bond_stereo(b_stereo)
        stereoisomer.freeze()
        if stereoisomer in seen:
            continue

        seen.add(stereoisomer)
        yield stereoisomer.copy(frozen=False)

        enantiomer = stereoisomer.enantiomer().freeze()
        if not enantiomers:
            seen.add(enantiomer)
            continue

        selected_atoms = {stereo.central_atom for stereo in a_stereos}
        selected_bonds = {stereo.bond for stereo in b_stereos}
        if any(
            enantiomer.get_atom_stereo(atom) != stereo
            for atom, stereo in graph.atom_stereo.items()
            if atom not in selected_atoms
        ) or any(
            enantiomer.get_bond_stereo(bond) != stereo
            for bond, stereo in graph.bond_stereo.items()
            if bond not in selected_bonds
        ):
            continue

        if enantiomer in seen:
            continue
        seen.add(enantiomer)
        yield enantiomer.copy(frozen=False)


def generate_fleeting_stereoisomers(
    graph: StereoCondensedReactionGraph,
    enantiomers: bool = False,
    atoms: None | Iterable[AtomId] = None,
    bonds: None | Iterable[Bond] = None,
) -> Iterator[StereoCondensedReactionGraph]:
    """
    Generate all unique fleeting stereoisomers of a
    StereoCondensedReactionGraph.

    Enumerate configurations for selected fleeting descriptors with undefined
    parity (``None``). Preserve all other stereo, including the broken and
    formed stages at selected sites.

    :param enantiomers: If True, yield both members of each mirror pair
        compatible with the fixed stereo. If False (default), yield one
        representative per pair, even when matching the mirror requires
        exchanging equivalent fixed sites.
    :param atoms: Optional subset of atoms to consider for stereoisomerism.
    :param bonds: Optional subset of bonds to consider for stereoisomerism.

    :yields: Unique fleeting stereoisomers of the input graph.
    """
    if atoms is None:
        atom_stereos = (
            stereo.get_isomers()
            for a in graph.atoms
            if (
                (stereo_change_dict := graph.get_atom_stereo_change(a))
                and (stereo := stereo_change_dict[Change.FLEETING])
            )
            and stereo.parity is None
        )
    else:
        atom_stereos = (
            stereo.get_isomers()
            for a in atoms
            if (
                (stereo_change_dict := graph.get_atom_stereo_change(a))
                and (stereo := stereo_change_dict[Change.FLEETING])
            )
            and stereo.parity is None
        )

    if bonds is None:
        bond_stereos = (
            stereo.get_isomers()
            for b in graph.bonds
            if (
                (stereo_change_dict := graph.get_bond_stereo_change(b))
                and (stereo := stereo_change_dict[Change.FLEETING])
            )
            and stereo.parity is None
        )
    else:
        bond_stereos = (
            stereo.get_isomers()
            for b in bonds
            if (
                (stereo_change_dict := graph.get_bond_stereo_change(b))
                and (stereo := stereo_change_dict[Change.FLEETING])
            )
            and stereo.parity is None
        )

    seen: set[StereoCondensedReactionGraph] = set()

    for a_stereos, b_stereos in itertools.product(
        itertools.product(*atom_stereos), itertools.product(*bond_stereos)
    ):
        stereoisomer = graph.copy()
        for a_stereo in a_stereos:
            atom_stages = graph.atom_stereo_changes[a_stereo.central_atom]
            stereoisomer.set_atom_stereo_change(
                broken=atom_stages.get(Change.BROKEN),
                fleeting=a_stereo,
                formed=atom_stages.get(Change.FORMED),
            )
        for b_stereo in b_stereos:
            bond_stages = graph.bond_stereo_changes[b_stereo.bond]
            stereoisomer.set_bond_stereo_change(
                broken=bond_stages.get(Change.BROKEN),
                fleeting=b_stereo,
                formed=bond_stages.get(Change.FORMED),
            )

        stereoisomer.freeze()
        if stereoisomer in seen:
            continue

        seen.add(stereoisomer)
        yield stereoisomer

        enantiomer = stereoisomer.enantiomer().freeze()
        if not enantiomers:
            seen.add(enantiomer)
            continue

        selected_atoms = {stereo.central_atom for stereo in a_stereos}
        selected_bonds = {stereo.bond for stereo in b_stereos}
        if (
            enantiomer.stereo != graph.stereo
            or any(
                enantiomer.atom_stereo_changes[atom].get(stage) != stereo
                for atom, stages in graph.atom_stereo_changes.items()
                for stage, stereo in stages.items()
                if stage != Change.FLEETING or atom not in selected_atoms
            )
            or any(
                enantiomer.bond_stereo_changes[bond].get(stage) != stereo
                for bond, stages in graph.bond_stereo_changes.items()
                for stage, stereo in stages.items()
                if stage != Change.FLEETING or bond not in selected_bonds
            )
        ):
            continue

        if enantiomer in seen:
            continue
        seen.add(enantiomer)
        yield enantiomer
