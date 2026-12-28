from __future__ import annotations

from collections.abc import Collection, Iterable, Iterator
from itertools import chain, product
from typing import TypeVar

from stereomolgraph import AtomId, Bond, StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import AtomStereo, BondStereo, Stereo

G = TypeVar("G", bound=StereoMolGraph)


def _assignments(
    atoms: Iterable[AtomStereo], bonds: Iterable[BondStereo]
) -> Iterator[tuple[tuple[AtomStereo, ...], tuple[BondStereo, ...]]]:
    """Stream combinations without materializing either Cartesian product."""
    atom_options = [s.get_isomers() for s in atoms]
    bond_options = [s.get_isomers() for s in bonds]
    for atom_stereo in product(*atom_options):
        for bond_stereo in product(*bond_options):
            yield atom_stereo, bond_stereo


def _fixed_stereo(
    graph: StereoMolGraph, selected: Collection[AtomId | Bond] = ()
) -> Iterator[Stereo | None]:
    """Include reaction stages even when enumerating ordinary stereo sites."""
    for site, stereo in graph.stereo.items():
        if site not in selected:
            yield stereo
    if isinstance(graph, StereoCondensedReactionGraph):
        # Selected fleeting sites have undefined parity and cannot block a mirror.
        for stages in chain(
            graph.atom_stereo_changes.values(), graph.bond_stereo_changes.values()
        ):
            yield from stages.values()


def _unique_isomers(
    candidates: Iterable[G], enantiomers: bool, fixed: Iterable[Stereo | None]
) -> Iterator[G]:
    """Yield each isomer once, followed by its mirror if fixed sites allow it."""
    preserves_fixed_sites = all(s == s.invert() for s in fixed if s is not None)
    seen: set[G] = set()
    for isomer in candidates:
        isomer.freeze()
        if isomer in seen:
            continue
        seen.add(isomer)
        yield isomer

        if not isomer.n_atoms:
            return
        if enantiomers and not preserves_fixed_sites:
            continue
        # A mirror may match after exchanging equivalent fixed sites.
        mirror = isomer.enantiomer().freeze()
        if mirror in seen:
            continue
        seen.add(mirror)
        if enantiomers:
            yield mirror


def generate_stereoisomers(
    graph: StereoMolGraph,
    enantiomers: bool = True,
    atoms: Iterable[AtomId] | None = None,
    bonds: Iterable[Bond] | None = None,
) -> Iterator[StereoMolGraph]:
    """Yield unique, mutable stereoisomers, including both compatible mirrors.

    By default only undefined sites vary. Explicit ``atoms`` or ``bonds`` also
    allow reassignment of those sites. Set ``enantiomers=False`` to keep one
    representative per mirror pair.
    """
    atom_sites = [
        stereo
        for atom in (graph.atoms if atoms is None else atoms)
        if (stereo := graph.get_atom_stereo(atom)) is not None
        and (atoms is not None or stereo.parity is None)
    ]
    bond_sites = [
        stereo
        for bond in (graph.bonds if bonds is None else bonds)
        if (stereo := graph.get_bond_stereo(bond)) is not None
        and (bonds is not None or stereo.parity is None)
    ]
    selected = {s.central_atom for s in atom_sites} | {s.bond for s in bond_sites}
    fixed = _fixed_stereo(graph, selected)

    def candidates() -> Iterator[StereoMolGraph]:
        for atom_stereos, bond_stereos in _assignments(atom_sites, bond_sites):
            isomer = graph.copy()
            for atom_stereo in atom_stereos:
                isomer.set_atom_stereo(atom_stereo)
            for bond_stereo in bond_stereos:
                isomer.set_bond_stereo(bond_stereo)
            yield isomer

    for isomer in _unique_isomers(candidates(), enantiomers, fixed):
        yield isomer.copy()


def generate_fleeting_stereoisomers(
    graph: StereoCondensedReactionGraph,
    enantiomers: bool = False,
    atoms: Iterable[AtomId] | None = None,
    bonds: Iterable[Bond] | None = None,
) -> Iterator[StereoCondensedReactionGraph]:
    """Yield unique, frozen reactions with undefined fleeting stereo assigned.

    ``atoms`` and ``bonds`` restrict the sites. Broken and formed stages stay
    fixed. Set ``enantiomers=True`` to include both compatible mirrors.
    """
    atom_sites = [
        stereo
        for atom in (graph.atoms if atoms is None else atoms)
        if (stages := graph.get_atom_stereo_change(atom))
        and (stereo := stages.get(Change.FLEETING)) is not None
        and stereo.parity is None
    ]
    bond_sites = [
        stereo
        for bond in (graph.bonds if bonds is None else bonds)
        if (stages := graph.get_bond_stereo_change(bond))
        and (stereo := stages.get(Change.FLEETING)) is not None
        and stereo.parity is None
    ]

    def candidates() -> Iterator[StereoCondensedReactionGraph]:
        for atom_stereos, bond_stereos in _assignments(atom_sites, bond_sites):
            isomer = graph.copy()
            for atom_stereo in atom_stereos:
                atom_changes = isomer.atom_stereo_changes[atom_stereo.central_atom]
                atom_changes[Change.FLEETING] = atom_stereo
            for bond_stereo in bond_stereos:
                bond_changes = isomer.bond_stereo_changes[bond_stereo.bond]
                bond_changes[Change.FLEETING] = bond_stereo
            yield isomer

    yield from _unique_isomers(candidates(), enantiomers, _fixed_stereo(graph))
