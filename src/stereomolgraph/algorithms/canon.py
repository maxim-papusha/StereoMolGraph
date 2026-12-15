"""Canonical atom numbering by frontier search with prefix and orbit pruning."""

from collections import Counter, defaultdict
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any

from stereomolgraph import (
    AtomId,
    Bond,
    CondensedReactionGraph,
    MolGraph,
    StereoCondensedReactionGraph,
    StereoMolGraph,
)
from stereomolgraph.algorithms._automorphism import stabilizer_orbit
from stereomolgraph.algorithms.circular import (
    color_refine_crg,
    color_refine_mg,
    color_refine_scrg,
    color_refine_smg,
)
from stereomolgraph.graphs.crg import Change
from stereomolgraph.stereodescriptors import Stereo

__all__ = ["canon_atom_num"]

_Label = tuple[Any, ...]


@dataclass
class _Parameters:
    nbrhds: Mapping[AtomId, frozenset[AtomId]]
    atom_types: dict[AtomId, int]
    colors: dict[AtomId, int]
    atom_color_frequency: dict[AtomId, int]
    bond_changes: dict[Bond, str]
    active_atoms: set[AtomId]
    stereo_change_atoms: set[AtomId]
    stereo: list[tuple[AtomId | Bond, str, Stereo]]
    stereo_of_atoms: dict[AtomId, list[tuple[str, Stereo]]]


def _initialize(g: MolGraph) -> _Parameters:
    """Refine colors once and index ordinary and reaction stereo by atom."""
    if isinstance(g, StereoCondensedReactionGraph):
        refine = color_refine_scrg
    elif isinstance(g, CondensedReactionGraph):
        refine = color_refine_crg
    elif isinstance(g, StereoMolGraph):
        refine = color_refine_smg
    else:
        refine = color_refine_mg
    colors = dict(zip(g.atoms, map(int, refine(g)))) if g.atoms else {}
    frequencies = Counter(colors.values())

    changes = {}
    active = set()
    if isinstance(g, CondensedReactionGraph):
        for bond, attributes in g.bonds_with_attributes.items():
            if change := attributes.get("reaction"):
                changes[bond] = change.value
                if change in (Change.FORMED, Change.BROKEN):
                    active.update(bond)

    records = []
    if isinstance(g, StereoMolGraph):
        records.extend((site, "", stereo) for site, stereo in g.stereo.items())
    if isinstance(g, StereoCondensedReactionGraph):
        for sites in (g.atom_stereo_changes, g.bond_stereo_changes):
            for site, phases in sites.items():
                for phase, stereo in phases.items():
                    if stereo is not None:
                        records.append((site, phase.value, stereo))

    by_atom = defaultdict(list)
    changed = set()
    for _, phase, stereo in records:
        for atom in set(stereo.atoms) - {None}:
            by_atom[atom].append((phase, stereo))
            if phase:
                changed.add(atom)

    return _Parameters(
        nbrhds=g.neighbors,
        atom_types=dict(zip(g.atoms, g.atom_types)),
        colors=colors,
        atom_color_frequency={a: frequencies[c] for a, c in colors.items()},
        bond_changes=changes,
        active_atoms=active,
        stereo_change_atoms=changed,
        stereo=records,
        stereo_of_atoms=by_atom,
    )


def _candidate_label(
    atom: AtomId, params: _Parameters, mapping: Mapping[AtomId, int]
) -> _Label:
    """Rank candidates using only invariant features and the numbered prefix."""
    unassigned = len(params.colors) + 1
    neighbors = []
    changed_connection = False
    for nbr in params.nbrhds[atom]:
        change = params.bond_changes.get(frozenset((atom, nbr)), "")
        neighbors.append(
            (not change, mapping.get(nbr, unassigned), params.colors[nbr], change)
        )
        if change and nbr in mapping:
            changed_connection = True

    ordinary = []
    changes = []
    for phase, stereo in params.stereo_of_atoms.get(atom, ()):
        # Distinguish the candidate, numbered atoms, unassigned atoms and lone pairs.
        labels = {
            a: (mapping.get(a, unassigned), params.colors[a])
            for a in stereo.atoms
            if a is not None
        }
        labels[atom] = (0, params.colors[atom])
        labels[None] = (unassigned + 1, -1)
        form = stereo.canonical_form(labels)
        if phase:
            cls = type(stereo)
            changes.append((phase, cls.__module__, cls.__qualname__, form))
        else:
            ordinary.append(form)

    return (
        params.atom_types[atom] == 1,
        not changed_connection,
        params.atom_color_frequency[atom],
        -len(neighbors),
        sorted(neighbors),
        sorted(changes),
        sorted(ordinary),
        params.colors[atom],
    )


def _graph_certificate(params: _Parameters, mapping: Mapping[AtomId, int]) -> _Label:
    """Encode the numbered graph exactly, including stereo sites and phases."""
    atoms = []
    for atom, nbrs in params.nbrhds.items():
        neighbors = sorted(
            (mapping[nbr], params.bond_changes.get(frozenset((atom, nbr)), ""))
            for nbr in nbrs
        )
        atoms.append(
            (mapping[atom], params.atom_types[atom], params.colors[atom], neighbors)
        )

    labels = {**mapping, None: 0}
    records = []
    for site, phase, stereo in params.stereo:
        if isinstance(site, frozenset):
            key = ("bond", tuple(sorted(mapping[a] for a in site)))
        else:
            key = ("atom", (mapping[site],))
        cls = type(stereo)
        records.append(
            (
                phase,
                key,
                cls.__module__,
                cls.__qualname__,
                stereo.canonical_form(labels),
            )
        )
    return sorted(atoms), sorted(records)


@dataclass
class _CanonState:
    prune_automorphisms: bool = True
    automorphisms: list[dict[AtomId, AtomId]] = field(default_factory=list)
    best_mapping: dict[AtomId, int] = field(default_factory=dict)
    best_labels: list[_Label] = field(default_factory=list)
    best_certificate: _Label = ()
    current_mapping: dict[AtomId, int] = field(default_factory=dict)
    current_labels: list[_Label] = field(default_factory=list)
    frontier: set[AtomId] = field(default_factory=set)
    queue: list[set[AtomId]] = field(default_factory=list)
    explored: list[set[AtomId]] = field(default_factory=list)


def _record_leaf(params: _Parameters, state: _CanonState) -> None:
    certificate = _graph_certificate(params, state.current_mapping)
    if state.prune_automorphisms and certificate == state.best_certificate:
        # Both dictionaries are in numbering order. Equal certificates prove
        # that pairing atoms at corresponding positions is an automorphism.
        state.automorphisms.append(
            dict(zip(state.best_mapping, state.current_mapping, strict=True))
        )
    if not state.best_labels or (state.current_labels, certificate) < (
        state.best_labels,
        state.best_certificate,
    ):
        state.best_mapping = state.current_mapping.copy()
        state.best_labels = state.current_labels.copy()
        state.best_certificate = certificate


def _prune_orbits(state: _CanonState) -> None:
    """Revisit sibling equivalence after each child reveals new symmetries."""
    if state.queue[-1] and state.explored[-1] and state.automorphisms:
        state.queue[-1] -= stabilizer_orbit(
            state.explored[-1], state.automorphisms, state.current_mapping
        )


def _update_queue(params: _Parameters, state: _CanonState) -> None:
    """Keep the least next label unless its prefix already loses to the best."""
    mapping = state.current_mapping
    frontier = state.frontier or (params.nbrhds.keys() - mapping.keys())
    for group in (params.active_atoms, params.stereo_change_atoms):
        remaining = group - mapping.keys()
        if remaining:
            frontier = frontier & remaining or remaining
            break

    labels = {a: _candidate_label(a, params, mapping) for a in frontier}
    best = min(labels.values(), default=())
    state.current_labels.append(best)
    candidates = set()
    if (
        not state.best_labels
        or state.current_labels <= state.best_labels[: len(mapping) + 1]
    ):
        candidates = {a for a, label in labels.items() if label == best}
    state.queue.append(candidates)
    state.explored.append(set())
    if len(mapping) == len(params.nbrhds):
        _record_leaf(params, state)


def _search(params: _Parameters, *, prune_automorphisms: bool = True) -> _CanonState:
    state = _CanonState(prune_automorphisms=prune_automorphisms)
    mapping = state.current_mapping
    _update_queue(params, state)
    while state.queue:
        if prune_automorphisms:
            _prune_orbits(state)
        if state.queue[-1]:
            atom = state.queue[-1].pop()
            state.explored[-1].add(atom)
            mapping[atom] = len(mapping) + 1
            state.frontier.discard(atom)
            state.frontier.update(params.nbrhds[atom] - mapping.keys())
            _update_queue(params, state)
            continue

        state.queue.pop()
        state.explored.pop()
        state.current_labels.pop()
        if mapping:
            atom, _ = mapping.popitem()
            # Only the removed atom and its neighbors can change frontier status.
            for nbr in params.nbrhds[atom]:
                if mapping.keys().isdisjoint(params.nbrhds[nbr]):
                    state.frontier.discard(nbr)
            if not mapping.keys().isdisjoint(params.nbrhds[atom]):
                state.frontier.add(atom)
    return state


def canon_atom_num(
    g: MolGraph, *, prune_automorphisms: bool = True
) -> Mapping[AtomId, int]:
    """Assign canonical numbers from 1 using connectivity and stored stereo.

    Finish the current component first, preferring heavy atoms. Reactions
    prioritize endpoints of formed or broken bonds, then other atoms in
    stereo changes, across all components. Equal numbered graphs allow
    equivalent branches to be skipped when pruning is enabled.
    """
    return _search(_initialize(g), prune_automorphisms=prune_automorphisms).best_mapping
