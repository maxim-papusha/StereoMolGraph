"""Automorphism generators and pointwise stabilizer orbits."""

from __future__ import annotations

from collections.abc import Collection, Iterable, Iterator, Mapping

import numpy as np

from stereomolgraph import AtomId, StereoMolGraph
from stereomolgraph.algorithms.isomorphism import (
    _Parameters,
    _State,
    _find_candidates,
    _graph_feasibility,
    _labels_by_atom,
    _sanity_check_and_init,
    _stereo_feasibility,
    _vf2pp_search,
    _wrap_all,
)


def stabilizer_orbit(
    seeds: Iterable[AtomId],
    generators: Iterable[Mapping[AtomId, AtomId]],
    fixed: Collection[AtomId] = (),
) -> set[AtomId]:
    """Close the seeds under known permutations fixing each specified atom.

    The selected generators may generate only a subgroup of the stabilizer.
    Its orbits suffice for pruning equivalent siblings in a search tree.
    """
    stabilizing = [
        perm for perm in generators if not fixed or all(perm[a] == a for a in fixed)
    ]
    orbit = set(seeds)
    pending = list(orbit)
    while pending:
        atom = pending.pop()
        for perm in stabilizing:
            image = perm[atom]
            if image not in orbit:
                orbit.add(image)
                pending.append(image)
    return orbit


def group_order(generators: Iterable[dict[AtomId, AtomId]]) -> int:
    """Multiply stabilizer orbit sizes along the VF2++ matching order.

    The search yields strong generators, so after fixing each successive
    atom the remaining generators generate its full pointwise stabilizer.
    """
    group = list(generators)
    if not group:
        return 1
    size = 1
    for atom in group[0]:  # Mapping insertion order is the search order.
        if any(perm[atom] != atom for perm in group):
            size *= len(stabilizer_orbit([atom], group))
            group = [perm for perm in group if perm[atom] == atom]
    return size


def automorphism_generators(
    graph: StereoMolGraph,
    *,
    atom_labels: np.ndarray[tuple[int], np.dtype[np.int64]] | None = None,
) -> Iterator[dict[AtomId, AtomId]]:
    """Find strong generators in VF2++ matching order for a stereo graph.

    As in VF2++, graph-ordered labels replace the default atom types.

    Follow the identity first. For each possible first moved atom and image,
    one witness suffices. If g and h both map that atom to the same image,
    g^-1 composed with h fixes it and the preceding atoms. That stabilizer
    was already searched in the identity child.
    """
    labels = None
    if atom_labels is not None:
        by_atom = _labels_by_atom(graph, atom_labels)
        labels = (by_atom, by_atom)
    initialized = _sanity_check_and_init(graph, graph, labels, stereo=True)
    assert initialized is not None
    params, state = initialized
    generators: list[dict[AtomId, AtomId]] = []

    def candidates(
        atom: AtomId, state: _State, params: _Parameters
    ) -> Iterator[AtomId]:
        remaining = _find_candidates(atom, state, params)
        while remaining:
            if atom in remaining:
                target = atom
                remaining.remove(atom)
            else:
                target = remaining.pop()
            previous_count = len(generators)
            yield target
            if not remaining:
                return

            # VF2++ has undone this assignment. Below the first moved atom,
            # backtrack immediately after finding a witness for its image.
            if len(generators) > previous_count and any(
                source != image for source, image in state.mapping.items()
            ):
                return
            if generators:
                # Post-composition must preserve the mapped targets pointwise.
                remaining -= stabilizer_orbit(
                    [target], generators, state.inverted_mapping
                )

    feasibility = _wrap_all(_graph_feasibility, _stereo_feasibility)
    matches = _vf2pp_search(params, state, feasibility, candidates)
    next(matches, None)  # The first leaf is the identity.
    for mapping in matches:
        generators.append(mapping)
        yield mapping
