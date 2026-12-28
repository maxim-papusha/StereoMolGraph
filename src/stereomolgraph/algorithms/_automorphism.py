"""Orbits under permutations fixing a set of atoms."""

from __future__ import annotations

from collections.abc import Collection, Iterable, Mapping

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from stereomolgraph import AtomId


def stabilizer_orbit(
    seeds: Iterable[AtomId],
    generators: Iterable[Mapping[AtomId, AtomId]],
    fixed: Collection[AtomId] = (),
) -> set[AtomId]:
    """Close the seeds under known permutations fixing each specified atom.

    The selected generators may generate only a subgroup of the stabilizer.
    Its orbits suffice for pruning equivalent siblings in a search tree.
    """
    stabilizing = [perm for perm in generators if all(perm[a] == a for a in fixed)]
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
