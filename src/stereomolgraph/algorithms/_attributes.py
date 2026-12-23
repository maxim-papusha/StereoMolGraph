"""Attribute constraints for VF2++ graph matching."""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from typing import TYPE_CHECKING, Any, TypeVar

import numpy as np

if TYPE_CHECKING:
    from stereomolgraph.graphs import AtomId, MolGraph

    Key = TypeVar("Key")
    AttributeMatch = Callable[[AtomId, AtomId, Mapping[AtomId, AtomId]], bool]


def _selected_attributes(
    items: Mapping[Key, Mapping[str, Any]], names: Collection[str], *required: str
) -> dict[Key, dict[str, Any]]:
    """Keep only atoms or bonds with at least one requested attribute."""
    keys = {names} if isinstance(names, str) else set(names)
    keys.update(required)
    if not keys:
        return {}
    return {
        key: {name: attrs[name] for name in selected}
        for key, attrs in items.items()
        if (selected := keys.intersection(attrs))
    }


def _attributes_equal(
    left: dict[str, Any] | None, right: dict[str, Any] | None
) -> bool:
    if left is None or right is None:
        return left is right
    return left.keys() == right.keys() and all(
        np.array_equal(value, right[name])
        if isinstance(value, np.ndarray) or isinstance(right[name], np.ndarray)
        else value == right[name]
        for name, value in left.items()
    )


def attribute_matcher(
    g1: MolGraph,
    g2: MolGraph,
    atom_attributes: Collection[str],
    bond_attributes: Collection[str],
) -> AttributeMatch | None:
    """Check selected attributes and reaction labels as each atom is mapped."""
    from stereomolgraph.graphs.crg import CondensedReactionGraph

    reaction = isinstance(g1, CondensedReactionGraph) or isinstance(
        g2, CondensedReactionGraph
    )
    if not (reaction or atom_attributes or bond_attributes):
        return None
    required = ("reaction",) if reaction else ()
    atoms1 = _selected_attributes(g1.atoms_with_attributes, atom_attributes)
    atoms2 = _selected_attributes(g2.atoms_with_attributes, atom_attributes)
    bonds1 = _selected_attributes(g1.bonds_with_attributes, bond_attributes, *required)
    bonds2 = _selected_attributes(g2.bonds_with_attributes, bond_attributes, *required)
    if not (atoms1 or atoms2 or bonds1 or bonds2):
        return None

    def match(u: AtomId, v: AtomId, mapping: Mapping[AtomId, AtomId]) -> bool:
        if not _attributes_equal(atoms1.get(u), atoms2.get(v)):
            return False
        if not bonds1 and not bonds2:
            return True
        for n in g1.bonded_to(u):
            if n in mapping:
                bond1 = frozenset((u, n))
                bond2 = frozenset((v, mapping[n]))
                if not _attributes_equal(bonds1.get(bond1), bonds2.get(bond2)):
                    return False
        return True

    return match
