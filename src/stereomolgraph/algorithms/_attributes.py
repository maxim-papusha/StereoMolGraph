"""Attribute constraints for VF2++ graph matching."""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from stereomolgraph.algorithms.isomorphism import _Parameters, _State
    from stereomolgraph.graphs import AtomId, MolGraph


def _names(names: Collection[str]) -> set[str]:
    return {names} if isinstance(names, str) else set(names)


def _attributes_equal(
    left: Mapping[str, Any], right: Mapping[str, Any], names: set[str]
) -> bool:
    for name in names:
        if (name in left) != (name in right):
            return False
        a, b = left.get(name), right.get(name)
        if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
            if not np.array_equal(a, b):
                return False
        elif a != b:
            return False
    return True


def attribute_matcher(
    g1: MolGraph,
    g2: MolGraph,
    atom_attributes: Collection[str],
    bond_attributes: Collection[str],
) -> Callable[[AtomId, AtomId, _State, _Parameters], bool] | None:
    """Check selected attributes and reaction labels as each atom is mapped."""
    from stereomolgraph.graphs.crg import CondensedReactionGraph

    atom_keys, bond_keys = _names(atom_attributes), _names(bond_attributes)
    if isinstance(g1, CondensedReactionGraph) or isinstance(g2, CondensedReactionGraph):
        bond_keys.add("reaction")
    if not (atom_keys or bond_keys):
        return None

    atoms1, atoms2 = g1.atoms_with_attributes, g2.atoms_with_attributes
    bonds1, bonds2 = g1.bonds_with_attributes, g2.bonds_with_attributes

    def match(u: AtomId, v: AtomId, state: _State, params: _Parameters) -> bool:
        if atom_keys and not _attributes_equal(atoms1[u], atoms2[v], atom_keys):
            return False
        if not bond_keys:
            return True
        for n in params.g1_nbrhd[u]:
            if n not in state.mapping:
                continue
            left = bonds1[frozenset((u, n))]
            right = bonds2.get(frozenset((v, state.mapping[n])))
            if right is None or not _attributes_equal(left, right, bond_keys):
                return False
        return True

    return match
