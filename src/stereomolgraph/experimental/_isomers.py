from __future__ import annotations

from collections.abc import Iterable, Iterator

from typing_extensions import deprecated

from stereomolgraph import AtomId, Bond, StereoCondensedReactionGraph, StereoMolGraph
from stereomolgraph.algorithms import isomers


@deprecated(
    "Use stereomolgraph.algorithms.isomers.generate_stereoisomers. "
    "Invert any explicit enantiomers flag when migrating."
)
def generate_stereoisomers(
    graph: StereoMolGraph,
    enantiomers: bool = False,
    atoms: None | Iterable[AtomId] = None,
    bonds: None | Iterable[Bond] = None,
) -> Iterator[StereoMolGraph]:
    """Legacy API. Set ``enantiomers=True`` to keep one isomer per mirror pair."""
    return isomers.generate_stereoisomers(graph, not enantiomers, atoms, bonds)


@deprecated(
    "Use stereomolgraph.algorithms.isomers.generate_fleeting_stereoisomers. "
    "Invert any explicit enantiomers flag when migrating."
)
def generate_fleeting_stereoisomers(
    graph: StereoCondensedReactionGraph,
    enantiomers: bool = True,
    atoms: None | Iterable[AtomId] = None,
    bonds: None | Iterable[Bond] = None,
) -> Iterator[StereoCondensedReactionGraph]:
    """Legacy API. Set ``enantiomers=False`` to include both compatible mirrors."""
    return isomers.generate_fleeting_stereoisomers(graph, not enantiomers, atoms, bonds)
