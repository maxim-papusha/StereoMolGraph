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
    """Generate stereoisomers using the deprecated experimental convention.

    False (default) yields both compatible enantiomers. True yields one
    representative per pair. When migrating to
    :func:`stereomolgraph.algorithms.isomers.generate_stereoisomers`, invert
    any explicit ``enantiomers`` value. An omitted flag can stay omitted.
    """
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
    """Generate fleeting stereoisomers using the deprecated experimental convention.

    True (default) yields one representative per pair. False yields both
    compatible enantiomers. When migrating to
    :func:`stereomolgraph.algorithms.isomers.generate_fleeting_stereoisomers`,
    invert any explicit ``enantiomers`` value. An omitted flag can stay omitted.
    """
    return isomers.generate_fleeting_stereoisomers(graph, not enantiomers, atoms, bonds)
