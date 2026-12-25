from __future__ import annotations

import warnings
from collections import Counter, defaultdict
from collections.abc import Mapping
from typing import TYPE_CHECKING, Literal, NamedTuple

from stereomolgraph.algorithms.circular import label_hash

if TYPE_CHECKING:
    from collections.abc import Callable, Hashable, Iterable, Iterator
    from typing import TypeVar

    import numpy as np

    from stereomolgraph.graphs import AtomId, Bond, MolGraph
    from stereomolgraph.graphs.crg import Change
    from stereomolgraph.stereodescriptors import Stereo

    _AtomLabels = tuple[
        np.ndarray[tuple[int], np.dtype[np.int64]],
        np.ndarray[tuple[int], np.dtype[np.int64]],
    ]
    _StereoIndex = dict[AtomId, list[tuple[Change | None, Stereo]]]
    _Feasibility = Callable[[AtomId, AtomId, "_State", "_Parameters"], bool]

    KT = TypeVar("KT", bound=Hashable, covariant=True)
    VT = TypeVar("VT", bound=Hashable, covariant=True)


_StereoMode = Literal["ignore", "exact", "includes"]


class _Parameters(NamedTuple):
    """
    Parameters of the algorithm.
    :ivar induced: Whether mapped non-bonds must be preserved
    :ivar g1_nbrhd: Neighborhood of the first graph
    :ivar g2_nbrhd: Neighborhood of the second graph
    :ivar g1_labels: Labels of the first graph
    :ivar g2_labels: Labels of the second graph
    :ivar nodes_of_g1Labels: Nodes of the first graph grouped by labels
    :ivar nodes_of_g2Labels: Nodes of the second graph grouped by labels
    :ivar g1_degree: Degree of the first graph
    :ivar g2_nodes_of_degree: Nodes of the second graph grouped by degree
    :ivar g1_stereo: Stereochemistry of the first graph
    :ivar g2_stereo: Stereochemistry of the second graph
    :ivar stereo: Comparison mode for fully mapped descriptors
    :ivar g1_bond_changes: Changed bonds of the first graph
    :ivar g2_bond_changes: Changed bonds of the second graph
    """

    # Neighborhood
    g1_nbrhd: Mapping[AtomId, frozenset[AtomId]]
    g2_nbrhd: Mapping[AtomId, frozenset[AtomId]]
    # atomid: label
    g1_labels: Mapping[AtomId, np.int64]
    g2_labels: Mapping[AtomId, np.int64]
    # label: set of atomids
    nodes_of_g1Labels: Mapping[np.int64, set[AtomId]]
    nodes_of_g2Labels: Mapping[np.int64, set[AtomId]]
    # degree: set of atomids
    g1_degree: Mapping[AtomId, int]
    g2_nodes_of_degree: Mapping[int, set[AtomId]]
    g1_stereo: _StereoIndex
    g2_stereo: _StereoIndex
    stereo: _StereoMode
    g1_bond_changes: Mapping[Bond, Change]
    g2_bond_changes: Mapping[Bond, Change]
    induced: bool


class _State(NamedTuple):
    """
    State of the algorithm.

    :ivar mapping:
    :ivar inverted_mapping:
    :ivar frontier1: neighbors of mapped atoms in g1
    :ivar external1: atoms not in mapping and not in frontier1
    :ivar frontier2: neighbors of mapped atoms in g2
    :ivar external2: atoms not in mapping and not in frontier2
    """

    mapping: dict[AtomId, AtomId]
    inverted_mapping: dict[AtomId, AtomId]

    frontier1: set[AtomId]
    "neighbors of mapped atoms in g1"
    external1: set[AtomId]
    "atoms not in mapping and not in frontier1"

    frontier2: set[AtomId]
    "neighbors of mapped atoms in g2"
    external2: set[AtomId]
    "atoms not in mapping and not in frontier2"


def _group_keys_by_value(many_to_one: Mapping[KT, VT]) -> dict[VT, set[KT]]:
    """Inverts a many-to-one mapping to create a one-to-many mapping.

    Converts a dictionary where multiple keys may point to the same value
    into a dictionary where each original value maps to a set of all original
    keys.

    >>> _group_keys_by_value({"a": 1, "b": 1, "c": 2, "d": 3, "e": 3})
    {1: {'a', 'b'}, 2: {'c'}, 3: {'e', 'd'}}

    :param many_to_one: Dictionary to invert
    :return: Inverted dictionary where each value maps to a set of keys
    """
    inverted: defaultdict[VT, set[KT]] = defaultdict(set)
    for key, value in many_to_one.items():
        inverted[value].add(key)
    return dict(inverted)


def _bfs_layers(
    neighbor_dict: Mapping[AtomId, Iterable[AtomId]],
    sources: Iterable[AtomId] | AtomId,
) -> Iterator[list[AtomId]]:
    """
    Generates layers of the graph starting from the source atoms.
    Each layer contains all nodes that are at the same distance from the
    sources.
    The first layer contains the sources.

    :param neighbor_dict: Dictionary of neighbors for each atom
    :param sources: Sources to start from
    """
    if isinstance(sources, int):
        sources = [sources]

    current_layer = list(sources)
    visited = set(sources)

    if any(source not in neighbor_dict for source in current_layer):
        raise ValueError("Source atom not in molecule")

    # this is basically BFS, except that the current layer only stores the
    # nodes at same distance from sources at each iteration
    while current_layer:
        yield current_layer
        next_layer: list[AtomId] = []
        for node in current_layer:
            for child in neighbor_dict[node]:
                if child not in visited:
                    visited.add(child)
                    next_layer.append(child)
        current_layer = next_layer


def _bond_changes(graph: MolGraph) -> dict[Bond, Change]:
    return {
        bond: attrs["reaction"]
        for bond, attrs in graph.bonds_with_attributes.items()
        if "reaction" in attrs
    }


def _index_stereo(graph: MolGraph, stereo_change: bool) -> _StereoIndex:
    """Index static and stage-specific descriptors by their real atoms."""
    from stereomolgraph.graphs import StereoCondensedReactionGraph, StereoMolGraph

    if not isinstance(graph, StereoMolGraph):
        raise TypeError("Stereo matching requires stereo graphs.")

    index: _StereoIndex = {}

    def add(descriptor: Stereo, stage: Change | None = None) -> None:
        for atom in descriptor.atoms:
            if atom is None:
                continue
            if atom not in graph.atoms:
                raise ValueError(f"Stereo descriptor references missing atom {atom}.")
            index.setdefault(atom, []).append((stage, descriptor))

    for descriptor in graph.stereo.values():
        add(descriptor)
    if stereo_change:
        if not isinstance(graph, StereoCondensedReactionGraph):
            raise TypeError("Stereo changes require stereo reaction graphs.")
        for changes in (graph.atom_stereo_changes, graph.bond_stereo_changes):
            for stages in changes.values():
                for stage, descriptor in stages.items():
                    if descriptor is not None:
                        add(descriptor, stage)
    return index


def _initialize(
    g1: MolGraph,
    g2: MolGraph,
    atom_labels: _AtomLabels | None,
    stereo: _StereoMode,
    stereo_change: bool,
    bond_change: bool,
    *,
    induced: bool = True,
) -> tuple[_Parameters, _State] | None:
    if stereo_change and stereo == "ignore":
        raise ValueError("Stereo changes require stereo matching.")

    if atom_labels is None:
        labels1, labels2 = label_hash(g1), label_hash(g2)
    else:
        labels1, labels2 = atom_labels
        if len(labels1) != len(g1) or len(labels2) != len(g2):
            raise ValueError("atom_labels must contain one label for each atom.")
    g1_labels = dict(zip(g1.atoms, labels1, strict=True))
    g2_labels = dict(zip(g2.atoms, labels2, strict=True))
    if not Counter(g1_labels.values()) <= Counter(g2_labels.values()):
        return None

    g1_nbrhd, g2_nbrhd = g1.neighbors, g2.neighbors
    g1_degree = {a: len(n) for a, n in g1_nbrhd.items()}
    g2_degree = {a: len(n) for a, n in g2_nbrhd.items()}
    # Equal-sized induced matches are bijections, even with directional stereo.
    if (
        induced
        and len(g1) == len(g2)
        and sorted(g1_degree.values()) != sorted(g2_degree.values())
    ):
        return None

    params = _Parameters(
        g1_nbrhd,
        g2_nbrhd,
        g1_labels,
        g2_labels,
        _group_keys_by_value(g1_labels),
        _group_keys_by_value(g2_labels),
        g1_degree,
        _group_keys_by_value(g2_degree),
        _index_stereo(g1, stereo_change) if stereo != "ignore" else {},
        _index_stereo(g2, stereo_change) if stereo != "ignore" else {},
        stereo,
        _bond_changes(g1) if bond_change else {},
        _bond_changes(g2) if bond_change else {},
        induced,
    )
    state = _State({}, {}, set(), set(g1_nbrhd), set(), set(g2_nbrhd))
    return params, state


def vf2pp_all_isomorphisms(
    g1: MolGraph,
    g2: MolGraph,
    atom_labels: _AtomLabels | None = None,
    stereo: bool = False,
    stereo_change: bool = False,
    subgraph: bool | None = None,
    *,
    bond_change: bool = False,
) -> Iterator[dict[AtomId, AtomId]]:
    r"""Find all isomorphisms between two graphs :cite:`papusha2026stereomolgraph`.

    :param g1: First graph
    :param g2: Second graph
    :param atom_labels: Precomputed labels in each graph's atom order, replacing
                        the default atom types. Encode any extra atom properties
                        in the label hashes.
    :param stereo: Require exact equality of mapped stereodescriptors.
    :param stereo_change: Compare stereo changes at each reaction stage.
    :param subgraph: Deprecated. Use :func:`vf2pp_all_subgraph_matches` instead.
    :param bond_change: Require mapped bonds to agree on their reaction changes
                        independently of atom labels and stereo. Reaction graph
                        equality enables this automatically.
    :return: An iterator of all isomorphisms, where each isomorphism is represented as a
             dictionary mapping atom ids of g1 to atom ids of g2.
    """
    if subgraph is not None:
        warnings.warn(
            "The subgraph argument is deprecated. Use vf2pp_all_subgraph_matches "
            "for induced subgraphs.",
            DeprecationWarning,
            stacklevel=2,
        )
        if subgraph:
            yield from vf2pp_all_subgraph_matches(
                g1,
                g2,
                atom_labels,
                stereo="includes" if stereo else "ignore",
                stereo_change=stereo_change,
                bond_change=bond_change,
            )
            return

    if len(g1) != len(g2):
        return
    initial = _initialize(
        g1, g2, atom_labels, "exact" if stereo else "ignore", stereo_change, bond_change
    )
    if initial is not None:
        yield from _vf2pp_search(*initial, _find_candidates, _graph_feasibility)


def vf2pp_all_subgraph_matches(
    pattern: MolGraph,
    target: MolGraph,
    atom_labels: _AtomLabels | None = None,
    *,
    induced: bool = True,
    stereo: _StereoMode = "ignore",
    stereo_change: bool = False,
    bond_change: bool = False,
) -> Iterator[dict[AtomId, AtomId]]:
    """Yield injective mappings from pattern to target preserving pattern bonds.

    Both modes allow additional neighbors outside the match.

    :param pattern: Graph whose atoms must all be mapped.
    :param target: Graph to search.
    :param atom_labels: Labels in pattern and target atom order, replacing atom types.
    :param induced: Require non-bonds to be preserved too (default). Set to
        False to allow additional bonds between mapped atoms.
    :param stereo: ``"ignore"`` skips stereo. ``"exact"`` requires equality of all
        fully mapped descriptors. ``"includes"`` applies each pattern descriptor's
        ``includes()`` method and allows extra target descriptors.
    :param stereo_change: Apply the stereo mode to changes at each reaction stage.
    :param bond_change: Require equal reaction labels on mapped bonds.
    """
    if stereo not in ("ignore", "exact", "includes"):
        raise ValueError("stereo must be 'ignore', 'exact' or 'includes'.")
    if len(pattern) > len(target):
        return
    initial = _initialize(
        pattern,
        target,
        atom_labels,
        stereo,
        stereo_change,
        bond_change,
        induced=induced,
    )
    if initial is not None:
        yield from _vf2pp_search(
            *initial, _find_subgraph_candidates, _subgraph_feasibility
        )


def vf2pp_all_subgraph_isomorphisms(
    pattern: MolGraph,
    target: MolGraph,
    atom_labels: _AtomLabels | None = None,
    *,
    stereo: _StereoMode = "ignore",
    stereo_change: bool = False,
    bond_change: bool = False,
) -> Iterator[dict[AtomId, AtomId]]:
    """Map pattern to target, preserving both bonds and non-bonds.

    Equivalent to :func:`vf2pp_all_subgraph_matches` with ``induced=True``.
    """
    return vf2pp_all_subgraph_matches(
        pattern,
        target,
        atom_labels,
        induced=True,
        stereo=stereo,
        stereo_change=stereo_change,
        bond_change=bond_change,
    )


def vf2pp_all_monomorphisms(
    pattern: MolGraph,
    target: MolGraph,
    atom_labels: _AtomLabels | None = None,
    *,
    stereo: _StereoMode = "ignore",
    stereo_change: bool = False,
    bond_change: bool = False,
) -> Iterator[dict[AtomId, AtomId]]:
    """Map pattern to target, allowing extra bonds between mapped atoms.

    Equivalent to :func:`vf2pp_all_subgraph_matches` with ``induced=False``.
    """
    return vf2pp_all_subgraph_matches(
        pattern,
        target,
        atom_labels,
        induced=False,
        stereo=stereo,
        stereo_change=stereo_change,
        bond_change=bond_change,
    )


def _vf2pp_search(
    params: _Parameters,
    state: _State,
    find_candidates: Callable[[AtomId, _State, _Parameters], set[AtomId]],
    feasibility: _Feasibility,
) -> Iterator[dict[AtomId, AtomId]]:
    """Backtrack over candidate mappings using the selected topology checks."""
    if not params.g1_nbrhd:
        yield {}
        return

    checks = [feasibility]
    if params.g1_bond_changes or params.g2_bond_changes:
        checks.append(_bond_change_feasibility)
    if params.g1_stereo or params.g2_stereo:
        checks.append(_stereo_feasibility)

    revert_state = _revert_state
    update_state = _update_state
    # to avoid overhead
    mapping = state.mapping
    inverted_mapping = state.inverted_mapping
    termination_length = len(params.g1_nbrhd)

    # Initialize the stack
    node_order: list[AtomId] = _matching_order(params)
    candidates: set[AtomId] = find_candidates(node_order[0], state, params)

    stack: list[tuple[AtomId, set[AtomId]]] = []
    stack.append((node_order[0], candidates))

    # Index of the node from the order, currently being examined
    matching_atom_index = 1

    while stack:
        matching_atom, candidates = stack[-1]
        candidate = candidates.pop() if candidates else None
        if candidate is None:
            # If no remaining candidates, return to a previous state,
            # and follow another branch
            stack.pop()
            matching_atom_index -= 1
            if stack:
                # Pop the previously added u-v pair, and look for
                # a different candidate _v for u
                last_atom1, _ = stack[-1]
                last_atom2 = mapping.pop(last_atom1)
                inverted_mapping.pop(last_atom2)
                revert_state(last_atom1, last_atom2, state, params)
            continue

        mapping[matching_atom] = candidate
        inverted_mapping[candidate] = matching_atom

        if all(check(matching_atom, candidate, state, params) for check in checks):
            if len(mapping) == termination_length:
                yield mapping.copy()
                mapping.pop(matching_atom)
                inverted_mapping.pop(candidate)
                continue

            update_state(matching_atom, candidate, state, params)
            # Append the next node and its candidates to the stack
            matching_atom = node_order[matching_atom_index]
            candidates = find_candidates(matching_atom, state, params)
            stack.append((matching_atom, candidates))
            matching_atom_index += 1

        else:
            mapping.pop(matching_atom)
            inverted_mapping.pop(candidate)


def _bond_change_feasibility(
    u: AtomId, v: AtomId, state: _State, params: _Parameters
) -> bool:
    """Compare bonds to mapped neighbors. Missing changes mean unchanged bonds."""
    for n in params.g1_nbrhd[u]:
        if n not in state.mapping:
            continue
        m = state.mapping[n]
        if m not in params.g2_nbrhd[v]:
            return False
        bond1, bond2 = frozenset((u, n)), frozenset((v, m))
        if params.g1_bond_changes.get(bond1) != params.g2_bond_changes.get(bond2):
            return False
    return True


def _graph_feasibility(u: AtomId, v: AtomId, state: _State, params: _Parameters):
    g1_nbrhd, g2_nbrhd, g1_labels, g2_labels, *_ = params
    _, _, frontier1, external1, frontier2, external2 = state

    t1_labels: list[int] = []
    t2_labels: list[int] = []
    t1_tilde_labels: list[int] = []
    t2_tilde_labels: list[int] = []

    for n in g1_nbrhd[u]:
        if n in external1:
            t1_tilde_labels.append(g1_labels[n])
        elif n in frontier1:
            t1_labels.append(g1_labels[n])

    for n in g2_nbrhd[v]:
        if n in external2:
            t2_tilde_labels.append(g2_labels[n])
        elif n in frontier2:
            t2_labels.append(g2_labels[n])

    t1_labels.sort()
    t2_labels.sort()

    if t1_labels != t2_labels:
        return False

    t1_tilde_labels.sort()
    t2_tilde_labels.sort()

    if t1_tilde_labels != t2_tilde_labels:
        return False

    return True


def _subgraph_feasibility(
    u: AtomId, v: AtomId, state: _State, params: _Parameters
) -> bool:
    g1_nbrhd, g2_nbrhd, g1_labels, g2_labels, *_ = params
    mapping, inverted_mapping, frontier1, external1, frontier2, external2 = state

    required, available = g1_nbrhd[u], g2_nbrhd[v]
    if len(required) > len(available):
        return False

    if params.induced:
        # Only atoms outside the image can account for extra target neighbors.
        if len(available) - len(required) > len(g2_nbrhd) - len(g1_nbrhd):
            return False
        if {mapping[n] for n in required if n in mapping} != {
            n for n in available if n in inverted_mapping
        }:
            return False
    elif u in required and v not in available:
        # Candidate selection already checks bonds to previously mapped atoms.
        return False

    # Frontier neighbors must map to frontier neighbors in both modes.
    needed = Counter(g1_labels[n] for n in required if n in frontier1)
    offered = Counter(g2_labels[n] for n in available if n in frontier2)
    if not needed <= offered:
        return False

    # Extra edges can put an external pattern neighbor on the target frontier.
    # In that case compare total demand with all available neighbors.
    if params.induced:
        return Counter(g1_labels[n] for n in required if n in external1) <= Counter(
            g2_labels[n] for n in available if n in external2
        )
    needed.update(g1_labels[n] for n in required if n in external1)
    offered.update(g2_labels[n] for n in available if n in external2)
    return needed <= offered


def _stereo_feasibility(
    u: AtomId, v: AtomId, state: _State, params: _Parameters
) -> bool:
    # Check each descriptor when its last real atom enters the mapping.
    required = [
        (
            stage,
            type(s)(
                tuple(state.mapping[a] if a is not None else None for a in s.atoms),
                s.parity,
            ),
        )
        for stage, s in params.g1_stereo.get(u, ())
        if all(a is None or a in state.mapping for a in s.atoms)
    ]
    candidates = [
        (stage, s)
        for stage, s in params.g2_stereo.get(v, ())
        if all(a is None or a in state.inverted_mapping for a in s.atoms)
    ]
    if params.stereo == "includes":
        return all(
            any(stage == other_stage and s.includes(t) for other_stage, t in candidates)
            for stage, s in required
        )
    return len(required) == len(candidates) and all(
        item in candidates for item in required
    )


def _matching_order(params: _Parameters) -> list[AtomId]:
    g1_nbrhd, _, g1_labels, _, _, nodes_of_g2Labels, *_ = params

    V1_unordered = set(g1_labels.keys())
    label_rarity = {label: len(nodes) for label, nodes in nodes_of_g2Labels.items()}
    used_degrees = {node: 0 for node in g1_nbrhd}
    node_order: list[int] = []

    while V1_unordered:
        max_rarity = min(label_rarity[g1_labels[x]] for x in V1_unordered)
        rarest_nodes = [
            n for n in V1_unordered if label_rarity[g1_labels[n]] == max_rarity
        ]
        # Use a key that always returns an int (degree) so max() never
        # receives None values. Previously a dict.get could return None
        # for atoms not present in the neighborhood mapping which made
        # `max` try to compare None values and raised a TypeError.
        max_node: AtomId = max(
            rarest_nodes,
            key=lambda a: len(g1_nbrhd.get(a, ())),
        )
        assert isinstance(max_node, int)
        for dlevel_nodes in _bfs_layers(g1_nbrhd, max_node):
            nodes_to_add = dlevel_nodes.copy()
            while nodes_to_add:
                max_used_degree = max(used_degrees[n] for n in nodes_to_add)
                max_used_degree_nodes = [
                    n for n in nodes_to_add if used_degrees[n] == max_used_degree
                ]
                max_degree = max(len(g1_nbrhd[n]) for n in max_used_degree_nodes)
                max_degree_nodes = [
                    n for n in max_used_degree_nodes if len(g1_nbrhd[n]) == max_degree
                ]
                next_node = min(
                    max_degree_nodes, key=lambda x: label_rarity[g1_labels[x]]
                )

                node_order.append(next_node)
                for node in g1_nbrhd[next_node]:
                    used_degrees[node] += 1

                nodes_to_add.remove(next_node)
                label_rarity[g1_labels[next_node]] -= 1
                V1_unordered.discard(next_node)

    return node_order


def _find_candidates(u: AtomId, state: _State, params: _Parameters) -> set[AtomId]:
    candidates = _find_subgraph_candidates(u, state, params)
    candidates.intersection_update(params.g2_nodes_of_degree[params.g1_degree[u]])
    return candidates


def _find_subgraph_candidates(
    u: AtomId, state: _State, params: _Parameters
) -> set[AtomId]:
    """Find unused atoms with matching labels and all required mapped neighbors."""
    same_label = params.nodes_of_g2Labels[params.g1_labels[u]]
    mapped = [state.mapping[n] for n in params.g1_nbrhd[u] if n in state.mapping]
    if not mapped:
        # Only induced matches forbid edges to earlier components.
        if params.induced:
            return same_label & state.external2
        return same_label.difference(state.inverted_mapping)

    candidates = same_label.intersection(params.g2_nbrhd[mapped[0]])
    for neighbor in mapped[1:]:
        candidates.intersection_update(params.g2_nbrhd[neighbor])
    candidates.difference_update(state.inverted_mapping)
    return candidates


def _update_state(
    new_atom1: AtomId, new_atom2: AtomId, state: _State, params: _Parameters
) -> None:
    g1_nbrhd, g2_nbrhd, *_ = params
    mapping, inverted_mapping, frontier1, external1, frontier2, external2 = state

    unmapped_neighbors1 = {n for n in g1_nbrhd[new_atom1] if n not in mapping}
    frontier1 |= unmapped_neighbors1
    external1 -= unmapped_neighbors1
    frontier1.discard(new_atom1)
    external1.discard(new_atom1)

    unmapped_neighbors2 = {n for n in g2_nbrhd[new_atom2] if n not in inverted_mapping}
    frontier2 |= unmapped_neighbors2
    external2 -= unmapped_neighbors2
    frontier2.discard(new_atom2)
    external2.discard(new_atom2)

    return


def _revert_state(
    last_atom1: AtomId, last_atom2: AtomId, state: _State, params: _Parameters
) -> None:
    # If the node we want to remove from the mapping, has at least one
    # covered neighbor, add it to frontier1.
    g1_nbrhd, g2_nbrhd, *_ = params
    mapping, inverted_mapping, frontier1, external1, frontier2, external2 = state

    has_covered_neighbor = False
    for neighbor in g1_nbrhd[last_atom1]:
        if neighbor in mapping:
            # if a neighbor of the excluded node1 is in the mapping,
            # keep node1 in frontier1
            has_covered_neighbor = True
            frontier1.add(last_atom1)
        else:
            # check if its neighbor has another connection with a covered node.
            # If not, only then exclude it from frontier1
            if any(nbr in mapping for nbr in g1_nbrhd[neighbor]):
                continue
            frontier1.discard(neighbor)
            external1.add(neighbor)

    # Case where the node is not present in neither the mapping nor frontier1.
    # By definition, it should belong to external1
    if not has_covered_neighbor:
        external1.add(last_atom1)

    has_covered_neighbor = False
    for neighbor in g2_nbrhd[last_atom2]:
        if neighbor in inverted_mapping:
            has_covered_neighbor = True
            frontier2.add(last_atom2)
        else:
            if any(nbr in inverted_mapping for nbr in g2_nbrhd[neighbor]):
                continue
            frontier2.discard(neighbor)
            external2.add(neighbor)

    if not has_covered_neighbor:
        external2.add(last_atom2)
