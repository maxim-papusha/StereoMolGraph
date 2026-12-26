# Changelog


## [unreleased]

- Add `includes()` for matching undefined stereo.
- Add induced subgraph isomorphisms and monomorphisms with exact or directional stereo matching. Select either mode with `vf2pp_all_subgraph_matches(..., induced=...)`. Deprecate the `subgraph` argument of `vf2pp_all_isomorphisms`.
- Enumerate rigid-bond rotations and group mirror pairs with the descriptor method `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

### Fixed

- Retain complete atom and bond stereo changes when extracting reaction subgraphs.
- Read older experimental JSON files that use `NonRotatableBond` for `RigidBond33`.
- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.
- Preserve bond and stereo changes in reaction graph equality and symmetry (#66).
  Use `bond_change=True` in VF2++ to match formed, broken and fleeting bonds.
- Handle empty graphs and require the same graph type for equality.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
