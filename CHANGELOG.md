# Changelog


## [unreleased]

- Move stereoisomer generation to `stereomolgraph.algorithms.isomers`. When migrating from `experimental`, flip any explicit `enantiomers` flag.
- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and group mirror pairs with the descriptor method `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

### Fixed

- Read older experimental JSON files that use `NonRotatableBond` for `RigidBond33`.
- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve fixed stereo during generation. Mirror bond stereo and reaction stages in `enantiomer()`.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
