# Changelog


## [unreleased]

- Preserve bond reaction labels in graph and subgraph isomorphism checks (#66).
- Support induced subgraph matching with atom and bond stereo constraints and reaction stereo changes.
- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and group mirror pairs with `get_isomers(enantiomers=True)`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs

### Fixed

- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve fixed stereo during isomer generation, including broken and formed reaction stages.
- Mirror bond stereo and bond stereo changes in `enantiomer()`.
- Preserve atropisomer configuration when exporting to RDKit. Reject inconsistent ligand assignments.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
