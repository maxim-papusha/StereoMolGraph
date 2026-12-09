# Changelog


## [unreleased]

- Add `includes()` for matching undefined stereo.
- Enumerate rigid-bond rotations and add optional mirror grouping to `get_isomers()`.
- Keep parity fixed in `invert()` and rename `inversion` to `INVERSION`.
- Remove `canonical_form()` from stereodescriptors.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs

### Fixed

- Preserve stereogenic sites and ligand attachments in undefined stereo equality. Distinguish undefined stereo from assigned stereo.
- Preserve fixed stereo during isomer generation. Mirror bond stereo and bond stereo changes in `enantiomer()`.
- Preserve atropisomer configuration when exporting to RDKit.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
