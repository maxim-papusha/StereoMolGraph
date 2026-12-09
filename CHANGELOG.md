# Changelog


## [unreleased]

- Match undefined stereo with `includes()` and preserve ligand attachments in equality.
- Preserve fixed stereo during isomer generation, enumerate rigid-bond rotations, and support grouping mirror pairs.
- Keep parity fixed in `invert()` and expose the mirror permutation as `INVERSION`.
- Mark descriptor fields as `Final` and remove runtime write guards and `canonical_form()`.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
