# Changelog


## [unreleased]

- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Added optional per-radius atom-set deduplication to circular stereo fingerprints.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
