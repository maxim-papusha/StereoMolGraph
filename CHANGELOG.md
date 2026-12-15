# Changelog


## [unreleased]

- Fix the final radius selected by circular fingerprints when all atom centers are included.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Added optional per-radius atom-set deduplication to 1-WL and stereo circular fingerprints.
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
