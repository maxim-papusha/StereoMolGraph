# Changelog


## [unreleased]

- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.
- Added optional per-radius atom-set deduplication to 1-WL and stereo circular fingerprints.
- Fixed the final radius used by both fingerprints with `include_hydrogens=True` and `accumulate=False`.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
