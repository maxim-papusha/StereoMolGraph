# Changelog


## [unreleased]

- Added allene atom stereochemistry to circular stereo hashing, RDKit molecule
  conversion, and experimental JSON serialization.
- Corrected the previous-shell colors used for bond stereo and the final radius
  returned by stereo fingerprints with hydrogens included and accumulation
  disabled. Previously cached results for these cases may change. Color
  refinement now treats `max_iter=0` as the initial coloring.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
