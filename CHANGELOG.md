# Changelog


## [unreleased]

- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs
- Fix a circular stereo hash collision that could make graph equality raise for
  two-atom molecules such as HCl. Stereo fingerprint values may change for
  graphs containing bonded atoms without defined atom stereo.
- Preserve isotope mass numbers in molecular and reaction graphs and through
  RDKit conversion. Isotopes contribute to graph equality, hashes and symmetry.
- Preserve JSON-compatible atom and bond attributes in graph JSON and continue
  to read older graph payloads.

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
