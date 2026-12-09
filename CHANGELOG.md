# Changelog


## [unreleased]

- Add `includes()` for stereo configuration matching and preserve connectivity in equality.
- Fix mirror and isomer generation, preserve fixed stereo, and add enantiomer grouping.
- Enumerate rigid-bond arrangements from internal rotations.
- Name parity types, use integer permutation indices, and use `None` for absent inversion.
- Rely on `Final` typing for stereodescriptor fields and remove runtime write guards.
- Defer stereodescriptor `canonical_form()` to the canonicalization PR.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
