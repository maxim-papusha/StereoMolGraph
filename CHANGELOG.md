# Changelog


## [unreleased]

- Preserve bond reaction labels in graph and subgraph isomorphism checks (#66).
- Support induced subgraph matching with atom and bond stereo constraints and reaction stereo changes.
- Add `includes()` for stereo configuration matching and preserve connectivity in equality.
- Fix mirror and isomer generation, preserve fixed stereo, and add enantiomer grouping.
- Enumerate rigid-bond arrangements from internal rotations.
- Use integer permutation indices and `None` for absent inversion. Prevent descriptor attribute deletion.
- Defer stereodescriptor `canonical_form()` to the canonicalization PR.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
