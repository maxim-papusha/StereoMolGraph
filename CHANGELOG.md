# Changelog


## [unreleased]

- Use `includes()` for stereodescriptor configuration inclusion.
- Preserve fixed stereo and reaction stages during fleeting isomer generation.
- Expose stereodescriptor inversion permutations as `INVERSION`.
- Preserve stereo at non-selected sites when generating molecular stereoisomers.
- Add an enantiomer option to stereodescriptor isomer generation.
- Invert signed stereodescriptors by reordering atoms at fixed parity.
- Mirror bond stereochemistry in molecule and reaction enantiomers.
- Defer stereodescriptor `canonical_form()` to the canonicalization update.
- Generate stereoisomers from the reference arrangement, alternative
  arrangements in ISOMERIZATIONS, and their mirror partners.
- Derive unspecified stereo configurations from each descriptor's isomers and
  symmetry group, preserving the single configuration of rigid bonds.
- added GeometryProtocol definition as a potential external interface.
- added Symmetry numbers of graphs

## [0.0.21b]

### Changed
- Graphs are immutable and hashable after .freeze() and .copy() can create mutable copies.
- JSONHandlar creates frozen graphs by default.

## [0.0.1b]
- Initial release
