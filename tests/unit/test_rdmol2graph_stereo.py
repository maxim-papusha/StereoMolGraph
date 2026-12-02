"""Preserve RDKit double-bond geometry relative to its reference atoms."""

import pytest
from rdkit import Chem

from stereomolgraph import StereoMolGraph
from stereomolgraph.stereodescriptors import PlanarBond


@pytest.mark.parametrize(
    "smiles,stereo",
    [("F/C=C/F", Chem.BondStereo.STEREOTRANS),
     ("F/C=C\\F", Chem.BondStereo.STEREOCIS)],
)
def test_cis_trans_input_preserves_double_bond_configuration(smiles, stereo):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    expected = StereoMolGraph.from_rdmol(molecule, stereo_complete=True)
    bond = next(b for b in molecule.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
    bond.SetStereo(stereo)
    actual = StereoMolGraph.from_rdmol(molecule, stereo_complete=True)
    assert len(actual.bond_stereo) == 1
    descriptor = next(iter(actual.bond_stereo.values()))
    assert isinstance(descriptor, PlanarBond) and descriptor.parity == 0
    assert descriptor.canonical_form() == next(iter(expected.bond_stereo.values())).canonical_form()


def test_cis_trans_configuration_tracks_reference_substituents():
    molecule = Chem.AddHs(Chem.MolFromSmiles("F/C(Cl)=C(Br)/I"))
    bond = next(b for b in molecule.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
    bond.SetStereo(Chem.BondStereo.STEREOCIS)
    first = StereoMolGraph.from_rdmol(molecule, stereo_complete=True)
    begin_ref, end_ref = bond.GetStereoAtoms()
    alternate = next(
        atom.GetIdx() for atom in bond.GetBeginAtom().GetNeighbors()
        if atom.GetIdx() not in (begin_ref, bond.GetEndAtomIdx())
    )
    # Changing one reference substituent also reverses cis/trans terminology.
    bond.SetStereoAtoms(alternate, end_ref)
    bond.SetStereo(Chem.BondStereo.STEREOTRANS)
    second = StereoMolGraph.from_rdmol(molecule, stereo_complete=True)
    assert next(iter(first.bond_stereo.values())).canonical_form() == next(iter(second.bond_stereo.values())).canonical_form()
