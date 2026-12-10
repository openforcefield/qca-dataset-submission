# MLPepper RECAP Optimized Fragments Add Sage Molecules v0.0

### Description

An extension of [MLPepper RECAP Optimized Fragments v1.0](https://github.com/openforcefield/qca-dataset-submission/tree/master/submissions/2024-07-26-MLPepper-RECAP-Optimized-Fragments-v1.0)
with the component molecules of the OpenFF Sage physical property (Evaluator) training and validation sets
(snapshot `targets_4Dec2026`) whose SMILES did not match a molecule in that dataset.
The molecules were identified and prepared in [chrisiacovella/smiles_optimization](https://github.com/chrisiacovella/smiles_optimization)
(commit `f5172175c2`): for each SMILES, a maximum of 5 conformers were generated with the OpenFF toolkit and optimized with the
AIMNet2 model (wb97m-d3) using the ASE BFGS optimizer (fmax 0.05 eV/Å), and the lowest energy conformer was kept per molecule.. Each entry is labeled by the SMILES stored with its record in
[optimized_structures.hdf5](https://github.com/chrisiacovella/smiles_optimization/blob/f5172175c2ef51bc9026834ea3d859e6c94da82c/optimization/optimized_structures/optimized_structures.hdf5)
(sha256 `80b47a53393e513b4a570d9875944f4d64248bd264d1b42e87cca0e8fd47f7fb`).
Connectivity and bond orders were perceived from each geometry with [tmos](https://github.com/openforcefield/tmos),
corrected with the source SMILES, and stereochemistry was assigned from the geometry. Molecules whose geometry no longer
matched the bonding or the defined stereochemistry of their SMILES were removed (none were found).
Two entries, `C=C(C)[C@H]1CC=C(C)CC1` and `C[C@H](O)CN`, have the same fixed-hydrogen InChIKey as molecules in v1.0
(stored there as `C=C(C)C1CC=C(C)CC1` and `CC(O)CN`, without stereochemistry in the SMILES); they were kept.

The same two specifications as MLPepper RECAP Optimized Fragments v1.0 are used: wb97x-d/def2-tzvpp in the gas phase
and with the ddX water implicit solvent model. The aim of the dataset is to provide polarised and gas phase
electrostatic properties which can be used to generate ML models for partial charge prediction; the wavefunction is not
saved, instead we recommend building the ESP from the MBIS atomic multipoles.

### Changelog

- 2026-12-10: Added `2_generate_dataset_add_spec.ipynb` to add cuEST-enabled copies of existing specifications.

### General Information

- Date: 2026-12-09
- Class: OpenFF SinglePoint Dataset
- Purpose: Single point property calculations for charge models, extended to molecules in the OpenFF Sage physical property training and validation sets.
- Dataset Type: singlepoint
- Name: MLPepper RECAP Optimized Fragments Add Sage Molecules v0.0
- Number of unique molecules: 173
- Number of filtered molecules: 0
- Number of Conformers: 173
- Number of conformers (min mean max): 1, 1, 1
- Molecular Weight (min mean max): 32.04, 132.63, 388.04
- Multiplicities: 1
- Set of charges: 0.0
- Enumerated stereoisomers: False
- Enumerated tautomers: False
- Dataset Submitter: Jennifer A. Clark
- Dataset Curator: Chris Iacovella
- Dataset Generator: Chris Iacovella

### QCSubmit generation pipeline

- `generate_dataset.ipynb`: A python notebook which shows how the dataset was prepared from the input HDF5 file.
- `2_generate_dataset_add_spec.ipynb`: A python notebook which adds cuEST-enabled copies of all existing specifications.

### QCSubmit Manifest

- `generate_dataset.ipynb`
- `2_generate_dataset_add_spec.ipynb`
- `environment.yml`: Conda environment file to perform this workflow
- `environment_full.yaml`: All installed packages with versions for successful completion of this workflow
- `scaffold.json.bz2`: A compressed json file of the original target dataset
- `dataset.pdf`: 2D structures of the dataset molecules, labeled with their source SMILES

### Metadata

* Elements: Br, C, Cl, F, H, N, O, P, S
* Spec: wb97x-d/def2-tzvpp
    * program: psi4
    * driver: SinglepointDriver.properties
    * method: wb97x-d
    * basis: def2-tzvpp
    * keywords:
       * maxiter: 200
       * dft_radial_points: 99
       * dft_spherical_points: 590
    * protocols: {'wavefunction': 'none', 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': 'none'}
    * SCF properties:
       * dipole
       * quadrupole
       * lowdin_charges
       * mulliken_charges
       * mbis_charges
       * mayer_indices
       * wiberg_lowdin_indices
       * dipole_polarizabilities
* Spec: wb97x-d/def2-tzvpp/ddx-water
    * program: psi4
    * driver: SinglepointDriver.properties
    * method: wb97x-d
    * basis: def2-tzvpp
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_radii_set: uff
       * ddx_radii_scaling: 1.1
       * dft_radial_points: 99
       * ddx_solvent_epsilon: 78.4
       * dft_spherical_points: 590
    * protocols: {'wavefunction': 'none', 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': 'none'}
    * SCF properties:
       * dipole
       * quadrupole
       * lowdin_charges
       * mulliken_charges
       * mbis_charges
       * mayer_indices
       * wiberg_lowdin_indices
       * dipole_polarizabilities
