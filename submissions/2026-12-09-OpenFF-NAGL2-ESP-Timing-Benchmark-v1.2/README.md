# OpenFF NAGL2 ESP Timing Benchmark v1.2

### Description

Single point property calculations on the same ~1000 molecules as 'OpenFF NAGL2 ESP Timing
Benchmark v1.1'. The molecules were sub-sampled from the OpenFF ESP Fragment Conformers v1.0,
OpenFF multi-Br ESP Fragment Conformers v1.1, and OpenFF Iodine Fragment Opt v1.0 datasets.
The dataset is used to benchmark computational cost and the stability of implicit solvation.

Each level of theory is run in vacuum and in ddX ddPCM water (Psi4 defaults: UFF radii x1.1,
lmax 9):
  - PBE0/def2-TZVPP and PBE0/def2-TZVPPD
  - wB97X-D/def2-TZVPP and wB97X-D/def2-TZVPPD
  - B3LYP-D3BJ/DZVP (OpenFF default level of theory)
  - HF/6-31G*
All specifications use Psi4's default DFT integration grid. The ddX settings, all Psi4
defaults, are written explicitly in the keywords. Computed properties: dipole, quadrupole,
Lowdin and Mulliken charges, Mayer and Wiberg-Lowdin bond indices, and dipole polarizabilities
(solvated polarizabilities use the optical dielectric). Wavefunctions are not stored.

Elements: Br, C, Cl, F, H, I, N, O, P, S. Charges: -4 to +2. Molecular weight (min, mean,
max): 58.10, 155.15, 329.81 Da. 1005 unique molecules, 1009 conformers.

In v1.1, about one third of the PBE0/def2-TZVPPD/ddX calculations failed or converged to
unphysical states. The cause was Psi4's ddX interface applying the interior multipole kernel
(d/R)^l to density outside the atomic spheres. This makes the solvation energy unbounded below
when diffuse basis functions are present. v1.2 should only be run with a psi4 version that resolves that issue.

### Changelog

- 2026-12-09 v1.2: All 1009 entries were copied unchanged from 'OpenFF NAGL2 ESP Timing Benchmark v1.1'
  (QCArchive dataset id 395). The v1.1 specifications were replaced with 12 new ones: six levels of theory,
  each in vacuum and in ddX water. Compared with v1.1, the ddX specs set only `ddx_solvent` (no
  `ddx_solvent_epsilon`) and write all other ddX defaults explicitly; no spec stores wavefunctions or uses
  `dft_bs_radius_alpha`. No v1.1 records were removed or modified. Reason: the v1.1 ddX failures were traced
  to a Psi4 bug (see Description), so this version must be computed with a Psi4 build that contains the fix.

### General Information

- Date: 2026-12-09
- Class: SinglepointDataset
- Purpose: Vacuum and ddX water single points of ~1000 diverse molecules at six levels of theory, run with a Psi4 build containing the ddX diffuse-basis fix
- Name: OpenFF NAGL2 ESP Timing Benchmark v1.2
- Short description: Vacuum and ddX water single points of ~1000 diverse molecules at six levels of theory, run with a Psi4 build containing the ddX diffuse-basis fix
- Long description URL: https://github.com/openforcefield/qca-dataset-submission/tree/master/submissions/2026-12-09-OpenFF-NAGL2-ESP-Timing-Benchmark-v1.2
- Tags: openff
- Compute tag: must be a tag served only by workers with the fixed Psi4 (records were submitted with `openff`; see notebook)
- Required Psi4: a version containing the ddX exterior-kernel fix (psi4/psi4#XXXX)
- Provenance: qcportal version recorded in the dataset `provenance`; see `environment_full.yaml`
- Number of unique molecules: 1005
- Number of filtered molecules: 0
- Number of conformers: 1009
- Number of conformers (min, mean, max): 1, 1.004, 2
- Molecular weight (min, mean, max): 58.10, 155.15, 329.81
- Charges: -4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0
- Multiplicities: 1
- Elements: Br, C, Cl, F, H, I, N, O, P, S
- Number of specifications: 12
- Dataset Submitter: jaclark5 (Jennifer A. Clark)
- Dataset Curator: Jennifer A. Clark

### QCSubmit generation pipeline

- `generate_dataset_add_spec.ipynb`: A python notebook that creates the dataset. It copies all entries from 'OpenFF NAGL2 ESP Timing Benchmark v1.1', adds the 12 specifications listed below, and exports the scaffold.

A QCPortal scaffold is used instead of QCSubmit because no molecules are prepared here: all entries
are copied server-side from the existing v1.1 dataset (`copy_entries_from`), so the molecules,
conformers and entry names are guaranteed to be identical to v1.1. Only new specifications are added.

### QCSubmit Manifest

- `README.md`: This file
- `generate_dataset_add_spec.ipynb`
- `environment.yml`: Conda environment file to perform this workflow
- `environment_full.yaml`: All installed packages with versions for successful completion of this workflow
- `scaffold.json.bz2`: A compressed json file of the dataset with all entries and specifications

### Metadata

* Spec: pbe0/def2-TZVPP
    * description: PBE0/def2-TZVPP single point in vacuum
    * program: psi4, method: pbe0, basis: def2-tzvpp, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * maxiter: 200
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
* Spec: pbe0/def2-TZVPP/ddx-water
    * description: PBE0/def2-TZVPP single point in ddX ddPCM water (UFF radii x1.1, lmax 9)
    * program: psi4, method: pbe0, basis: def2-tzvpp, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_lmax: 9
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_n_lebedev: 302
       * ddx_radii_set: uff
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
       * ddx_radii_scaling: 1.1
       * ddx_solute_radial_points: 35
       * ddx_solute_spherical_points: 110
* Spec: pbe0/def2-TZVPPD
    * description: PBE0/def2-TZVPPD single point in vacuum
    * program: psi4, method: pbe0, basis: def2-tzvppd, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * maxiter: 200
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
* Spec: pbe0/def2-TZVPPD/ddx-water
    * description: PBE0/def2-TZVPPD single point in ddX ddPCM water (UFF radii x1.1, lmax 9)
    * program: psi4, method: pbe0, basis: def2-tzvppd, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_lmax: 9
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_n_lebedev: 302
       * ddx_radii_set: uff
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
       * ddx_radii_scaling: 1.1
       * ddx_solute_radial_points: 35
       * ddx_solute_spherical_points: 110
* Spec: wb97x-d/def2-TZVPP
    * description: wB97X-D/def2-TZVPP single point in vacuum
    * program: psi4, method: wb97x-d, basis: def2-tzvpp, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * maxiter: 200
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
* Spec: wb97x-d/def2-TZVPP/ddx-water
    * description: wB97X-D/def2-TZVPP single point in ddX ddPCM water (UFF radii x1.1, lmax 9)
    * program: psi4, method: wb97x-d, basis: def2-tzvpp, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_lmax: 9
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_n_lebedev: 302
       * ddx_radii_set: uff
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
       * ddx_radii_scaling: 1.1
       * ddx_solute_radial_points: 35
       * ddx_solute_spherical_points: 110
* Spec: wb97x-d/def2-TZVPPD
    * description: wB97X-D/def2-TZVPPD single point in vacuum
    * program: psi4, method: wb97x-d, basis: def2-tzvppd, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * maxiter: 200
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
* Spec: wb97x-d/def2-TZVPPD/ddx-water
    * description: wB97X-D/def2-TZVPPD single point in ddX ddPCM water (UFF radii x1.1, lmax 9)
    * program: psi4, method: wb97x-d, basis: def2-tzvppd, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_lmax: 9
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_n_lebedev: 302
       * ddx_radii_set: uff
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
       * ddx_radii_scaling: 1.1
       * ddx_solute_radial_points: 35
       * ddx_solute_spherical_points: 110
* Spec: b3lyp-d3bj/DZVP
    * description: B3LYP-D3BJ/DZVP single point in vacuum
    * program: psi4, method: b3lyp-d3bj, basis: dzvp, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * maxiter: 200
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
* Spec: b3lyp-d3bj/DZVP/ddx-water
    * description: B3LYP-D3BJ/DZVP single point in ddX ddPCM water (UFF radii x1.1, lmax 9)
    * program: psi4, method: b3lyp-d3bj, basis: dzvp, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_lmax: 9
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_n_lebedev: 302
       * ddx_radii_set: uff
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
       * ddx_radii_scaling: 1.1
       * ddx_solute_radial_points: 35
       * ddx_solute_spherical_points: 110
* Spec: hf/6-31G*
    * description: HF/6-31G* single point in vacuum
    * program: psi4, method: hf, basis: 6-31g*, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * maxiter: 200
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
* Spec: hf/6-31G*/ddx-water
    * description: HF/6-31G* single point in ddX ddPCM water (UFF radii x1.1, lmax 9)
    * program: psi4, method: hf, basis: 6-31g*, driver: properties
    * protocols: {'wavefunction': <WavefunctionProtocolEnum.none: 'none'>, 'stdout': True, 'error_correction': {'default_policy': True, 'policies': None}, 'native_files': <NativeFilesProtocolEnum.none: 'none'>}
    * keywords:
       * ddx: True
       * maxiter: 200
       * ddx_lmax: 9
       * ddx_model: pcm
       * ddx_solvent: water
       * ddx_n_lebedev: 302
       * ddx_radii_set: uff
       * function_kwargs: {'properties': ['dipole', 'quadrupole', 'wiberg_lowdin_indices', 'mayer_indices', 'lowdin_charges', 'mulliken_charges', 'dipole_polarizabilities']}
       * ddx_radii_scaling: 1.1
       * ddx_solute_radial_points: 35
       * ddx_solute_spherical_points: 110
