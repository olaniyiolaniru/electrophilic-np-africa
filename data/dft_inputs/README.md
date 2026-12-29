# Density-functional reference inputs

One file per structure in the hybrid-functional comparison of `dft_reference_check.py`. Each is a
Jaguar input carrying the keyword block and the Cartesian geometry that produced the
`dft_hartree` column of `../dft_reference_energies.tsv`, which also gives the SMILES, the formal
charge and the atom count for every job identifier used as a file name here.

The geometries are the GFN2-xTB optimised structures of the warhead fragments and their
methanethiolate adducts; nothing is reoptimised at the hybrid level, so these are single points
and the comparison tests the electronic energy rather than the geometry. The keyword block
requests wB97X-D with the 6-31+G\*\* basis and a Poisson-Boltzmann continuum for water, with the
geometry optimiser switched off.

No script reads this directory. It is deposited so that the single points can be repeated in
Jaguar, or the geometries translated into another quantum-chemistry program, without asking the
authors for coordinates.
