# Reactive environments of natural products, and a reusable thiol-reactivity layer

Archived release: https://doi.org/10.5281/zenodo.23168309 (always the newest version)

Code and data for two things: a measurement of how thiol-reactive chemistry is distributed
across chemical space, and a calibrated reactivity layer over the structure that measurement
reveals.

One 22-pattern motif library and one site enumeration are applied unchanged to 695,129 records
of COCONUT and to a size-matched sample of 695,130 bioactive structures from ChEMBL release 37.
Natural products carry 2.94 times the conjugated-carbonyl site density, 2.41 times after
normalising for molecular size, and the excess is motif-specific rather than general. At the
level of the local environment the two chemistries occupy radius-2 vocabularies that share
3,532 environments out of their combined content, a Jaccard index of 0.131, and those shared
environments carry 69 per cent and 60 per cent of the reacting sites in the two collections.
The overlap holds under depth-matched rarefaction and under abundance filtering at every
threshold tested; the vocabulary sizes depend on sampling depth and are reported as such.

Because two sites that share an environment share the computed energy, a quantitative layer
over that structure costs what the environments cost and not what the compounds cost: the 662
environments computed here already annotate 79,947 of 203,833 natural-product reacting sites,
121 sites for every calculation performed.

The layer is demonstrated on the African Natural Products Database (ANPDB), where a 22-pattern
screen identifies 3,414 motif-bearing structures among 11,424 records and local-fragment
methanethiolate-addition energies are calibrated against 36 literature GSH rate constants.
Every released estimate carries its prediction interval, its applicability status and three
fragment-fidelity diagnostics, which together define a 205-structure enone applicability domain
and a 41-structure fidelity-clean tier within it. The transfer prediction the vocabulary
comparison implies is tested against measured cysteine-peptide depletion.

## Reproducing the offline analysis with one command

    python reproduce_all.py

That runs the offline stages in order and compares each table they regenerate with its
deposited counterpart, reporting the column order, the text fields and the largest numerical
difference for each. It needs neither xTB nor network access.

Four things it does not cover, and the scripts that do:

- the quantum energies, which need xTB: `compute_fragment_energies.py`
- the alternative-method recomputation and the approach-coordinate scans, which also need xTB:
  `method_sensitivity.py` and `barrier_probe.py`
- every table derived from the two whole collections, which need the COCONUT and ChEMBL
  releases and are too large to deposit: `coconut_extension.py`, `vocabulary_comparison.py`,
  `vocabulary_depth_control.py`, `size_normalised_density.py` and
  `motif_enrichment_intervals.py`. Both collections are identified by name, by SHA-256 and by a
  record-identifier manifest, so either arm can be rebuilt exactly; see
  `chembl_arm_manifest.py` and `coconut_arm_manifest.py`.
- the transfer benchmark, which needs the published measured set: `sensitisation_benchmark.py`

The driver's closing report names the tables it compared rather than claiming the analysis, and
writes `out/reproduction_coverage.tsv` listing the stages it ran and the tables it checked, so
the counts quoted in the article can be read from a deposited table.

## Scripts
Each script reads the tables in `data/` and writes its outputs to `out/`. They can be run
individually in any order; `reproduce_all.py` simply runs them all and checks the result.

- `annotate_motifs.py` - reapply the 22-pattern motif library to the standardized
  structures and reproduce the motif inventory, source-family prevalence, property
  contrasts, and boundary/challenge tests. Chemical exclusions are read from
  `data/exclusion_rules.tsv`, which is the single declaration of each rule.
- `compute_fragment_energies.py` - build the radius-2 fragment and enolate adduct for each
  mapped site and compute the three-start GFN2-xTB/ALPB-water addition energy (needs xTB).
- `model_and_selection.py` - fit the per-family calibrations, cross-validate, and build the
  site-level predictions, selection pool, and applicability and fragment-fidelity diagnostics.
- `y_randomisation.py` - permute the response within each family and refit, 2000 times, to test
  the fitted and cross-validated performance of each model against chance correlation.
- `benchmark_descriptor.py` - compare the addition energy with a family mean, three-feature
  structural substitution counts, and a 256-bit fragment fingerprint on identical
  fragment-group splits; fit the nested structural, energy and combined models on those same
  splits; and measure how finely each descriptor separates the released sites. Writes
  `descriptor_baseline_comparison.tsv`, `descriptor_nested_comparison.tsv` and
  `descriptor_resolution.tsv`.
- `compare_chemical_space.py` - property-matched comparison with the frozen COCONUT
  reference at four Tanimoto thresholds with paired bootstrap intervals.
- `reactivity_checks.py` - held-out ester test, and the methanethiolate/ethanethiolate
  surrogate sensitivity expressed on the predicted log scale.
- `validation_metrics.py` - compare leave-one-out with leave-one-fragment-group-out
  cross-validation and report the difference, compute the external-validation metrics for the
  independent same-assay test set together with the lowest root mean square error that set
  allows given its tied descriptor values, and report held-out error by leverage stratum.
  Writes `crossvalidation_optimism.tsv`, `validation_metrics.tsv` and
  `applicability_performance.tsv`.
- `electrophilicity_indices.py` - compute four conventional electrophilicity descriptors on
  the deposited fragment geometries (LUMO energy, global electrophilicity index, condensed
  Fukui f(+) at C-beta and the local electrophilicity there) and cross-validate each on the
  same fragment-group splits as the addition energy. Needs xTB and the calculation records, so
  it is not part of `reproduce_all.py`; its two tables are deposited.
- `truncation_radius_check.py` - rebuild a stratified sample of released enone sites at
  radius 3 and compare the shift in the addition energy between sites that do and do not carry
  a fragment-fidelity flag, which tests whether the flags identify the sites truncation
  actually perturbs. Needs xTB and the calculation records.
- `released_sites_table.py` - join the released prediction set to the provenance record so
  that every site carries its compound name, source organism, family and kingdom beside the
  predicted rate constant. Recomputes nothing; it presents the deposited result in the form a
  reader uses.
- `sensitisation_benchmark.py` - test the transfer prediction of the vocabulary comparison
  against an external set carrying a measured reactivity endpoint. The response, the predictor,
  the strata and the statistic are fixed in the module docstring, and compounds whose
  environment belongs to the calibration set are excluded as circular. Writes
  `sensitisation_benchmark_compounds.tsv` and `sensitisation_benchmark_summary.tsv`.
- `validate_annotations.py` - validate a stratified annotation sample against independent
  PubChem structure records and primary-literature identifiers.
- `coconut_extension.py` - apply the motif library and the site enumeration, unchanged, to a
  whole collection given on the command line, and report the motif landscape, the rate at which
  distinct local environments accumulate, and the share of enumerated sites whose environment
  already has a computed energy. Takes `FRAGMENT_RADIUS`, `SET_LABEL` and `SMILES_COLUMN` from
  the environment, so one script covers both collections and the radius sweep. No quantum
  calculation is performed.
- `vocabulary_depth_control.py` - control the vocabulary comparison for sampling depth:
  environments per site for each collection, rarefaction of the deeper site pool to the
  shallower count over repeated seeded draws, and the overlap with environments seen fewer than
  k times removed. Writes `vocabulary_depth_control.tsv`,
  `vocabulary_rarefaction_curve.tsv` and `vocabulary_abundance_filter.tsv`.
- `chembl_arm_manifest.py` - recover the record identifiers of the synthetic comparison arm by
  matching the screened sample against the ChEMBL release, so the arm can be rebuilt exactly.
  Writes `chembl_arm_manifest.tsv` and `comparison_arm_provenance.tsv`.
- `coconut_arm_manifest.py` - the same for the natural-product arm, which is the whole release
  with no sampling, and re-derive its parsed-structure count. Writes
  `coconut_arm_manifest.tsv`, `coconut_arm_unparsed.tsv` and `coconut_arm_provenance.tsv`.
- `normalise_taxonomy.py` - apply the declared synonym map to the source-family labels, split
  composite labels, report the labels that are not family names, and recount, for the released
  table and for the whole collection. Writes `taxonomy_normalisation_summary.tsv`,
  `released_taxonomy_normalised.tsv` and `collection_taxonomy_normalised.tsv`.
- `standardise_compound_names.py` - carry the accepted compound name beside the spelling the
  source database records, so a name taken from the article is findable in the released tables.
  Writes `compound_name_standardisation.tsv`.
- `source_provenance_flags.py` - flag released records whose recorded source organism does not
  produce that class of compound, which the identity policy of the annotation does not cover.
  Writes `source_provenance_flags.tsv`.
- `release_resolution.py` - report what the released set resolves, on one basis for both
  families and for the fidelity-clean tier within each, name every group of five or more
  structures that share one environment and therefore one estimate, and reduce the
  fidelity-clean enone tier to one representative per environment, which is the panel a
  measurement would actually run. Writes `release_resolution.tsv`,
  `release_degeneracy_groups.tsv` and `shortlist_measurement_panel.tsv`.
- `core_null_model.py` - test each half of the core-and-tails structure against the null that
  bears on it: both arms drawn from one pooled environment-frequency distribution, which is what
  two samples of a single chemistry would give, and a frequency-blind subset of the observed
  shared size, which is what an arbitrary intersection would carry. Writes
  `vocabulary_null_model.tsv` and `vocabulary_core_rank_profile.tsv`.
- `vocabulary_size_null.py` - test the remaining explanation for a low Jaccard index, that the
  two arms simply hold unequal numbers of distinct environments. Draws, for each arm, exactly as
  many environments as it is observed to hold, from the pooled vocabulary weighted by pooled site
  frequency. Writes `vocabulary_size_null.tsv`.
- `external_descriptor_comparison.py` - fit the structural-count baseline on the calibration and
  apply it, with the addition energy, to the independent peptide-depletion compounds, which is the
  comparison the within-series cross-validation cannot make. Also resolves that benchmark by
  reaction family, so the family carrying the released quantitative model can be read on its own.
  Writes `external_descriptor_comparison.tsv` and `external_descriptor_predictions.tsv`.
- `dft_reference_check.py` - compare the deposited semiempirical addition energies for the enone
  family against single-point wB97X-D/6-31+G** energies with Poisson-Boltzmann water on the same
  geometries, and refit the measured rate constants on both. The reference energies are deposited
  in `data/dft_reference_energies.tsv`, so the comparison can be re-checked without a licensed
  quantum-chemistry program, and the Cartesian geometries and keyword blocks that produced them
  are in `data/dft_inputs/`, one file per structure, so the single points can be recomputed in
  Jaguar or translated to another program. Writes `dft_reference_check.tsv` and
  `dft_reference_sites.tsv`.
- `method_sensitivity.py` - recompute every calibration species under GFN1-xTB, under GBSA water
  in place of ALPB and with no solvation at all, then refit each family with the same estimator
  and the same cross-validation schemes, so the part of the calibration that depends on the
  Hamiltonian and on the solvation model can be read off rather than assumed. Needs xTB. Writes
  `method_sensitivity_energies.tsv`, `method_sensitivity_calibrations.tsv` and
  `method_sensitivity_agreement.tsv`.
- `barrier_probe.py` - scan the forming carbon-sulfur bond outwards from each optimised adduct at
  the same Hamiltonian and solvation model, on the radius-2 fragment and on the untruncated
  parent for the cinnamaldehyde series, to separate the energy of the product from the resistance
  met on the way to it. Needs xTB. Writes `barrier_probe_profile.tsv`, `barrier_probe.tsv` and
  `barrier_probe_summary.tsv`.
- `vocabulary_comparison.py` - compare the radius-2 reactive-environment vocabularies of two
  collections: how many environments each occupies, how many are common to both, what share of
  the enumerated sites those common environments carry, and how concentrated each vocabulary is.
  Writes `vocabulary_overlap.tsv` and `vocabulary_concentration.tsv`.
- `size_normalised_density.py` - test whether a difference in reacting-site density between two
  collections is a molecular-size effect, by normalising the site count by heavy-atom number
  both overall and within bands of molecular size, over independent fixed-seed samples. Writes
  `size_normalised_density.tsv`.
- `motif_enrichment_intervals.py` - recover the absolute structure counts behind each motif
  enrichment ratio and attach a 95% interval to the ratio, so that motifs resting on few
  structures are visible as such. Writes `motif_enrichment_intervals.tsv`.
- `bioactivity_link.py` - resolve every structure carrying a site estimate against a
  bioactivity resource by standard InChIKey and test the predicted addition energy against the
  median standardised potency reported for the same structure, overall and by applicability
  stratum. Needs network access on a first run; responses are cached so a rerun reproduces the
  analysis from the cache alone.

## A note on RDKit versions
The deposited tables were produced under the RDKit version pinned in `requirements.txt` and
`environment.yml`. A newer RDKit perturbs the ring perception of a small number of records, about
0.2 per cent, which shifts one reported Cliff's delta in the fourth decimal place. No conclusion
in the article depends on it, but a rerun on a newer RDKit will show those cells differing from
the deposit rather than matching exactly.

## Requirements
Python 3.14 with RDKit, pandas, numpy, and scipy. Exact versions used to generate the
deposited tables are pinned in `requirements.txt` and `environment.yml` (RDKit installs most
easily with conda). `annotate_motifs.py` asserts the headline inventory counts and fails
loudly if a different environment changes them, because SMARTS matching and aromaticity
perception can shift the inventory between RDKit versions. Energy calculations use xTB 6.7.1,
available separately from https://github.com/grimme-lab/xtb; set `XTB_EXE` to its executable.

## Reproduction
The modeling results reproduce from the deposited energies without xTB. `model_and_selection.py`
asserts its output schema and rewrites the released tables column for column, so a rerun is
comparable to the deposit field by field, not only in its predictions:

    python model_and_selection.py     # calibration, cross-validation, pool (598 sites / 519 structures)
    python annotate_motifs.py         # 3,414 motif-bearing structures; 5,671 matches (asserted)
    python benchmark_descriptor.py    # descriptor baselines, nested test, resolution counts
    python y_randomisation.py         # chance-correlation check, 2000 permutations per family
    python compare_chemical_space.py  # property-matched COCONUT comparison
    python reactivity_checks.py       # held-out ester RMSD and thiol-surrogate sensitivity
    python validation_metrics.py      # cross-validation optimism, external metrics, leverage strata

Each script writes into `out/` under the same file name the corresponding table carries in
`data/`, so a fresh run can be compared with the deposited table field by field. On the
versions pinned here every regenerated analysis table matches in shape, column order and text,
with numerical agreement at the limit of floating-point arithmetic.

Recomputing the addition energies from structures requires xTB and is driven by
`compute_fragment_energies.py`. The optimized geometries, program output, optimization
trajectories and per-start energies for all 1,486 calculated species are deposited alongside this
package in the archived record at https://doi.org/10.5281/zenodo.23168310, with a manifest
and per-file checksums. Each site row names
the three calculation keys behind its predicted rate constant, so any estimate in the article
can be followed to the calculations it came from.

## Data sources
ANPDB: https://african-compounds.org (SHA-256 147e46ba64deacdda12d0fc4ebe8cb99c27e5527339225e47b79f46ff065c28c). COCONUT September 2024: https://coconut.naturalproducts.net (SHA-256 1900a3824324dec786c4b41b040cc39c02dcb985987fb8eb238c4857a7c1e49a). ChEMBL release 37: https://www.ebi.ac.uk/chembl (chembl_37_chemreps.txt.gz, SHA-256 ea6181ce8dc7af41974e35b92e1febb0c9dcbe2c62f7ccc4a5d983ac19f696e7); the screened arm is named record by record in `out/chembl_arm_manifest.tsv`. All derived tables in `data/` are traceable to these sources by identifier and
checksum. Compound names, species strings and literature fields are carried exactly as
retrieved, so a few of them contain source typography; where a source string needed an
accepted reading for presentation, both forms are kept side by side.

## Citation
Please cite the accompanying article together with the archived record. Cite https://doi.org/10.5281/zenodo.23168310 for the exact version you used,
or https://doi.org/10.5281/zenodo.23168309 to refer to the resource across versions.
`CITATION.cff` carries the machine-readable form.

## Licence and third-party content
The analysis code in this repository is released under the MIT Licence (`LICENSE`).

The tables in `data/` are not original code. `anpdb_annotations.tsv` and
`anpdb_record_provenance.tsv` derive from the African Natural Products Database export named
under Data sources, and `coconut_frozen_reference.tsv` with its matched-pair and
nearest-neighbour tables derives from the COCONUT export named there. Both are redistributed in
derived form so that the reported results can be verified, and both remain subject to the terms
of their originating databases. The kinetic records are transcribed from the two cited primary
papers and remain subject to the publisher's terms. Each source is identified by URL and SHA-256
checksum, so the provenance of any row can be established. Anyone reusing the underlying
collections themselves, rather than checking the results reported here, should obtain them from
the sources named above under those sources' own terms.
