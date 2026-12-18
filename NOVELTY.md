# Scope and novelty audit, 2026-12-18 UTC

Compared with the supplied Avon Labs publication list before downloading the sample. A population test of duration interpolation in Kepler triples is distinct from infrared localization and nearby dwarf dust, dusty dippers, radio burst structure, comet Doppler work, quasar pairing, subdwarf and binary variability, individual eclipse and candidate studies, and minor body tracking.

Searched the web with arXiv and ADS domain filters for Kepler triple transit duration ratios, shared impact parameter, curvature and coplanarity. Also searched arXiv for multibody asterodensity profiling and for coplanar linear fits predicting middle squared durations. ADS results were uninformative. [Fabrycky et al.](https://arxiv.org/abs/1202.6328) use adjacent normalized duration ratios to study impact parameter ordering. [Kipping et al.](https://arxiv.org/abs/1112.2700) exploit common stellar density for eccentricity inference. [Lissauer et al.](https://arxiv.org/abs/1102.0291) discuss individual Kepler-11 durations and inclinations. Neither shared density nor chord geometry is new. I found no exact precedent for testing the incremental predictive value of the true middle spacing by swapping interpolation weights between matched triples. This targeted search cannot establish priority.

Design before retrieval: innermost three DR25 candidates per target, compare absolute fractional squared-duration interpolation loss to matched spacing swaps, with a second squared loss. Match on total log period span and weakest signal. Keep duration data intact, including common stellar scale and ordering. Use one-sided paired tests and Bonferroni for both losses. Check centroid and reliability subsets descriptively. Inject coherent interpolation at the catalog level.

Follow-up search for forward models and three-object interpolation found [He, Ford and Ragozzine](https://arxiv.org/abs/1907.07773), who compare multiple marginal distributions including duration ratios. Our conditional spacing comparison has a narrower target and lacks that population model.

## Duration ratios and the scope of the contribution

Additional arXiv searches and direct checks covered Kepler normalized transit duration, impact parameter scaling, mutual inclination, and the following specific studies.

- [Steffen et al. 2010](https://arxiv.org/abs/1006.2763) and [Lissauer et al. 2011b](https://arxiv.org/abs/1102.0543) discuss duration comparisons and geometry in early Kepler multis.
- [Fang and Margot 2012](https://arxiv.org/abs/1207.5250) forward-model multiplicity and normalized duration ratios, with most orbits within a few degrees of a reference plane.
- [Fabrycky et al. 2014](https://arxiv.org/abs/1202.6328) report mutual inclination modes of 1.0–2.2 degrees. In the independent small-tilt model that corresponds roughly to a per-orbit projected scale of 0.7–1.6 degrees before transit selection. These scales predict low recovery.

The short-transit form is the familiar squared normalized duration proportional to (1+k)^2 minus squared impact parameter at common inclination. The contribution is the exact sine transformation, elimination of two shared parameters in a three-point prediction, matched weight exchange and calibration of that statistic. The tilt grid and slope and mismatched-span checks were developed after inspecting the initial null. Exclusions are conditional on circular orbits, fixed catalog inputs, pair-level replacement and the adopted detection model. No priority claim is made for the geometry or for duration-based inclination inference.
