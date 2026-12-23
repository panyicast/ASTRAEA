# Validation evidence and sample coverage

The mission dossier separates the published launch metadata, the first/last actual Web trajectory points (primary and secondary branches), and the epochs actually compared with a reference. An interval is a pair of sample endpoints, not proof of continuous sampling. Historical benchmarks, references, and solver convergence are not spacecraft position/velocity comparisons.

| Grade | Meaning |
|---|---|
| A | Cached spacecraft vectors or an SPK were identified and a comparison rerun. The report lists per-arc target, origin, epoch range, frames, accepted samples, source and model hashes, and residuals. |
| B | A matched legacy report has numeric position **and** velocity RMSE. Values are reproduced as reported, not re-evaluated. A fit and its reference may use the same data. Legacy source names alone do not establish tracking, prediction quality or independent validation. |
| C | A report exists but no spacecraft residual is available. Distinguish explicit non-comparison/unavailable data, target-body vectors only, or a report without paired errors. |
| D | No matching machine-readable validation report in this index. This does not mean there is no literature. |

The 44 legacy wave reports use Horizons states to initialize successive short arcs and report endpoint errors against the same series; the dossier marks this dependence. CONTOUR identifies the reference as fragment A, not an uninterrupted intact-spacecraft flight.

These are evidence grades, not accuracy grades. A large residual can be grade A; no pass/fail threshold or whole-mission precision has been established. Grade A and B are not directly comparable across missions, sampling densities, reference solutions, or arcs. Per-arc RMSE is the square root of the mean squared three-dimensional residual magnitude: position in km, velocity in m/s.

## Reproduce

From repository root, using Python 3:

```sh
# Standard library only. Regenerate after Web exports or a report changes:
python webui/build_quality_catalog.py
python webui/build_quality_catalog.py --check

# Reads local caches and *_full.csv, never fetches or changes trajectory inputs.
# Requires NumPy; GIOTTO additionally requires SpiceyPy/CSPICE.
python hpop/scripts/validate_cached_arcs.py
# Or a small subset with caches present:
python hpop/scripts/validate_cached_arcs.py --missions GIOTTO TIANWEN_1
python webui/build_quality_catalog.py
python -m unittest discover -s hpop/tests -p test_quality_evidence.py
```

Portable per-arc reports: `hpop/outputs/quality_validation/<mission>.json`. The full-resolution CSV and reference inputs may not ship in a clean checkout; compare the report's paths and SHA-256 values before reproducing the numerical results. The public manifest is `webui/data/quality_catalog.json`. The builder follows the mission catalog, handles both single and grouped legacy reports, and does not generate a grade from a document or link count. `--check` verifies index consistency against repository artifacts, not the underlying physical accuracy.

## Reconstruction scope

- Nine Mars-bound missions: compare geometric Horizons vectors only when the target ID and spacecraft flag, body-center ID, time scale, frame, and units match. The model's named EME2000 / heliocentric / MCI inertial states are used for the Earth / Sun / Mars centers, respectively. Model JD TDB is used for comparisons, not display UTC. Interpolate at reference epochs only within the model range, within a phase and across at most one day. Ambiguous exact duplicate times are omitted. Never extrapolate. Reports keep the excluded sample counts. Tianwen-1 is a spacecraft solution served by JPL Horizons but explicitly marked **unofficial**, not an official CNSA flight solution.
- Giotto: use ESA's archived spacecraft SPK (-78), not the comet vectors; CSPICE transforms native kernel states to heliocentric J2000. Use unique native model epochs in actual SPK coverage. Irregular epochs are equally weighted per sample, not per unit time. These samples cover the March 1986 Halley encounter only.
- Five Mars science arcs lie outside the available model overlap; the Mars Odyssey Earth departure cache lacks a vector table. Such arcs yield no error statistic. Tianwen-2's matched source describes **only its destinations**. It has no spacecraft residual here.

The index includes only mapped artifacts and the explicitly documented reruns above; missing evidence is a backlog, not proof that a flight has no data. Existing model errors and large residuals are left visible, not tuned here.

