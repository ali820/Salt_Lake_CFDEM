# Salt_Lake_CFDEM

Analysis and post-processing code for a CFD–DEM study of particle-scale
thermo-hydraulic bank-toe erosion in a warm-permafrost diversion channel.

This repository contains **code only**. Simulation case outputs, monitoring
data, laboratory documents and figure data are not part of this repository.

## Solver stack

- OpenFOAM-6 (fluid phase, `cfdemSolverPiso`)
- LIGGGHTS-PUBLIC 3.8.0 (particle phase)
- CFDEMcoupling-PUBLIC (unresolved CFD–DEM coupling)
- Python 3 with NumPy / pandas / matplotlib / Rasterio for analysis and plotting
- ParaView Python (`paraview`) for the VTK rendering scripts
- Production solver dependency versions still need to be exported from the HPC environment.
  Release-gate tests use the standard library; corrected-NK tests use the pinned
  Python packages in `requirements-coreg.txt`

## Repository layout

```
scripts/
  analyze_*.py          # post-processing: thaw depth, DSM sections, toe-line
                        # crossing matrices, shear-box calibration, bed shear
  make_*.py / pipeline/ # figure-generation scripts
  run_*.slurm           # Slurm job scripts for production cases
  build_*.slurm         # Slurm job scripts for toolchain builds
  *.sh                  # pipeline drivers and matrix guards
  coreg_sens.py         # corrected NK and synthetic-displacement implementation
  figures_v62/          # R3 figure build, scientific QA and source parsers
  compare_figure_packages_r2_r3.py  # numeric-equivalence audit
  extract_crossing_diagnostics.py # per-particle first-crossing candidate diagnostics
```

## Notes

- Absolute paths in the scripts have been anonymised to `/path/to/cfdem`;
  set the project root for your own environment before running.
- The simulations use three offline, hard-coded cohesion states; the model
  does not solve heat transfer online.
- Job scripts target a Slurm cluster (`debug` / `normal` partitions) and
  assume OpenFOAM-6, LIGGGHTS-PUBLIC and CFDEMcoupling are already built.

## Reproducibility and release gates

This is a code-only snapshot, not a turnkey reproduction package. Case templates,
restart files, monitoring data and laboratory documents are external inputs.
The manuscript, data package and repository commit must be version-linked before
public release.

The same regression, Python AST and shell-syntax checks run in GitHub Actions for
Python 3.11 and 3.12 on every push to `main` and every pull request.

Run the release-gate and scientific regression suite:

```bash
python -m pip install -r requirements-coreg.txt
python -m unittest discover -s tests -v
```

The NK tests recover both formula-generated displacements and an actual synthetic
terrain translation, including the sign of dx/dy. The implementation uses gradient
magnitude directly as tan(slope), downslope aspect and a non-negative amplitude.
Project-specific rasters are loaded only for a full run, so unit tests need no
monitoring data. The local project wrapper sets `CHANNEL_WATER_COREG_DIR` and keeps
outputs in the original coregistration directory.

The R3 figure scripts preserve `Nominal near-thaw` terminology, the 18-check
scientific QA and the R2/R3 source-value equivalence audit. They are code-only:
external `data/`, `figures/` and HPC snapshot inputs are required to rebuild figures.

`extract_crossing_diagnostics.py` is a read-only HPC extractor for frozen and
low-count cases. It records each particle's first-detection time bounds, initial
position, source-window-edge distance and detected position. The reduced project
JSON does not contain these frozen-particle events. Run it on the original dump
archive before interpreting the frozen envelope:

```bash
python scripts/extract_crossing_diagnostics.py \
  --cases-root /path/to/cfdem/cases \
  --output /path/to/local/crossing_diagnostics
```

The output diagnoses candidates only; it does not automatically prove numerical
artefact, physical entrainment or armouring.

A five-particle, three-dump example runs the complete analysis CLI without HPC
inputs:

```bash
python examples/minimal_crossing_demo/run_demo.py
```

It verifies first-event de-duplication, time bounds and source-window filtering.
Generated cases and outputs are gitignored. This is a synthetic analysis test,
not a CFD–DEM simulation or scientific validation.

The `scaleDrag=10` diagnostic jointly scales the Di Felice drag,
pressure-gradient and viscous-force models. It is not a drag-only sensitivity
test and cannot isolate drag-closure uncertainty.

The release gates reject shared restart hashes across different seeds, incomplete
core matrices, partially available optional three-seed groups, failed Slurm
submissions and failed analysis jobs. The legacy v5b Fig.11 script writes only to
`Fig11_validation_legacy_polluted_v5b`; it cannot overwrite the formal
`Fig11_validation` product. These tests do not replace numerical convergence,
HPC execution or independent scientific validation.

## Analysis pipeline source asset

Private prereleases may carry `analysis_pipeline_source.zip`, a code-only bundle of
the deterministic data/QA/Word builders used by the project. Exact dependency
versions are listed in `requirements-analysis.txt`; source hashes and the linked
rebuild scope (step and output counts) are recorded in `analysis_pipeline/source_manifest.json`.
The asset overlays a project workspace and requires external data, figures and
the code repository. It is not a standalone CFD–DEM reproduction package.

## License

MIT (see `LICENSE`). Third-party solvers referenced above are distributed
under their own licenses and are not included here.
