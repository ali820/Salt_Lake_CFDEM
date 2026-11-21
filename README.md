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
- Production dependency versions still need to be exported from the HPC environment;
  the standard-library release-gate tests do not require these packages

## Repository layout

```
scripts/
  analyze_*.py          # post-processing: thaw depth, DSM sections, toe-line
                        # crossing matrices, shear-box calibration, bed shear
  make_*.py / pipeline/ # figure-generation scripts
  run_*.slurm           # Slurm job scripts for production cases
  build_*.slurm         # Slurm job scripts for toolchain builds
  *.sh                  # pipeline drivers and matrix guards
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

Run the standard-library regression suite:

```bash
python -m unittest discover -s tests -v
```

The `scaleDrag=10` diagnostic jointly scales the Di Felice drag,
pressure-gradient and viscous-force models. It is not a drag-only sensitivity
test and cannot isolate drag-closure uncertainty.

The release gates reject shared restart hashes across different seeds, incomplete
core matrices, partially available optional three-seed groups, failed Slurm
submissions and failed analysis jobs. The legacy v5b Fig.11 script writes only to
`Fig11_validation_legacy_polluted_v5b`; it cannot overwrite the formal
`Fig11_validation` product. These tests do not replace numerical convergence,
HPC execution or independent scientific validation.

## License

MIT (see `LICENSE`). Third-party solvers referenced above are distributed
under their own licenses and are not included here.
