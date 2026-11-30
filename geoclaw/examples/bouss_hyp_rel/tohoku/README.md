### Tohoku tsunami

Setup taken from https://github.com/rjleveque/ImplicitAMR-paper. Please refer to that repository for instructions on how to generate the data (directory `tohoku_sgn_hawaii`) for the SGN system (requires PETSc), and for details on the sources and gauge data.

To generate the Figures of Section 6.4 in the paper, run the following commands from the current directory:
1. bash run_automated_2d_Fujii.sh
2. bash run_automated_2d_UCSB.sh
3. python plots_surface_paper.py (make sure the directory Figures exists)
4. python compare_gauges_dart.py

Before plotting, data for SGN (`_output_UCSB_SGN` and `_output_fujii_SGN`) has to be generated.

Notes (reproducibility check, Nov 2026):
- Download the topography and the source models first: `python fetch_topo.py` and `python fetch_dtopo.py`.
- For the SGN reference runs, GeoClaw's 2D Boussinesq solver must use the SGN parameter alpha=1 (paper, footnote 1):
  in `$CLAW/geoclaw/src/2d/bouss/bouss_module.f90` set `alpha = 1.d0` instead of the default `alpha = 1.153d0`, then `make new`.
  This applies to every SGN run in this repository (also `radial_flat` and `cost_scaling/SGN`).
- `tohoku_sgn_hawaii` in ImplicitAMR-paper:
  - Its `Makefile` hardcodes `FC = gfortran` and links PETSc with `-L/-l` only. On Linux the executable then has no
    rpath to `libpetsc.so` and every MPI rank fails with "error while loading shared libraries" (exit status 127).
    Build and run with the PETSc MPI wrapper instead (a command-line `FC` overrides the Makefile):
    `make new FC=$CLAW_MPIFC` and `make .output FC=$CLAW_MPIFC` (or add `$PETSC_DIR/$PETSC_ARCH/lib` to `LD_LIBRARY_PATH`).
  - The commented-out Fujii line in its `setrun.py` refers to `fujii.txydz`, but `fetch_dtopo.py` downloads `Fujii.txydz`.
  - Use `OMP_NUM_THREADS=8 BOUSS_MPI_PROCS=8` (as for the other systems) and write the output to
    `_output_UCSB_SGN` / `_output_fujii_SGN`, then link or copy those directories here.
- The Tohoku wall-clock times in Figure 18 (`../cost_scaling/raw_cost.py`) are for the **Fujii** source, OMP 8
  (SGN: OMP 8, MPI 8).

Bathymetry and relaxation parameter (Nov 2026):
- The non-hydrostatic bathymetry terms are integrated implicitly in the source step (no bathymetry sensor),
  which is stable over the steep bathymetry of this example. The ruled rectangles used in the first version of the paper to force
  the SWEs over the Hawaiian ridge and two seamount groups are therefore no longer used; the only switch to the
  SWEs is the depth-based one near the wet-dry front (`bouss_trans_low = bouss_trans_up = 20` m).
- The relaxation parameter is set by the default `setaux.f90` of the library, `c^2 = alpha^2 g H` with H the local
  depth at rest, from `rundata.bouss_data.bouss_EDC_alpha` (= 3). The example no longer has its own `setaux.f90`.

