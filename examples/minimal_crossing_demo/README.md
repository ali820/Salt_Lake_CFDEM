# Minimal crossing-analysis demo

Run from the repository root:

    python examples/minimal_crossing_demo/run_demo.py

The command builds three small synthetic LIGGGHTS dumps, runs the read-only crossing extractor and verifies summary/events CSV output. Five particles are used: three source particles cross, one outside-source particle is ignored, and one source particle never crosses.

This tests parser, first-event de-duplication, timing bounds and source-window filtering. It is not a CFD–DEM simulation, scientific validation or frozen-envelope diagnosis. Inputs and expected outputs are generated locally; no restricted data are used.
