# Newton solve borrows its volumes

## Why

A step whose structures add a term to an inlet's volume function (clipped outflows, culverts and depth pumps under inlet control, spec 6.1) built a new list of every volume function, cloning each one. On a coupled surface each cell's volume holds its subgrid pixels, so the copy grew with the surface. Sampling the stack of an Exton_2D run (201 × 106 cells of 8 × 8 pixels, 1,782 nodes) found the clone in 10 of 40 samples.

## Change

`newton::solve` takes any slice of `Borrow<VolumeFn>`. The step passes borrowed volumes, and owns only the few volumes it adds terms to. The arithmetic is unchanged.

## Checks

- The first 2400 s of the converted Exton_2D model (`scripts/openswmm2d.py`, `--dt-max 5`) gives a byte-identical results file. Run alone, it took 109.7 s before and 86.5 s after. Two other runs were sharing the 4 cores at the time.
- The benchmark gate (`SKIP_SLOW=1`) passes 13/13, and every case's results file is byte-identical.
- Workspace tests, clippy `-D warnings` and fmt pass.
