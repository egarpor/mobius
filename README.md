# mobius

[![arXiv](https://img.shields.io/badge/arXiv-2607.29280-b31b1b.svg)](https://arxiv.org/abs/2607.29280)

Replication script for *Möbius transport on spheres* (García-Portugués and Kato, 2026).

## Usage

The replication script is `mobius_OT_app.R`. Run from the repository root, it writes the figures to `img/` and prints the LaTeX tables and inline-number macros to the console. Set its `run_*` flags to `TRUE` to run the blocks. It uses the R packages `rotasym`, `polykde`, `DirStats`, `sphunif`, and `PmagDiR` (`pak::pak("edoardo-paleomag/PmagDiR")`), and the Ardo paleomagnetic directions `Ardo_PmagDiR` from `PmagDiR` and the comet orbits `comets` from `sphunif`.

## References

García-Portugués, E. and Kato, S. (2026). Möbius transport on spheres. *arXiv:2607.29280*. [doi:10.48550/arXiv.2607.29280](https://doi.org/10.48550/arXiv.2607.29280).
