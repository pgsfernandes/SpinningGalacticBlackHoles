# SpinningGalacticBlackHoles
Stationary and axially symmetric solver to obtain black hole solutions to the Einstein field equations in an astrophysical environment

If you use this code you are kindly asked to cite the following papers:
```Bibtex
@article{SpinningBlackHoles,
    author = "Fernandes, Pedro G. S. and Mulryne, David J.",
    title = "{A new approach and code for spinning black holes in modified gravity}",
    eprint = "2212.07293",
    archivePrefix = "arXiv",
    primaryClass = "gr-qc",
    doi = "10.1088/1361-6382/ace232",
    journal = "Class. Quant. Grav.",
    volume = "40",
    number = "16",
    pages = "165001",
    year = "2023"
}


@article{GalacticBlackHoles,
    author = "Fernandes, Pedro G. S. and Cardoso, Vitor",
    title = "{Spinning black holes in astrophysical environments}",
    eprint = "2507.04389",
    archivePrefix = "arXiv",
    primaryClass = "gr-qc",
    month = "7",
    year = "2025"
}
```

To install the code, please refer to the [SpinningBlackHoles.jl](https://github.com/pgsfernandes/SpinningBlackHoles.jl) repository for instructions. Note, however, that additional packages are required for this updated version. The names of all necessary packages can be found in the files `HighPrecisionSpinningBHs/SpinningBlackHoles.jl` and `System.jl` within this repository.

## Running the solver

From the repository directory, run the bundled example with Julia threads enabled.

```sh
julia --threads=auto -e 'include("System.jl"); include("Solver.jl")'
```

The Newton solver evaluates the residual and analytic Jacobian in `Double64`. It uses a row-scaled `Float64` LU factorization for the Newton step, checks the linear residual in `Double64`, and falls back to a `Double64` solve if iterative refinement fails its accuracy check. Pass `mixed_precision=false` to `OneSolution` or `solve_system` to use `Double64` LU directly. Jacobian assembly and refinement can use Julia threads.

### Halo profiles

In a loaded Julia session, run
`SolNoGuess(profile=:nfw)` or pass `profile=:nfw, tau=10` to
`OneSolution` to select the smoothly truncated NFW profile. For NFW,
`a0` is the scale radius `rs`, `tau = rt/rs` defaults to 10, and `Mh`
is the reference input mass `Min` that fixes the normalization of the
truncated NFW density. The physical halo mass is computed from the solution.

The NFW source uses the same single-domain equilibrium solver. Check radial
convergence when the halo or truncation radius is large compared with the horizon.
