# AC OPF Research

## Overview

To be added...

## Methodology

To be added...

## Repository Structure

To be added...

## Reproducibility

### Prerequisites

Install Git and Julia 1.10 or a compatible later version. Both `git` and `julia`
must be available in your terminal.

### 1. Clone the repository

Replace `YOUR_USERNAME/YOUR_REPOSITORY` with this repository's GitHub path:

```bash
git clone https://github.com/YOUR_USERNAME/YOUR_REPOSITORY.git ac-opf-research
cd ac-opf-research
```

Run the following commands from this directory, which contains `Project.toml`
and `run.jl`.

### 2. Install the Julia dependencies

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

`--project=.` selects this repository's Julia environment. `Pkg.instantiate()`
downloads and installs missing dependencies. When `Manifest.toml` is included,
it uses the recorded package versions; otherwise, it resolves compatible versions
from `Project.toml` and creates a manifest.

To reproduce an experiment's package environment, include its `Manifest.toml`
in the repository and use the same Julia version. See the
[Julia package environment documentation](https://pkgdocs.julialang.org/v1/environments/).

### 3. Run an OPF case

Save a MATPOWER-format test case as `cases/case9.m`, creating the `cases`
directory if necessary. Then run:

```bash
julia --project=. run.jl ./cases/case9.m
```

Replace `./cases/case9.m` with the path to another `.m` test case as needed.
The script loads the case, solves the AC OPF, and prints the termination status
and the objective value when a solution is available.

## Results

To be added...

## Citation

To be added...

## Acknowledgments

To be added...

## License
See [LICENSE](LICENSE) for the license terms.

The AC OPF implementation is adapted from
[PowerModelsAnnex.jl](https://github.com/lanl-ansi/PowerModelsAnnex.jl)
and has been modified for this project. The original copyright notices,
redistribution conditions, and disclaimers are retained in the LICENSE file.

Third-party dependencies and test cases are subject to their respective licenses.
