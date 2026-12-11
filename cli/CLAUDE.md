# Goal

`gent` currently exists as an R package installable using the `devtools` or `remotes` R packages, but I want users to be able to run the `gent` functionality as a CLI tool.

## Implementation

Generate a `pixi` environment in `gent/cli` that contains `r-base` and all dependent R packages in `gent`. Use the `optparse` package to create a `run.R` script that loads the `gent` package from the repository checkout with `pkgload::load_all()` and calls its exported functions to perform the analysis. Do not `source()` files from `gent/R/` directly: `load_all()` keeps the CLI in step with the package's NAMESPACE, imports and `data/`.

## Technical details

Use the `optparse` package and lay out the `cli/` directory like this:

- `README.md`: instructions for how to use the `gent` CLI
    - i.e., requiring cloning the repo and installing the `pixi` environment
- `src/gent/run.R`: running the CLI
- `src/gent/cli.R`: arguments passed at the command line
- `src/gent/utils.R`: helpers for loading the package, reading GWAS files and writing results
- `src/fetch_ld.py`: downloads the LD reference matrices from Zenodo (`pixi run fetch-ld`)

Use a `pixi` task named `gent` to run the CLI.
 
