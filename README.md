# csNelson

Nonlinear least squares in C++ on Eigen, inspired by g2o

<!-- cs-template:begin (this block is owned by cs-project-template: do not edit; the rest of the file is the project's) -->
## Getting started

csNelson is built by the project that consumes it: no setup or build CI of its own. Formatting and checks:
`pre-commit install` once, then `pre-commit run --all-files` (also run by `.github/workflows/checks.yml`).

The shared files (setup, checks, CI, agent rules) come from
[cs-project-template](https://github.com/cscosine/cs-project-template); to bring them to its latest version, on a
branch: `copier update --defaults`.

## Working in VS Code

```bash
./open-code.sh [filter]       # Windows: .\open-code.ps1 [filter]
```

It opens VS Code on a build made by the project that builds csNelson; the filter, a part of its name (`gcc`),
chooses among several. For the first time in a window, the tests and the debugger refer to
[Working in VS Code](https://github.com/cscosine/cs-project-template/blob/main/docs/vscode.md).
<!-- cs-template:end -->

Nonlinear least squares in C++17 on Eigen, inspired by g2o: variable groups as sections (`SingleSection`, and
`DoubleSection` with the U / V / W partition for the Schur complement), unary / binary / n-ary edges (CRTP; the user
writes the residual, the Jacobians and the Hessian block updates), Gauss-Newton and Levenberg-Marquardt, on the
block-sparse matrices of [csBlockMatrix](https://github.com/cscosine/csBlockMatrix).

Built and released as part of [csoptimization](https://github.com/cscosine/csoptimization), with
[csCMake](https://github.com/cscosine/csCMake). Early stage: the API
is not settled.

## Sample

[`sample/`](sample/) shows how the library is used. It is built with the library, and it is a csCMake project of its own:
csoptimization builds it alone, on a clean machine, against the package just made, and starts it on another one.

## Sample data

`samples/ladybug_49_7776-sparsityPattern.txt` is the sparsity pattern (which camera observes which point) of the
Ladybug problem with 49 cameras and 7776 points of the
[Bundle Adjustment in the Large](https://grail.cs.washington.edu/projects/bal/) dataset: S. Agarwal, N. Snavely,
S. M. Seitz and R. Szeliski, "Bundle Adjustment in the Large", European Conference on Computer Vision, 2010.
