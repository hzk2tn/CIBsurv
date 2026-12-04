# Contributing to CIBsurv

Each contributor owns the implementation, documentation, and tests for their assigned functions. Coordinate shared interfaces with the other owners before depending on them; see [docs/API.md](docs/API.md). All ten group members are intended to receive formal authorship; the remaining authors will be added as their full names are confirmed. CIBsurv uses GPL-3; before reusing external code, check its license and preserve applicable notices and attribution.

## Set up

Install R, Git, and Rtools on Windows if compilation is needed. If you have write access to the shared repository, clone it in a terminal:

```sh
git clone https://github.com/hzk2tn/CIBsurv.git
cd CIBsurv
```

If you use a fork, first fork `hzk2tn/CIBsurv` on GitHub, then replace `YOUR-USERNAME` below with your GitHub username:

```sh
git clone https://github.com/YOUR-USERNAME/CIBsurv.git
cd CIBsurv
git remote add upstream https://github.com/hzk2tn/CIBsurv.git
```

Here `origin` is your fork and `upstream` is the shared repository. Push your feature branches to `origin` and open pull requests from your fork's branch to `hzk2tn/CIBsurv`'s `main` branch.

Once the foundation PR is merged, install the development tools in R:

```r
install.packages(c("devtools", "roxygen2", "testthat", "rcmdcheck"))
```

Run commands from the repository root. To work from the unmerged foundation with access to this repository, run `git switch --track origin/infra/package-foundation`; coordinate with the maintainer before opening dependent pull requests.

## Make a change

Start each independent task from up-to-date `main` after the foundation is merged. With a shared-repository clone:

```sh
git switch main
git pull --ff-only origin main
git switch -c feature/short-description
```

With a fork, update from the shared repository instead:

```sh
git switch main
git fetch upstream
git merge --ff-only upstream/main
git switch -c feature/short-description
```

Create an appropriately named file such as `R/my_method.R` and a corresponding `tests/testthat/test-my-method.R`. Put roxygen comments immediately above public functions and write tests for behavior, expected results, and relevant edge cases. Coordinate public interfaces with the owners. In R:

```r
devtools::load_all()
devtools::document()
devtools::test()
devtools::check(document = FALSE, args = "--no-manual")
```

Add needed package dependencies to `DESCRIPTION` and document the reason in your PR. Review generated documentation and include `NAMESPACE` and `man/` changes when relevant.

## Share for review

```sh
git status
git add R/ tests/ man/ NAMESPACE DESCRIPTION
git commit -m "Describe the change"
git push -u origin feature/short-description
```

Stage only files actually changed for your task; omit paths that do not apply. On GitHub, open a pull request from your branch (or your fork's branch) to the shared repository's `main`, describe the work and checks, and request review. Address review and CI feedback on the same branch. The maintainer coordinates integration and approves merges. Do not commit credentials, local paths, or generated check output.
