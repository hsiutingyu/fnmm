## Submission

This is a new submission: fnmm 1.2.0, the software companion to an article on
the Factor-Network Mixture Model (Yu, 2026, conditionally accepted in
Psychological Methods; replication materials at https://osf.io/54ayz/).

## Test environments

* Local: Ubuntu 24.04, R 4.6.2 (`R CMD check --as-cran`, examples including
  `\donttest{}`, tests, vignettes, PDF manual).
* GitHub Actions (r-lib/actions): macOS (R release), Windows (R release),
  Ubuntu 24.04 (R devel, R release, R oldrel-1).

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Hsiu-Ting Yu <hsiutingyu@gmail.com>'
  New submission

## Notes for the CRAN team

* Words that a spell checker may flag are method names and acronyms that
  are spelled out in the Description (ECM, EBIC, CFA, GGM, FNMM) and
  author names in the references (Joreskog, Biernacki, Celeux, Govaert,
  Tibshirani).
* All examples run in less than 5 seconds each, including the one
  `\donttest{}` block (the comparison of ten models in `fnmm_compare()`).
* The functions set the random number generator seed only when the user
  supplies `seed`. Output to the console can be suppressed with
  `verbose = FALSE`; files are written only to a user-supplied directory
  (examples use `tempdir()`).

## Downstream dependencies

There are currently no downstream dependencies for this package.
