# cran-comments.md

## Test environments
* local macOS, R-release
* GitHub Actions (ubuntu-latest, macos-latest, windows-latest), R-release and R-devel
* GitHub Actions (ubuntu-latest), R-oldrel-1

## R CMD check results
0 errors | 0 warnings | 0 notes

## Notes for maintainers / reviewers
This is a new submission. The package implements the stage-wise pseudo
MLE for vine-copula regression on multivariate event-time data with
informative censoring (METIC) described in the accompanying manuscript
submitted to *Lifetime Data Analysis*. All examples that exercise the
trivariate estimator are wrapped in `\donttest{}` because they take
more than 5 seconds; smaller bivariate examples run in well under
5 seconds and are not wrapped.
