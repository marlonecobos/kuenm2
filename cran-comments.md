## Submission kuenm2 0.1.5
This is the first submission of version 0.1.5.

## Resubmission kuenm2 0.1.4

This is a resubmission. The issue raised by the reviewer has been addressed.

>    Found the following (possibly) invalid URLs:
     URL: https://www.degruyter.com/princetonup/view/title/506966
       From: DESCRIPTION
       Status: 503
       Message: Service Unavailable
       and still 2 days later confirmed manually.
       Please fix and resubmit.

* The invalid URL in the DESCRIPTION file has been replaced with a valid one. 

## Submission kuenm2 0.1.4
This is the first submission of version 0.1.4.

## Test environments
* Windows 11, R 4.5.1 (local)
* MacOS 15.6.1, R release (GitHub Actions)
* Windows 10.0.26100, R release (GitHub Actions)
* Ubuntu 24.04.3 LTS, R release (GitHub Actions)
* Ubuntu 24.04.3 LTS, R devel (GitHub Actions)
* Ubuntu 24.04.3 LTS, R oldrel-1 (GitHub Actions)

## R CMD check results
There were no ERRORs.
There were no WARNINGs.
There were no NOTEs.


## Submission kuenm2 0.1.3
This is the first submission of version 0.1.3.

## Test environments
* Windows 11, R 4.5.1 (local)
* MacOS 15.6.1, R release (GitHub Actions)
* Windows 10.0.26100, R release (GitHub Actions)
* Ubuntu 24.04.3 LTS, R release (GitHub Actions)
* Ubuntu 24.04.3 LTS, R devel (GitHub Actions)
* Ubuntu 24.04.3 LTS, R oldrel-1 (GitHub Actions)

## R CMD check results
There were no ERRORs.
There were no WARNINGs.
There were no NOTEs.


## Resubmission kuenm2 0.1.2

This is a resubmission. All issues raised by the reviewer have been addressed.

> Please make sure that you do not change the user's options, par or
working directory. If you really have to do so within functions, please
ensure with an *immediate* call of on.exit() that the settings are reset
when the function is exited.
e.g.:
...
oldpar <- par(no.readonly = TRUE) # code line i
on.exit(par(oldpar)) # code line i + 1
...
par(mfrow=c(2,2)) # somewhere after
...
-> R/bivariate_response.R; R/detect_concave.R;
R/explore_partition_env.R; R/helpers_colors.R;
R/partition_response_curves.R; R/plot_explore_calibration.R;
R/plot_explore_partition.R; R/response_curves.R
...
-> please make sure to use on.exit() to reset par() in all of the files
above.

* We have ensured that all functions modifying the user's graphical options or parameters (par(), layout()) now use an immediate call to on.exit() to reset these settings to their original state upon function exit. 
* We used the recommended pattern: oldpar <- par(no.readonly = TRUE); on.exit(par(oldpar)).
* Affected files updated: R/bivariate_response.R; R/detect_concave.R; R/explore_partition_env.R; R/helpers_colors.R; R/partition_response_curves.R; R/plot_explore_calibration.R; R/plot_explore_partition.R; R/response_curves.R.


## Resubmission kuenm2 0.1.1

This is a resubmission. All issues raised by the reviewer have been addressed.

> Please add \value to .Rd files regarding exported methods and explain
the functions results in the documentation. Please write about the
structure of the output (class) and also what the output means. (If a
function does not return a value, please document that too, e.g.
\value{No return value, called for side effects} or similar)
For more details:
<https://contributor.r-project.org/cran-cookbook/docs_issues.html#missing-value-tags-in-.rd-files>
Missing Rd-tags:
      plot_calibration_hist.Rd: \value
      plot_explore_partition.Rd: \value
      plot_importance.Rd: \value

* Added \value to .Rd files: plot_calibration_hist.Rd, plot_explore_partition.Rd 
and plot_importance.Rd


## Submission kuenm2 0.1.0
This is the first submission of version 0.1.0.

## Test environments
* Windows 11, R 4.5.1 (local)
* MacOS 15.7.3, R release (GitHub Actions)
* Windows 10.0.26100, R release (GitHub Actions)
* Ubuntu 24.04.3 LTS, R release (GitHub Actions)
* Ubuntu 24.04.3 LTS, R devel (GitHub Actions)
* Ubuntu 24.04.3 LTS, R oldrel-1 (GitHub Actions)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
Maintainer: 'Weverton Trindade <wevertonf1993@gmail.com>'
A Note that reminds CRAN maintainers to check that the submission comes actually from his maintainer and not anybody else.

* This is a new release.
