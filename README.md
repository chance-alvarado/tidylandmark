
<!-- README.md is generated from README.Rmd. Please edit that file -->

# tidylandmark <img src="man/figures/logo.png" align="right" height="160" alt="tidylandmark" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/thatoneguy006/tidylandmark/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/thatoneguy006/tidylandmark/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/thatoneguy006/tidylandmark/graph/badge.svg)](https://app.codecov.io/gh/thatoneguy006/tidylandmark)

<!-- badges: end -->

Provides a tidy framework for landmark survival analysis, facilitating
the construction of landmark-specific risk sets, incorporation of
longitudinal covariates, and estimation of associations with
time-to-event outcomes. Supports covariate estimation using last
observation carried forward (LOCF) or linear mixed-effects models (LME),
alongside Cox proportional hazards and Fine-Gray competing risks
regression. Offers a consistent and reproducible workflow for conducting
analyses across multiple landmark times.

## Installation

### CRAN

Coming soon…

### Development

You can install the development version of tidylandmark from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("thatoneguy006/tidylandmark")
```

## Use

We illustrate the package’s functionality with a basic example using
data from the Mayo Clinic primary biliary cirrhosis trial. This data was
originally bundled with the `survival` package as
[`survival::pbcseq`](https://rdrr.io/cran/survival/man/pbcseq.html). We
have included a copy of this data split across two datasets,
`pbcseq_baseline` and `pbcseq_visits` for baseline/status and follow-up
visits, respectively.

The data files include information on **312** randomized patients.
Patients are followed after enrollment and have statuses of `0` =
*Censored*, `1` = *Received Transplant*, or `2` = *Died*. A sample of
baseline patient characteristics and final status is shown below:

``` r
library(tidylandmark)
head(pbcseq_baseline)
#>   id trt      age sex futime status
#> 1  1   1 58.76523   f    400      2
#> 2  2   1 56.44627   f   5169      0
#> 3  3   1 70.07255   m   1012      2
#> 4  4   1 54.74059   f   1925      2
#> 5  5   0 38.10541   f   1505      1
#> 6  6   0 66.25873   f   2503      2
```

Laboratory values and clinical statuses monitored longitudinally are
included in `pbcseq_visits`. A total of **1,945** observations for the
**312** randomized patients are included, with a sample shown below:

``` r
head(pbcseq_visits)
#>   id day ascites hepato spiders edema bili chol albumin alk.phos   ast platelet
#> 1  1   0       1      1       1     1 14.5  261    2.60     1718 138.0      190
#> 2  1 192       1      1       1     1 21.3   NA    2.94     1612   6.2      183
#> 3  2   0       0      1       1     0  1.1  302    4.14     7395 113.5      221
#> 4  2 182       0      1       1     0  0.8   NA    3.60     2107 139.5      188
#> 5  2 365       0      1       1     0  1.0   NA    3.55     1711 144.2      161
#> 6  2 768       0      1       1     0  1.9   NA    3.92     1365 144.2      122
#>   protime stage
#> 1    12.2     4
#> 2    11.2     4
#> 3    10.6     3
#> 4    11.0     3
#> 5    11.6     3
#> 6    10.6     3
```

### Basic Example

Here, we specify a landmark analysis setup where we aim to estimate from
landmarks at approximately one through five years post-enrollment. In
this example, we are interested in the six-month period after each
landmark time and thus specify `horizon = 180`.

``` r
# Construct landmark risk sets
lm_dat <- pbcseq_baseline |>
  landmark_data(
    id = id,
    time = futime,
    status = status,
    landmarks = 365 * 1:5,
    horizon = 180
  )

lm_dat |> 
  head()
#> <landmark_tbl> 1 landmark(s): 365
#> Horizon: 180 (relative to each landmark)
#> Subjects: 6 at risk in current rows (312 in source data)
#> Source columns: id = id, time = futime, status = status
#>  landmark n_at_risk n_censored n_event_1 n_event_2
#>       365         6          5         0         1
#> 
#> # A tibble: 6 × 8
#>     .id .landmark .time .status .horizon   trt   age sex  
#>   <int>     <dbl> <dbl>   <int>    <dbl> <int> <dbl> <fct>
#> 1     1       365    35       2      180     1  58.8 f    
#> 2     2       365   180       0      180     1  56.4 f    
#> 3     3       365   180       0      180     1  70.1 m    
#> 4     4       365   180       0      180     1  54.7 f    
#> 5     5       365   180       0      180     0  38.1 f    
#> 6     6       365   180       0      180     0  66.3 f
```

``` r
# Estimate survival/cumulative incidence
lm_dat |>
  landmark_incidence(conf.type = "log-log") |>
  dplyr::filter(time == horizon) |>
  dplyr::select(.landmark, time, estimate_type, cause, 
                estimate, conf.low, conf.high) |> 
  head()
#> Warning: No target events observed for 1 curve. Confidence limits omitted.
#> ℹ landmark 1095, cause 1 event (n = 245)
#> # A tibble: 6 × 7
#>   .landmark  time estimate_type        cause estimate conf.low conf.high
#>       <dbl> <dbl> <chr>                <int>    <dbl>    <dbl>     <dbl>
#> 1       365   180 survival                NA  0.983   0.959       0.993 
#> 2       365   180 cumulative_incidence     1  0.00345 0.000333    0.0180
#> 3       365   180 cumulative_incidence     2  0.0138  0.00463     0.0329
#> 4       730   180 survival                NA  0.935   0.899       0.959 
#> 5       730   180 cumulative_incidence     1  0.0144  0.00482     0.0343
#> 6       730   180 cumulative_incidence     2  0.0504  0.0289      0.0805
```

``` r
# Add longitudinal covariates to the landmark risk sets
lm_cov <- lm_dat |>
  add_landmark_covariates(
    longitudinal_data = dplyr::mutate(pbcseq_visits, log_bili = log(bili)),
    id = id,
    time = day,
    locf = c(ascites, edema),
    lme = c(log_bili, albumin),
    lme_args = list(adjust = ~ age)
  )
#> ℹ Ignored 32 rows of `longitudinal_data` whose `id` is not in `landmark_data`.

lm_cov |> 
  head()
#> <landmark_tbl> 1 landmark(s): 365
#> Horizon: 180 (relative to each landmark)
#> Subjects: 6 at risk in current rows (312 in source data)
#> Source columns: id = id, time = futime, status = status
#> Derived covariates: ascites (LOCF), edema (LOCF), log_bili (LME, adjusted ~age), albumin (LME, adjusted ~age)
#>  landmark n_at_risk n_censored n_event_1 n_event_2
#>       365         6          5         0         1
#> 
#> # A tibble: 6 × 12
#>     .id .landmark .time .status .horizon   trt   age sex   ascites edema
#>   <int>     <dbl> <dbl>   <int>    <dbl> <int> <dbl> <fct>   <int> <dbl>
#> 1     1       365    35       2      180     1  58.8 f           1   1  
#> 2     2       365   180       0      180     1  56.4 f           0   0  
#> 3     3       365   180       0      180     1  70.1 m           0   0.5
#> 4     4       365   180       0      180     1  54.7 f           0   0.5
#> 5     5       365   180       0      180     0  38.1 f           0   0  
#> 6     6       365   180       0      180     0  66.3 f           0   0  
#> # ℹ 2 more variables: log_bili <dbl>, albumin <dbl>
```

``` r
# Fit a cause-specific Cox model at every landmark
fit <- lm_cov |>
  fit_landmark(
    formula = ~ age + log_bili + albumin + edema,
    cause = 2
  )

fit
#> <landmark_fit> Cause-specific Cox model for cause 2 at 5 landmark(s)
#> Formula: ~age + log_bili + albumin + edema
#> Horizon: 180 (relative to each landmark)
#>  landmark n_eligible n_model n_event n_competing fit_status
#>       365        290     290       4           1         ok
#>       730        278     278      14           4         ok
#>      1095        245     245       8           0         ok
#>      1460        225     225       5           2         ok
#>      1825        202     202       5           3         ok
#> 
#> Standard errors treat LME-derived covariates (log_bili, albumin) as known.
#> Use tidy() for coefficients and summary() for hazard ratios.
```

``` r
# Fine-Gray model for death, with transplant as a competing event
lm_cov |>
  fit_landmark(~ age + log_bili + albumin + edema, 
               model = "finegray", cause = 2) |>
  summary() |>
  head()
#> Warning: 1 of 5 landmark models did not fit cleanly.
#> • Landmark 1095 (warning): no competing events: estimates equal the Cox model
#> ℹ Unestimable and failed landmarks have no estimates. See `$model_info` for
#>   details.
#> ℹ Standard errors treat LME-derived covariates as known, so they understate
#>   uncertainty.
#>   Use `bootstrap_landmark()` for intervals that account for this.
#> This message is displayed once per session.
#> # A tibble: 6 × 17
#>   .landmark term  estimate std.error statistic p.value conf.low conf.high origin
#>       <dbl> <chr>    <dbl>     <dbl>     <dbl>   <dbl>    <dbl>     <dbl> <chr> 
#> 1       365 age      1.07     0.0474     1.41  1.59e-1 0.974         1.17 basel…
#> 2       365 log_…    1.63     0.298      1.64  1.00e-1 0.910         2.93 lme   
#> 3       365 albu…    0.128    2.98      -0.689 4.91e-1 0.000370     44.3  lme   
#> 4       365 edema   12.4      1.62       1.55  1.21e-1 0.514       297.   locf  
#> 5       730 age      1.06     0.0303     1.80  7.24e-2 0.995         1.12 basel…
#> 6       730 log_…    3.67     0.290      4.49  7.21e-6 2.08          6.48 lme   
#> # ℹ 8 more variables: n_eligible <int>, n_model <int>, n_event <int>,
#> #   n_competing <int>, .model <chr>, .cause <int>, .fit_status <chr>,
#> #   .message <chr>
```

## Main Functions

- `landmark_data()` builds the landmark data-frame from a supplied
  data-frame
- `landmark_incidence()` computes the survival and cumulative incidence
  estimates
- `add_landmark_covariates()` adds columns for every user-selected
  longitudinal covariate to the landmark data-frame, either by LOCF or
  LME
- `fit_landmark()` fits survival models to each landmark
- `bootstrap_landmark()` bootstraps the entire landmark procedure to
  correct two-stage uncertainty when using the LME approach in
  `add_landmark_covariates()`
