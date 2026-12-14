# Tests for landmark_incidence() returning survival and all configured causes.

test_that('Kaplan-Meier curves restart at each landmark and retain horizon events', {
  x <- data.frame(id = 1:4, t = c(1, 2, 2, 5), s = c(0, 1, 0, 1))
  lm <- landmark_data(x, id, t, s, landmarks = c(0, 1), horizon = 2)

  out <- landmark_incidence(lm)
  km <- dplyr::filter(out, .data$estimate_type == 'survival')

  expect_equal(km$.landmark, c(0, 0, 1, 1))
  expect_equal(km$time, c(1, 2, 1, 2))
  expect_equal(km$horizon, rep(2, 4))
  expect_false(any(c('n.eligible', 'n.missing_strata') %in% names(out)))
  expect_equal(km$n.included, c(4L, 4L, 3L, 3L))
  expect_equal(km$n.competing, numeric(4))
  expect_equal(km$estimate, c(1, 2 / 3, 2 / 3, 2 / 3))
  expect_equal(km$n.risk, c(4, 3, 3, 1))
  expect_equal(km$n.censor, c(1, 2, 1, 1))
  expect_equal(km$n.event, c(0, 1, 1, 0))
  expect_true(all(is.na(km$cause)))

  # With one configured event, cumulative incidence complements survival.
  cif <- dplyr::filter(out, .data$estimate_type == 'cumulative_incidence')
  expect_equal(cif$cause, rep(1L, 4))
  expect_equal(cif$estimate, 1 - km$estimate)

  narrower <- landmark_incidence(lm, conf.level = 0.5) |>
    dplyr::filter(.data$estimate_type == 'survival')
  expect_gt(narrower$conf.low[2], km$conf.low[2])
})

test_that('Aalen-Johansen retains competing events and absent target causes', {
  x <- data.frame(id = 1:5, t = c(1, 1, 2, 3, 4), s = c(2, 1, 0, 2, 1))
  x$s <- factor(x$s, levels = 0:2, labels = c('censored', 'death', 'transplant'))
  lm <- landmark_data(x, id, t, s, landmarks = c(0, 3))

  expect_warning(
    out <- landmark_incidence(lm),
    class = 'tidylandmark_no_target_events'
  )

  # The function now returns survival and every configured cause automatically.
  expect_setequal(unique(out$estimate_type), c('survival', 'cumulative_incidence'))
  expect_setequal(
    unique(out$cause[out$estimate_type == 'cumulative_incidence']),
    c(1L, 2L)
  )

  cif <- dplyr::filter(
    out,
    .data$estimate_type == 'cumulative_incidence',
    .data$cause == 2L
  )
  expect_equal(cif$estimate, c(0.2, 0.2, 0.5, 0.5, 0))
  expect_equal(cif$n.event, c(1, 0, 1, 0, 0))
  expect_equal(cif$n.competing, c(1, 0, 0, 1, 1))
  expect_equal(cif$interval_status, c(rep('fitted', 4), 'no_target_events'))
  expect_true(is.na(cif$conf.low[5]) && is.na(cif$conf.high[5]))
  expect_equal(cif$n.risk, c(5, 3, 2, 1, 1))
  expect_equal(cif$n.censor, c(0, 1, 0, 0, 0))
  expect_lt(cif$conf.low[1], cif$estimate[1])
  expect_gt(cif$conf.high[1], cif$estimate[1])
  expect_gte(cif$conf.high[1], cif$estimate[1])
  expect_lte(cif$conf.high[1], 1)

  # For each landmark and time, survival plus all CIFs sums to one.
  totals <- out |>
    dplyr::group_by(.data$.landmark, .data$time) |>
    dplyr::summarise(total = sum(.data$estimate), .groups = 'drop')
  expect_equal(totals$total, rep(1, nrow(totals)), tolerance = 1e-8)
})

test_that('strata use baseline or current LOCF values and omit missing rows', {
  x <- data.frame(id = 1:3, t = 3:5, s = c(1, 0, 1), arm = c(1, 0, 0))
  lm <- landmark_data(x, id, t, s, landmarks = c(0, 2))

  by_arm <- suppressWarnings(landmark_incidence(lm, ~ arm)) |>
    dplyr::filter(.data$estimate_type == 'survival')
  expect_equal(by_arm$strata, c(0, 0, 1, 0, 0, 1))

  visits <- data.frame(
    id = c(1L, 1L, 2L),
    day = c(0, 1, 0),
    group = factor(c('A', 'B', 'B'))
  )
  lm <- add_landmark_covariates(lm, visits, id, day, locf = group)

  # Capture both the missing-stratum warning and the sparse-curve warning.
  warnings <- list()
  out <- withCallingHandlers(
    landmark_incidence(lm, ~ group),
    warning = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart('muffleWarning')
    }
  )
  expect_true(any(vapply(warnings, function(w) grepl('2 landmark rows', conditionMessage(w)), logical(1))))
  expect_true(any(vapply(warnings, inherits, logical(1), 'tidylandmark_no_target_events')))

  km <- dplyr::filter(out, .data$estimate_type == 'survival')
  expect_false(any(c('n.eligible', 'n.missing_strata') %in% names(out)))
  expect_equal(km$n.included, c(1L, 1L, 2L, 2L))
  expect_equal(km$strata, factor(c('A', 'B', 'B', 'B')))
  expect_equal(km$n.risk, c(1, 1, 2, 1))
  expect_equal(km$estimate, c(0, 1, 0.5, 0.5))

  expect_error(landmark_incidence(lm, ~ .time), 'covariate')
  expect_error(landmark_incidence(lm, ~ arm + group), 'one covariate')
  lm$age <- rep(c(20, 30, 40), 2)
  expect_error(landmark_incidence(lm, ~ age), 'categorical')
  expect_error(landmark_incidence(lm, conf.level = 1), 'conf.level')

  empty <- landmark_incidence(lm[FALSE, ], ~ group)
  expect_equal(empty, out[FALSE, ])
  expect_type(empty$time, 'double')
  expect_type(empty$cause, 'integer')
  expect_type(empty$n.included, 'integer')
  expect_s3_class(empty$strata, 'factor')
  expect_identical(levels(empty$strata), levels(out$strata))
})

test_that('all-censored groups have flat curves', {
  x <- data.frame(id = 1:2, t = 3:4, s = 1:2)
  lm <- landmark_data(x, id, t, s, landmarks = 0, horizon = 1)

  expect_warning(
    out <- landmark_incidence(lm),
    class = 'tidylandmark_no_target_events'
  )
  cif <- dplyr::filter(
    out,
    .data$estimate_type == 'cumulative_incidence',
    .data$cause == 1L
  )
  expect_equal(cif$estimate, 0)
  expect_true(all(is.na(cif$conf.high)))

  x$s <- 0
  lm <- landmark_data(x, id, t, s, landmarks = 0)
  expect_warning(
    out <- landmark_incidence(lm),
    class = 'tidylandmark_no_target_events'
  )
  km <- dplyr::filter(out, .data$estimate_type == 'survival')
  expect_equal(km$estimate, c(1, 1))
  expect_true(all(is.na(km$conf.low) & is.na(km$conf.high)))
  expect_true(all(is.na(km$cause) & is.na(km$horizon)))
  expect_true(all(out$interval_status == 'no_target_events'))
  expect_true(all(out$estimate[out$estimate_type == 'cumulative_incidence'] == 0))
})

