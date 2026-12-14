#' Estimate survival and cumulative incidence at landmarks
#'
#' Calculate nonparametric survival and cumulative-incidence estimates for
#' subjects who remain eligible at each specified landmark time.
#'
#' A landmark is a particular time at which a group of eligible subjects is
#' identified. Survival and cumulative incidence are then estimated using
#' follow-up beginning at that landmark.
#'
#' The function can optionally divide subjects into groups according to a
#' categorical characteristic, such as treatment assignment or sex.
#' Separate estimates are calculated for each group at each landmark.
#'
#' Two types of estimates are returned:
#'
#' * Survival: The probability of remaining free of all configured events.
#' * Cumulative incidence: The probability of experiencing a particular event,
#' accounting for the possibility of experiencing other competing events.
#'
#' All configured event types are included automatically. There is no need
#' to select a particular cause.
#'
#' @param landmark_data A dataset created by [landmark_data()], optionally
#' Estimate survival and cumulative incidence at landmarks
#'
#' Calculate nonparametric survival and cumulative-incidence estimates for
#' subjects who remain eligible at each specified landmark time.
#'
#' A landmark is a particular time at which a group of eligible subjects is
#' identified. Survival and cumulative incidence are then estimated using
#' follow-up beginning at that landmark.
#'
#' The function can optionally divide subjects into groups according to a
#' categorical characteristic, such as treatment assignment or sex.
#' Separate estimates are calculated for each group at each landmark.
#'
#' Two types of estimates are returned:
#'
#' * Survival: The probability of remaining free of all configured events.
#' * Cumulative incidence: The probability of experiencing a particular event,
#' accounting for the possibility of experiencing other competing events.
#'
#' All configured event types are included automatically. There is no need
#' to select a particular cause.
#'
#' @param landmark_data A dataset created by [landmark_data()], optionally
#' supplemented with covariates using [add_landmark_covariates()].
#'
#' @param strata Optional one-sided formula identifying a categorical variable
#' used to divide subjects into groups, such as `~ sex` or `~ treatment`.
#' Factors, character variables, logical variables, and numeric variables
#' containing at most two distinct finite values are supported.
#' Subjects with missing values for this variable are excluded from the
#' corresponding landmark risk set, and a warning is issued.
#'
#' @param conf.level Confidence level for pointwise confidence intervals.
#' The default is 0.95, corresponding to 95% confidence intervals.
#'
#' @param conf.type Method used to calculate confidence intervals.
#' This argument is passed directly to [survival::survfit()].
#' Available options are `"log"` (default), `"log-log"`, `"plain"`,
#' `"logit"`, `"arcsin"`, and `"none"`.
#' Use `"none"` to omit confidence intervals.
#'
#' @returns A tibble containing survival and cumulative-incidence estimates.
#' Each row represents an observed follow-up time for a particular
#' landmark, optional stratum, and outcome.
#'
#' The returned columns include:
#'
#' * `.landmark`: Landmark time defining the risk set.
#' * `strata`: Group membership, when stratification is requested.
#' * `time`: Follow-up time measured from the landmark.
#' * `estimate_type`: Either `"survival"` or `"cumulative_incidence"`.
#' * `cause`: Event code for cumulative incidence; `NA` for survival.
#' * `estimate`: Estimated survival probability or cumulative incidence.
#' * `conf.low`: Lower pointwise confidence limit.
#' * `conf.high`: Upper pointwise confidence limit.
#' * `n.risk`: Number of subjects at risk immediately before the time.
#' * `n.event`: Number of events of interest occurring at the time.
#' * `n.competing`: Number of competing events occurring at the time.
#' * `n.censor`: Number of subjects censored at the time.
#' * `n.included`: Number of subjects initially included in the curve.
#' * `horizon`: Maximum follow-up duration, if configured.
#' * `interval_status`: Indicates whether confidence intervals were fitted,
#' not requested, or omitted because no target events were observed.
#'
#' Confidence intervals are omitted for curves without observed target
#' events. A combined warning identifies these curves.
#'
#' @examples
#' subjects <- data.frame(
#' id = 1:6,
#' day = c(1, 2, 3, 4, 5, 6),
#' event = c(1, 2, 0, 1, 2, 0),
#' arm = rep(c('A', 'B'), 3)
#' )
#'
#' subjects |>
#' landmark_data(
#' id,
#' day,
#' event,
#' landmarks = c(0, 2),
#' horizon = 3
#' ) |>
#' landmark_incidence(
#' strata = ~ arm,
#' conf.type = 'log-log'
#' )
#'
#' @export
landmark_incidence <- function(
    landmark_data,
    strata = NULL,
    conf.level = 0.95,
    conf.type = 'log'
) {
  # Confirm that the supplied dataset is a valid landmark dataset
  lm_check_intact(landmark_data, 'landmark_data')

  # Retrieve the settings originally used to construct the landmark dataset
  cfg <- landmark_config(landmark_data)

  # Identify every event type that was configured in the original dataset
  codes <- cfg$event_codes

  # Confirm valid confidence level
  if (
    !is.numeric(conf.level) ||
    length(conf.level) != 1L ||
    !is.finite(conf.level) ||
    conf.level <= 0 ||
    conf.level >= 1
  ) {
    cli::cli_abort(
      '{.arg conf.level} must be a number strictly between 0 and 1.'
    )
  }

  # Define the confidence-interval methods supported by survfit()
  valid_conf_types <- c(
    'log',
    'log-log',
    'plain',
    'logit',
    'arcsin',
    'none'
  )

  # Reject unsupported confidence-interval methods before fitting any curves
  if (
    !is.character(conf.type) ||
    length(conf.type) != 1L ||
    is.na(conf.type) ||
    !conf.type %in% valid_conf_types
  ) {
    cli::cli_abort(
      '{.arg conf.type} must be one of {.val {valid_conf_types}}.'
    )
  }

  # Convert the landmark dataset to a tibble for consistent data handling
  data <- tibble::as_tibble(landmark_data)

  # Check fundamental requirements of the landmark outcome data
  if (
    !is.numeric(data$.time) ||
    any(!is.finite(data$.time) | data$.time <= 0) ||
    !is.numeric(data$.status) ||
    !all(data$.status %in% c(0L, codes)) ||
    !is.numeric(data$.landmark) ||
    !all(data$.landmark %in% cfg$landmarks) ||
    anyNA(data$.id) ||
    anyDuplicated(data[c('.landmark', '.id')]) > 0L
  ) {
    cli::cli_abort(
      'Invalid landmark outcomes or subject identifiers. Rebuild with {.fn landmark_data}.'
    )
  }

  # Retain only columns needed to estimate survival/cumulative incidence
  rows <- data[c('.landmark', '.time', '.status')]

  # By default, separate curves are fitted for each landmark
  groups <- '.landmark'

  # Process the optional stratification variable
  if (!is.null(strata)) {
    # Require a one-sided formula containing exactly one variable name
    if (
      !rlang::is_formula(strata, lhs = FALSE) ||
      !rlang::is_symbol(rlang::f_rhs(strata))
    ) {
      cli::cli_abort(
        '{.arg strata} must name one covariate, for example {.code ~ sex}.'
      )
    }

    # Extract the variable name from the formula
    column <- rlang::as_name(rlang::f_rhs(strata))

    # Confirm that the variable is available and is an eligible covariate
    if (
      !column %in% setdiff(names(data), lm_reserved_cols) ||
      column %in% cfg$covariates$column[
        cfg$covariates$method == 'lme'
      ]
    ) {
      cli::cli_abort(
        '{.arg strata} must name a baseline or LOCF covariate.'
      )
    }

    # Retrieve the observed values of the selected stratification variable
    value <- data[[column]]

    # Numeric variables are allowed only when they contain no more than
    # two distinct non-missing values and all observed values are finite
    binary <- is.numeric(value) &&
      all(is.finite(stats::na.omit(value))) &&
      dplyr::n_distinct(
        value,
        na.rm = TRUE
      ) <= 2L

    # Require a categorical variable or an eligible binary numeric variable
    if (
      !is.null(dim(value)) ||
      !(
        is.factor(value) ||
        is.character(value) ||
        is.logical(value) ||
        binary
      )
    ) {
      cli::cli_abort(
        '{.arg strata} must select a categorical or binary covariate.'
      )
    }

    # Add the selected variable to the working dataset
    rows$strata <- value

    # Identify subjects with missing values for the stratification variable
    missing <- is.na(value)

    # Exclude observations with missing stratum values
    if (any(missing)) {
      cli::cli_warn(
        'Omitting {sum(missing)} landmark row{?s} with missing {.arg strata}.'
      )
      rows <- rows[!missing, ]
    }

    # Add stratum membership to the grouping variables
    groups <- c(groups, 'strata')
  }

  # Return a correctly typed empty result without calling survfit().
  # Preserve the landmark and optional stratum types from the input data.
  if (nrow(rows) == 0L) {
    return(dplyr::bind_cols(
      rows[FALSE, groups, drop = FALSE],
      tibble::tibble(
        time = numeric(),
        estimate_type = character(),
        cause = c(NA_integer_, codes)[FALSE],
        estimate = numeric(),
        conf.low = numeric(),
        conf.high = numeric(),
        n.risk = numeric(),
        n.event = numeric(),
        n.censor = numeric(),
        n.competing = numeric(),
        n.included = integer(),
        interval_status = character(),
        horizon = numeric()
      )
    ))
  }

  # Fit survival and cumulative-incidence curves separately within each
  # landmark-stratum combination
  curves <- rows |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::group_modify(
      \(.x, .y) lm_incidence_curve(
        rows = .x,
        codes = codes,
        conf.level = conf.level,
        conf.type = conf.type
      )
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(horizon = cfg$horizon %||% NA_real_)

  # Identify curves for which confidence intervals were omitted because
  # no events of the relevant type were observed
  sparse <- curves[curves$interval_status == 'no_target_events', ]

  # Issue one combined warning rather than a separate warning for every
  # affected landmark, stratum, and endpoint
  if (nrow(sparse)) {
    # Keep one record per affected curve
    sparse <- unique(sparse[c(groups, 'estimate_type', 'cause', 'n.included')])

    # Begin constructing a readable description of each affected curve
    where <- paste('landmark', sparse$.landmark)

    # Include stratum membership when stratification was requested
    if (!is.null(strata)) {
      where <- paste0(where, ', ', column, ' = ', sparse$strata)
    }

    # Identify whether the affected curve represents overall survival
    # or cumulative incidence for a particular event code
    event <- ifelse(
      sparse$estimate_type == 'survival',
      'any event',
      paste('cause', sparse$cause, 'event')
    )

    # Include the starting sample size for each affected curve
    details <- paste0(where, ', ', event, ' (n = ', sparse$n.included, ')')

    # Inform the user that confidence intervals were omitted
    cli::cli_warn(
      c(
        'No target events observed for {nrow(sparse)} curve{?s}. Confidence limits omitted.',
        'i' = '{paste(details, collapse = "; ")}'
      ),
      class = 'tidylandmark_no_target_events'
    )
  }

  # Return all survival and cumulative-incidence estimates
  curves
}

# Fit survival and cumulative-incidence curves for one landmark-stratum group.
lm_incidence_curve <- function(rows, codes, conf.level, conf.type) {
  # Identify whether any events occurred in this group
  all_censored <- all(rows$.status == 0L)

  # Represent event types as a factor for Aalen-Johansen estimation.
  # When all subjects are censored, use a standard Kaplan-Meier fit instead.
  rows$event <- if (all_censored) {
    rows$.status > 0L
  } else {
    factor(rows$.status, levels = c(0L, codes))
  }

  # Fit one curve using the observations from this landmark-stratum group
  fit <- survival::survfit(
    survival::Surv(.time, event) ~ 1,
    data = rows,
    conf.int = conf.level,
    conf.type = conf.type
  )

  # Define the endpoints to return: event-free survival followed by
  # cumulative incidence for every configured event code
  causes <- c(NA_integer_, codes)

  # Extract probabilities and event counts into a consistent structure
  if (all_censored) {
    # Without events, survival remains 1 and all cumulative incidences are 0
    estimates <- cbind(
      fit$surv,
      matrix(0, nrow = length(fit$time), ncol = length(codes))
    )

    # No target events occurred for any endpoint
    events <- matrix(
      0,
      nrow = length(fit$time),
      ncol = length(causes)
    )

    # Extract the number at risk and censored at each observed time
    n_risk <- fit$n.risk
    n_censor <- fit$n.censor

    # Confidence intervals are omitted for curves without target events
    lower <- upper <- matrix(
      NA_real_,
      nrow = length(fit$time),
      ncol = length(causes)
    )
  } else {
    # Identify the fitted states corresponding to survival and each cause
    states <- match(
      c('(s0)', as.character(codes)),
      fit$states
    )

    # Stop if the expected states are not available
    if (anyNA(states)) {
      cli::cli_abort(
        'Could not match configured event codes to fitted states.'
      )
    }

    # Extract survival and cumulative-incidence probabilities
    estimates <- fit$pstate[, states, drop = FALSE]

    # Initialize event counts for every endpoint.
    # This also accommodates configured causes with no observed events.
    events <- matrix(
      0,
      nrow = length(fit$time),
      ncol = length(causes)
    )

    # Match configured event codes to the fitted event-count columns
    event_index <- match(
      as.character(codes),
      colnames(fit$n.event)
    )

    # Extract counts for causes represented in the fitted event matrix
    observed <- which(!is.na(event_index))
    if (length(observed)) {
      events[, observed + 1L] <- fit$n.event[
        ,
        event_index[observed],
        drop = FALSE
      ]
    }

    # For survival, every event type is an event of interest
    events[, 1L] <- rowSums(events[, -1L, drop = FALSE])

    # Extract the number at risk in the initial event-free state
    n_risk <- if (is.matrix(fit$n.risk)) {
      fit$n.risk[, match('(s0)', fit$states)]
    } else {
      fit$n.risk
    }

    # Extract censoring counts from the initial event-free state
    n_censor <- if (is.matrix(fit$n.censor)) {
      fit$n.censor[, 1L]
    } else {
      fit$n.censor
    }

    # Extract confidence intervals for each endpoint.
    # When disabled, retain missing values in the output.
    if (conf.type == 'none') {
      lower <- upper <- matrix(
        NA_real_,
        nrow = length(fit$time),
        ncol = length(causes)
      )
    } else {
      lower <- fit$lower[, states, drop = FALSE]
      upper <- fit$upper[, states, drop = FALSE]
    }
  }

  # Calculate the total number of events at each observed time
  total_events <- events[, 1L]

  # Construct one curve for survival and one for each event type
  curves <- lapply(
    seq_along(causes),
    \(index) {
      # Identify whether this curve represents survival or cumulative incidence
      survival <- is.na(causes[index])

      # Extract the number of events relevant to this curve
      target_events <- events[, index]

      # Determine whether any target events occurred during follow-up
      no_target_events <- all(target_events == 0)

      # Determine whether confidence intervals should be returned
      interval_status <- if (conf.type == 'none') {
        'not_requested'
      } else if (no_target_events) {
        'no_target_events'
      } else {
        'fitted'
      }

      # Construct the output for this endpoint
      tibble::tibble(
        time = fit$time,
        estimate_type = if (survival) {
          'survival'
        } else {
          'cumulative_incidence'
        },
        cause = causes[index],
        estimate = unname(estimates[, index]),
        conf.low = if (no_target_events) {
          NA_real_
        } else {
          unname(lower[, index])
        },
        conf.high = if (no_target_events) {
          NA_real_
        } else {
          unname(upper[, index])
        },
        n.risk = unname(n_risk),
        n.event = unname(target_events),
        n.censor = unname(n_censor),
        n.competing = if (survival) {
          0
        } else {
          unname(total_events - target_events)
        },
        n.included = nrow(rows),
        interval_status = interval_status
      )
    }
  )

  # Combine the endpoint-specific curves into one tibble
  dplyr::bind_rows(curves)
}
