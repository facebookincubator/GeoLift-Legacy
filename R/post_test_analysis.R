# Copyright (c) Meta Platforms, Inc. and its affiliates.
# This source code is licensed under the MIT license found in the
# LICENSE file in the root directory of this source tree.

# Includes function ASCMExecution, GeoLift, print.GeoLift, cumulative_lift,
# summary.GeoLift, print.summary.GeoLift

#' Augsynth execution.
#'
#' @description
#' `r lifecycle::badge("stable")`
#'
#' `ASCMExecution` executes the augmented synthetic controls package.
#'
#' @param data A data.frame containing the historical conversions by
#' geographic unit. It requires a "locations" column with the geo name,
#' a "Y" column with the outcome data (units), a time column with the indicator
#' of the time period (starting at 1), and covariates.
#' @param treatment_locations Vector of treatment locations.
#' @param treatment_start_time Time index of the start of the treatment.
#' @param treatment_end_time Time index of the end of the treatment.
#' @param Y_id Name of the outcome variable (String).
#' @param time_id Name of the time variable (String).
#' @param location_id Name of the location variable (String).
#' @param X Vector with covariates names.
#' @param model A string indicating the outcome model used to augment the Augmented
#' Synthetic Control Method. Augmentation through a prognostic function can improve
#' fit and reduce L2 imbalance metrics.
#' \itemize{
#'          \item{"None":}{ ASCM is not augmented by a prognostic function. Defualt.}
#'          \item{"Ridge":}{ Augments with a Ridge regression. Recommended to improve fit
#'                           for smaller panels (less than 40 locations and 100 time-stamps.))}
#'          \item{"GSYN":}{ Augments with a Generalized Synthetic Control Method. Recommended
#'                          to improve fit for larger panels (more than 40 locations and 100
#'                          time-stamps. }
#'          \item{"best:}{ Fits the model with the lowest Scaled L2 Imbalance.}
#'          }
#' @param fixed_effects A logic flag indicating whether to include unit fixed
#' effects in the model. Set to TRUE by default.
#'
#' @return
#' List object that contains:
#'          \itemize{
#'          \item{"augsynth_model":}{ Generalized Augmented Sunthetic Controls results.}
#'          \item{"data":}{ Properly formatted data to fit GeoLift.}
#'          \item{"treatment_locations":}{ Treatment locations being used in lower case.}
#'          }
#' @export
ASCMExecution <- function(
    data,
    treatment_locations,
    treatment_start_time,
    treatment_end_time,
    Y_id = "Y",
    time_id = "time",
    location_id = "location",
    X = c(),
    model = "none",
    fixed_effects = TRUE) {
  data <- data %>%
    dplyr::rename(
      time = time_id,
      Y = Y_id,
      location = location_id
    ) %>%
    dplyr::mutate(
      location = tolower(location)
    ) %>%
    dplyr::filter(
      time <= treatment_end_time
    )

  treatment_locations <- tolower(treatment_locations)

  geo_data <- fn_treatment(data,
    locations = treatment_locations,
    treatment_start_time,
    treatment_end_time
  )

  if (length(X) == 0) {
    formula <- as.formula("Y ~ D")
  } else if (length(X) > 0) {
    formula <- as.formula(paste(
      "Y ~ D |",
      sapply(list(X),
        paste,
        collapse = "+"
      )
    ))
  }

  augsynth_model <- suppressMessages(augsynth::augsynth(
    form = formula,
    unit = location,
    time = time,
    data = geo_data,
    t_int = treatment_start_time,
    progfunc = model,
    scm = TRUE,
    fixedeff = fixed_effects,
  ))

  return(list(
    augsynth_model = augsynth_model,
    data = geo_data,
    treatment_locations = treatment_locations
  ))
}

#' GeoLift inference calculation.
#'
#' @description
#' `r lifecycle::badge("stable")`
#'
#' `GeoLift` performs inference for a geo-test.
#'
#' @param Y_id Name of the outcome variable (String).
#' @param time_id Name of the time variable (String).
#' @param location_id Name of the location variable (String).
#' @param X List of names of covariates.
#' @param data A data.frame containing the historical conversions by
#' geographic unit. It requires a "locations" column with the geo name,
#' a "Y" column with the outcome data (units), a time column with the indicator
#' of the time period (starting at 1), and covariates.
#' @param locations List of test locations.
#' @param treatment_start_time Time index of the start of the treatment.
#' @param treatment_end_time Time index of the end of the treatment.
#' @param alpha Significance level. Set to 0.1 by default.
#' @param model A string indicating the outcome model used to augment the Augmented
#' Synthetic Control Method. Augmentation through a prognostic function can improve
#' fit and reduce L2 imbalance metrics.
#' \itemize{
#'          \item{"None":}{ ASCM is not augmented by a prognostic function. Defualt.}
#'          \item{"Ridge":}{ Augments with a Ridge regression. Recommended to improve fit
#'                           for smaller panels (less than 40 locations and 100 time-stamps.))}
#'          \item{"GSYN":}{ Augments with a Generalized Synthetic Control Method. Recommended
#'                          to improve fit for larger panels (more than 40 locations and 100
#'                          time-stamps. }
#'          \item{"best:}{ Fits the model with the lowest Scaled L2 Imbalance.}
#'          }
#' @param fixed_effects A logic flag indicating whether to include unit fixed
#' effects in the model. Set to TRUE by default.
#' @param ConfidenceIntervals A logic flag indicating whether to estimate confidence intervals.
#' Set to FALSE by default.
#' @param method A string indicating the method used to calculate the
#' aggregate ATT Confidence Intervals.
#' \itemize{
#'          \item{"conformal":}{ Conformal Inference. Defualt.}
#'          \item{"jackknife+":}{ Jackknife+ (exclusively for stat_test = "Total").}
#' }
#' @param grid_size Number of grid points to use when inverting the hypothesis
#' test for Conformal Inference. Set to 250 by default.
#' @param stat_test A string indicating the test statistic.
#' \itemize{
#'          \item{"Total":}{ The test statistic is the sum of all treatment effects, i.e. abs(sum(x)). Default.}
#'          \item{"Negative":}{ One-sided test against positive effects i.e. -sum(x).
#'          Recommended for Negative Lift tests.}
#'          \item{"Positive":}{ One-sided test against negative effects i.e. sum(x).
#'          Recommended for Positive Lift tests.}
#' }
#' @param conformal_type Type of conformal inference used. Can be either "iid" for Independent and identically
#' distributed or "block" for moving block permutations. Set to "block" by default.
#' @param ns Number of resamples for "iid" permutations if `conformal_type = "iid`. Set to 1000 by default.
#' @param daily_intervals A logic flag indicating whether to also work out the interval and the
#' p-value of each test period. They take most of the computing time, and only the plots and the
#' daily table in \code{summary()} use them: the lift, its p-value and its confidence interval
#' don't. FALSE by default. Plots then work them out when they are drawn, and
#' \code{DailyIntervals()} adds them to a GeoLift object.
#'
#' @return
#' GeoLift object that contains:
#'          \itemize{
#'          \item{"results":}{ Generalized Augmented Sunthetic Controls results.}
#'          \item{"inference":}{ Data frame with inference statistics (ATT, Lift, p-value, and Confidence Interval.)}
#'          \item{"data":}{ Input data.}
#'          \item{"y_obs":}{ Observed outcome metric.}
#'          \item{"y_hat":}{ Counterfactual outcome metric.}
#'          \item{"ATT":}{ ATT estimate.}
#'          \item{"ATT_se":}{ Standrd Error of the ATT estimate.}
#'          \item{"TreatmentStart":}{ Time id of treatment start.}
#'          \item{"TreatmentEnd":}{ Time id of treatment end.}
#'          \item{"test_id":}{ List of names of the test locations.}
#'          \item{"incremental":}{ Incremental outcome units (Obersved - Counterfactual).}
#'          \item{"Y_id":}{ Name of the outcome variable.}
#'          \item{"summary":}{ Model's Summary.}
#'          \item{"ConfidenceIntervals":}{ Flag indicating whether CI will be included.}
#'          \item{"lower_bound":}{ Lower confidence interval.}
#'          \item{"upper_bound":}{ Upper confidence interval.}
#'          }
#'
#' @order 1
#' @export
GeoLift <- function(Y_id = "Y",
                    time_id = "time",
                    location_id = "location",
                    X = c(),
                    data,
                    locations,
                    treatment_start_time,
                    treatment_end_time,
                    alpha = 0.1,
                    model = "none",
                    fixed_effects = TRUE,
                    ConfidenceIntervals = FALSE,
                    method = "conformal",
                    grid_size = 250,
                    stat_test = "Total",
                    conformal_type = "block",
                    ns = 1000,
                    daily_intervals = FALSE) {
  # Optimizing model based on Scaled L2 Score
  if (model == "best") {
    ascm_imbalances <- list()
    for (progfunc in c("none", "ridge", "GSYN")) {
      if (length(locations) == 1 & progfunc == "GSYN") {
        ascm_imbalances[[progfunc]] <- list("scaled_l2_imbalance" = 1)
      } else {
        ascm <- tryCatch(
          expr = {
            ASCMExecution(
              data = data,
              treatment_locations = locations,
              treatment_start_time = treatment_start_time,
              treatment_end_time = treatment_end_time,
              Y_id = Y_id,
              time_id = time_id,
              location_id = location_id,
              X = X,
              model = progfunc,
              fixed_effects = fixed_effects
            )$augsynth_model
          },
          error = function(e) {
            list("scaled_l2_imbalance" = 1)
          }
        )
        ascm_imbalances[[eval(progfunc)]] <- round(ascm$scaled_l2_imbalance, 3)
      }
    }

    if (ascm_imbalances$none > ascm_imbalances$GSYN & ascm_imbalances$ridge > ascm_imbalances$GSYN) {
      message("Selected GSYN as best model.")
      model <- "GSYN"
    } else if (ascm_imbalances$none > ascm_imbalances$ridge & ascm_imbalances$GSYN > ascm_imbalances$ridge) {
      message("Selected Ridge as best model.")
      model <- "ridge"
    } else {
      message("Selected model without prognostic function as best model.")
      model <- "none"
    }
  }
  augsynth_result_list <- ASCMExecution(
    data = data,
    treatment_locations = locations,
    treatment_start_time = treatment_start_time,
    treatment_end_time = treatment_end_time,
    Y_id = Y_id,
    time_id = time_id,
    location_id = location_id,
    X = X,
    model = model,
    fixed_effects = fixed_effects
  )

  augsyn <- augsynth_result_list$augsynth_model
  data_aux <- augsynth_result_list$data
  locations <- augsynth_result_list$treatment_locations

  inference_df <- data.frame(matrix(ncol = 5, nrow = 0))
  colnames(inference_df) <- c(
    "ATT",
    "Perc.Lift",
    "pvalue",
    "Lower.Conf.Int",
    "Upper.Conf.Int"
  )

  if (tolower(stat_test) == "total") {
    side_of_test <- "two_sided"
    alternative_hypothesis <- NULL
  } else if (tolower(stat_test) == "negative" | tolower(stat_test) == "positive") {
    side_of_test <- "one_sided"
    alternative_hypothesis <- stat_test
  } else {
    stop("stat_test must be one of {'total', 'negative', 'positive'}.")
  }
  stat_func <- type_of_test(
    side_of_test = side_of_test,
    alternative_hypothesis = alternative_hypothesis
  )

  caution_short_block_test(
    periods = ncol(augsyn$data$X) + ncol(augsyn$data$y),
    alpha = alpha,
    conformal_type = conformal_type
  )

  sum_augsyn <- conformal_summary(augsyn,
    alpha = alpha,
    stat_func = stat_func,
    type = conformal_type,
    ns = ns,
    daily_intervals = daily_intervals
  )

  # Confidence Intervals
  if (ConfidenceIntervals == FALSE) {
    ci <- c(NA, NA)
  } else if (ConfidenceIntervals == TRUE) {
    if (!(tolower(method) %in% c("conformal", "jackknife+"))) {
      stop("method must be one of {'conformal', 'jackknife+'}")
    } else {
      if (tolower(stat_test) != "total") {
        method <- "conformal" # jackknife+ is exclusively for "Total"
      }
      ci <- ConfIntervals(
        augsynth = augsyn,
        treatment_start_time = treatment_start_time,
        treatment_end_time = treatment_end_time,
        alpha = alpha,
        stat_func = stat_func,
        method = tolower(method),
        grid_size = grid_size,
        conformal_type = conformal_type,
        ns = ns
      )
    }
  }

  if (paste(augsyn$call)[1] == "single_augsynth") {
    mean <- sum_augsyn[["average_att"]][["Estimate"]]
    se <- sum_augsyn[["average_att"]][["Std.Error"]]

    loc_id <- c(which(augsyn$data$trt == 1))
    locs_id <- as.data.frame(loc_id, nrow = length(loc_id))
    locs_id$name <- unlist(unique(data_aux$location)[c(which(augsyn$data$trt == 1))])

    y_obs <- c(augsyn$data$X[loc_id, ], augsyn$data$y[loc_id, ])
    y_hat <- predict(augsyn, att = FALSE)
    ATT <- predict(augsyn, att = TRUE)
    ATT_se <- sum_augsyn$att$Std.Error

    pred_conversions <- predict(augsyn)[treatment_start_time:treatment_end_time]

    if (length(locations) == 1) {
      lift <- (sum(augsyn$data$y[loc_id, ]) - sum(pred_conversions)) /
        abs(sum(pred_conversions))
    } else if (length(locations) > 1) {
      lift <- (sum(colMeans(augsyn$data$y[loc_id, , drop = FALSE])) -
        sum(pred_conversions)) /
        abs(sum(pred_conversions))
    }

    incremental <- sum(augsyn$data$y[loc_id, ]) - (sum(pred_conversions) * length(loc_id))

    inference_df <- inference_df %>% dplyr::add_row(
      ATT = mean,
      Perc.Lift = 100 * round(lift, 3),
      pvalue = sum_augsyn$average_att$p_val,
      Lower.Conf.Int = ci[1],
      Upper.Conf.Int = ci[2]
    )
  }

  res <- list(
    "results" = augsyn,
    "inference" = inference_df,
    "data" = data_aux,
    "y_obs" = y_obs,
    "y_hat" = y_hat,
    "ATT" = ATT,
    "ATT_se" = ATT_se,
    "TreatmentStart" = treatment_start_time,
    "TreatmentEnd" = treatment_end_time,
    "test_id" = locs_id,
    "incremental" = incremental,
    "Y_id" = Y_id,
    "summary" = sum_augsyn,
    "ConfidenceIntervals" = ConfidenceIntervals,
    "lower_bound" = ci[1] * ncol(augsyn$data$y) * nrow(locs_id),
    "upper_bound" = ci[2] * ncol(augsyn$data$y) * nrow(locs_id),
    "df_weights" = data.frame(
      location = dimnames(augsyn$weights)[[1]],
      weight = unname(augsyn$weights[, 1])
    ),
    "stat_test" = stat_test,
    "daily_intervals" = list(
      done = daily_intervals,
      alpha = alpha,
      stat_func = stat_func,
      type = conformal_type,
      ns = ns
    )
  )

  class(res) <- c("GeoLift", class(res))

  return(res)
}


#' Summary of an augsynth model with or without the interval of each test period
#'
#' `summary.augsynth()` refits the model for every value on a grid, once per test period, to get
#' the interval of each period. Without them, only the p-value of the whole test is left, which
#' takes a single refit.
#'
#' @param augsynth Augsynth object.
#' @param alpha Significance level.
#' @param stat_func Function to compute the test statistic.
#' @param type Type of conformal inference used, "iid" or "block".
#' @param ns Number of resamples for "iid" permutations.
#' @param daily_intervals Whether to work out the interval of each test period.
#'
#' @return A `summary.augsynth` object. Without the daily intervals, `lower_bound`, `upper_bound`
#' and `p_val` are NA in `att`. Everything else is the same.
#'
#' @noRd
conformal_summary <- function(augsynth, alpha, stat_func, type, ns, daily_intervals) {
  if (daily_intervals) {
    return(augsynth_summary(augsynth, alpha = alpha, stat_func = stat_func, type = type, ns = ns))
  }

  # The p-value of no effect in any test period, as in augsynth:::conformal_inf()
  wide_data <- augsynth$data
  wide_data$X <- cbind(wide_data$X, wide_data$y)
  wide_data$y <- matrix(1, nrow = nrow(wide_data$X), ncol = 1)
  p_val <- augsynth:::compute_permute_pval(
    wide_data = wide_data,
    ascm = augsynth,
    h0 = 0,
    post_length = ncol(augsynth$data$y),
    type = type,
    q = 1,
    ns = ns,
    stat_func = stat_func
  )

  summ <- augsynth_summary(augsynth, inf_type = "none")
  summ$att <- data.frame(
    Time = summ$att$Time,
    Estimate = summ$att$Estimate,
    lower_bound = NA_real_,
    upper_bound = NA_real_,
    p_val = NA_real_
  )
  rownames(summ$att) <- summ$att$Time
  summ$average_att$p_val <- p_val
  summ$average_att$lower_bound <- NA_real_
  summ$average_att$upper_bound <- NA_real_
  summ$inf_type <- "conformal"
  summ$alpha <- alpha

  return(summ)
}


#' Summary of an augsynth model with one or more test locations
#'
#' In some versions of `augsynth`, `summary()` stops with an error if there is more than one test
#' location, because its `treated_table()` takes the outcomes of all of them where it needs their
#' average. This runs the same `summary.augsynth()` with a `treated_table()` that averages them.
#' `augsynth` itself isn't changed, and its own function is used if it works.
#'
#' @param augsynth Augsynth object.
#' @param ... Arguments passed to `summary.augsynth()`.
#'
#' @return A `summary.augsynth` object.
#'
#' @noRd
augsynth_summary <- function(augsynth, ...) {
  namespace <- asNamespace("augsynth")
  works <- !exists("treated_table", envir = namespace, inherits = FALSE) ||
    !inherits(try(namespace$treated_table(augsynth), silent = TRUE), "try-error")
  if (works) {
    return(summary(augsynth, ...))
  }

  summary_augsynth <- namespace$summary.augsynth
  environment(summary_augsynth) <- list2env(
    list(treated_table = average_treated_table),
    parent = namespace
  )
  return(summary_augsynth(augsynth, ...))
}


#' Outcomes of the test locations and their synthetic control in each period
#'
#' The table that `augsynth:::treated_table()` gives, with the average of all test locations.
#'
#' @param augsynth Augsynth object.
#'
#' @return A tibble with one row per period.
#'
#' @noRd
average_treated_table <- function(augsynth) {
  outcomes <- cbind(augsynth$data$X, augsynth$data$y)
  treated <- augsynth$data$trt == 1
  before <- seq_len(ncol(outcomes)) <= ncol(augsynth$data$X)
  observed <- colMeans(outcomes[treated, , drop = FALSE])
  synthetic <- as.numeric(predict(augsynth))
  att <- as.numeric(observed) - synthetic

  return(tibble::tibble(
    time = as.numeric(colnames(outcomes)),
    tx = as.numeric(!before),
    Yobs = as.numeric(observed),
    Yhat = synthetic,
    raw_average = as.numeric(colMeans(outcomes[!treated, , drop = FALSE])),
    ATT = att,
    rstat = att / sqrt(mean(att[before]^2))
  ))
}


#' Work out the interval of each test period
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' Adds the conformal interval and the p-value of each test period to a GeoLift object.
#' `GeoLift()` leaves them out by default, because they take most of the computing time.
#' The plots call this function when they need the intervals. If you draw more than one plot of the
#' same test, save the result first: `GeoTest <- DailyIntervals(GeoTest)`.
#'
#' @param GeoLift GeoLift object.
#'
#' @return
#' The same GeoLift object, with `lower_bound`, `upper_bound` and `p_val` of each test period in
#' `summary$att`. If they are there already, nothing changes.
#'
#' @export
DailyIntervals <- function(GeoLift) {
  settings <- GeoLift$daily_intervals
  if (is.null(settings) || isTRUE(settings$done)) {
    return(GeoLift)
  }

  GeoLift$summary$att <- conformal_summary(GeoLift$results,
    alpha = settings$alpha,
    stat_func = settings$stat_func,
    type = settings$type,
    ns = settings$ns,
    daily_intervals = TRUE
  )$att
  GeoLift$daily_intervals$done <- TRUE

  return(GeoLift)
}


#' @param x \code{GeoLift()}
#' @param ... Optional arguments
#'
#' @rdname GeoLift
#' @order 2
#' @export
print.GeoLift <- function(x, ...) {
  if (!inherits(x, "GeoLift")) {
    stop("object must be class GeoLift")
  }

  if (x$inference$pvalue < 0.05) {
    is_significant <- "The results are significant at a 95% level."
  } else if (x$inference$pvalue < 0.10) {
    is_significant <- "The results are significant at a 90% level."
  } else if (x$inference$pvalue < 0.20) {
    is_significant <- "The results are significant at a 80% level."
  } else {
    is_significant <- "The results are not statistically significant."
  }

  if (toupper(x$stat_test) == "TOTAL") {
    test_type <- "TWO-SIDED LIFT TEST)"
  } else if (toupper(x$stat_test) == "POSITIVE") {
    test_type <- "ONE-SIDED POSITIVE LIFT TEST)"
  } else {
    test_type <- "ONE-SIDED NEGATIVE LIFT TEST)"
  }

  message(paste0(
    paste0("\nGeoLift Output\n\n"),
    paste0(
      "Test results for ", (x$TreatmentEnd - x$TreatmentStart + 1),
      " treatment periods, from time-stamp ",
      x$TreatmentStart, " to ", x$TreatmentEnd,
      " for test markets:"
    )
  ))
  for (i in 1:length(x$test_id$name)) {
    message(paste(i, toupper(x$test_id$name[i])))
  }
  message(paste0(
    "##################################",
    "\n#####     Test Statistics    #####\n",
    "##################################\n",
    "\nPercent Lift: ",
    round(x$inference$Perc.Lift, 3), "%\n\n",
    "Incremental ", paste(x$Y_id), ": ", round(x$incremental, 0), "\n\n",
    ifelse(x$ConfidenceIntervals, paste0(((1 - x$summary$alpha) * 100), "% Confidence Interval: (", round(x$lower, 3), ", ", round(x$upper, 3), ")", "\n\n"), ""),
    "Average Estimated Treatment Effect (ATT): ", round(x$inference$ATT, 3),
    "\n\n", is_significant, " (", test_type,
    "\n\nThere is a ", round(100 * x$inference$pvalue, 2),
    "% chance of observing an effect this large or larger assuming treatment effect is zero.",
    sep = ""
  ))
}

#' Calculate cumulative lift
#'
#' @description
#' `r lifecycle::badge("experimental")`
#'
#' This method will calculate the cumulative lift with each passing day.
#'
#' @inheritParams GeoLift
#'
#' @return
#' A dataframe that holds the accumulated lift effect throughout the entire treatment period.
#'
#' @export
cumulative_lift <- function(data,
                            locations,
                            treatment_start_time,
                            treatment_end_time,
                            location_id = "location",
                            time_id = "time",
                            Y_id = "Y",
                            X = c(), 
                            alpha = 0.1, 
                            model = "none", 
                            fixed_effects = TRUE, 
                            method = "conformal", 
                            grid_size = 250, 
                            stat_test = "Total", 
                            conformal_type = "block", 
                            ns = 1000 ) {
  max_test_period <- treatment_start_time + 1
  cumulative_list <- list()
  message("Starting to run iterations of GeoLift to capture cumulative effect.")
  while (max_test_period <= treatment_end_time) {
    if (max_test_period %% 5 == 0) {
      message(paste0(
        "Currently missing ", treatment_end_time - max_test_period, " iterations."
      ))
    }
    filtered_data <- data[data$time <= max_test_period, ]

    gl_output <- suppressMessages(GeoLift(
      data = data,
      locations = locations,
      treatment_start_time = treatment_start_time,
      treatment_end_time = max_test_period,
      location_id = location_id,
      time_id = time_id,
      Y_id = Y_id,
      ConfidenceIntervals = TRUE,
      X = X,
      alpha = alpha,
      model = model,
      fixed_effects = fixed_effects,
      method = method, 
      grid_size = grid_size, 
      stat_test = stat_test,
      conformal_type = conformal_type, 
      ns = ns 
    ))

    cumulative_list[[max_test_period - treatment_start_time]] <- list(
      Time = max_test_period,
      att = gl_output$inference$ATT,
      att_lb = gl_output$inference$Lower.Conf.Int,
      att_ub = gl_output$inference$Upper.Conf.Int,
      incremental = gl_output$incremental,
      incremental_lb = gl_output$lower_bound,
      incremental_ub = gl_output$upper_bound
    )
    max_test_period <- max_test_period + 1
  }
  cumulative_lift_df <- do.call(rbind.data.frame, cumulative_list)

  rest_of_df <- data.frame(
    Time = 1:(min(cumulative_lift_df$Time) - 1),
    att = 0,
    att_lb = 0,
    att_ub = 0,
    incremental = 0,
    incremental_lb = 0,
    incremental_ub = 0
  )

  cumulative_lift_df <- rbind(rest_of_df, cumulative_lift_df)

  return(cumulative_lift_df)
}


#' @param object \code{GeoLift()}
#' @param ... Optional arguments
#'
#' @return
#' GeoLift summary object that contains:
#'      \itemize{
#'          \item{"ATT":}{ ATT estimate.}
#'          \item{"PercLift":}{ Lift estimate}
#'          \item{"pvalue":}{ Experiment p-value.}
#'          \item{"LowerCI":}{ Lower Confidence Interval.}
#'          \item{"UpperCI":}{ Upper Confidence Interval.}
#'          \item{"GlobalL2Imbalance":}{ Global L2 Imbalance.}
#'          \item{"GlobalL2ImbalanceScaled":}{ Scaled Global L2 Imbalance.}
#'          \item{"IndL2Imbalance":}{ Individual L2 Imbalance.}
#'          \item{"IndL2ImbalanceScaled":}{ Scaled Individual L2 Imbalance.}
#'          \item{"ATT":}{ ATT.}
#'          \item{"start":}{ Treatment start.}
#'          \item{"end":}{ Treatment end.}
#'          \item{"type":}{ Single or Multiple test locations.}
#'          \item{"Y_id":}{ Name of the outcome variable.}
#'          \item{"incremental":}{ Incremental outcome units.}
#'          \item{"bias":}{ Estimated corrected bias.}
#'          \item{"weights":}{ Synthetic Control Weights.}
#'          \item{"CI":}{ Flag indicating whether to include Confidence Intervals.}
#'          \item{"alpha":}{ Significance level.}
#'          \item{"lower":}{ Lower Bound Confidence Interval.}
#'          \item{"upper":}{ Upper Bound Confidence Interval.}
#'       }
#'
#' @rdname GeoLift
#' @order 3
#' @export
summary.GeoLift <- function(object, ...) {
  if (!inherits(object, "GeoLift")) {
    stop("object must be class GeoLift")
  }

  summ <- list()

  if (paste(object$results$call)[1] == "single_augsynth") {
    summ$ATT_est <- object$inference$ATT
    summ$PercLift <- object$inference$Perc.Lift
    summ$pvalue <- object$inference$pvalue
    summ$LowerCI <- object$inference$Lower.Conf.Int
    summ$UpperCI <- object$inference$Upper.Conf.Int
    summ$L2Imbalance <- object$summary$l2_imbalance
    summ$L2ImbalanceScaled <- object$summary$scaled_l2_imbalance
    summ$ATT <- object$summary$att
    summ$start <- object$TreatmentStart
    summ$end <- object$TreatmentEnd
    summ$type <- "single"
    summ$Y_id <- object$Y_id
    summ$incremental <- object$incremental
    summ$bias <- mean(object$summary$bias_est)
    summ$weights <- object$df_weights
    summ$CI <- object$ConfidenceIntervals
    summ$alpha <- object$summary$alpha
    summ$lower <- object$lower_bound
    summ$upper <- object$upper_bound
    summ$factor <- ncol(object$results$data$y) * nrow(object$test_id)
    summ$progfunc <- object$results$progfunc
  }

  class(summ) <- "summary.GeoLift"

  return(summ)
}


#' @param x \code{summary.GeoLift()}
#' @param ... Optional arguments.
#'
#' @rdname GeoLift
#' @order 4
#'
#' @export
print.summary.GeoLift <- function(x, ...) {
  if (!inherits(x, "summary.GeoLift")) {
    stop("object must be class summary.GeoLift")
  }

  message("\nGeoLift Results Summary\n")

  if (x$type == "single") {
    test_statistics <- paste0(
      "##################################",
      "\n#####     Test Statistics    #####\n",
      "##################################\n",
      "\n* Average ATT: ", round(x$ATT_est, 3),
      "\n* Percent Lift: ", round(x$PercLift, 2), "%",
      "\n* Incremental ", paste(x$Y_id), ": ", round(x$incremental, 0),
      "\n* P-value: ", round(x$pvalue, 2)
    )

    if (x$CI == TRUE) {
      test_statistics <- paste0(
        test_statistics,
        "\n* ", (1 - x$alpha) * 100, "% Confidence Interval: (", round(x$lower, 3), ", ", round(x$upper, 3), ")"
      )
    }
    balance_statistics <- paste0(
      "\n\n##################################",
      "\n#####   Balance Statistics   #####\n",
      "##################################\n",
      "\n* L2 Imbalance: ", round(x$L2Imbalance, 3),
      "\n* Scaled L2 Imbalance: ", round(x$L2ImbalanceScaled, 4),
      "\n* Percent improvement from naive model: ", round(1 - x$L2ImbalanceScaled, 4) * 100, "%",
      "\n* Average Estimated Bias: ", round(x$bias, 3),
      "\n\n##################################",
      "\n#####     Model Weights      #####\n",
      "##################################\n",
      "\n* Prognostic Function: ", toupper(x$progfunc), "\n",
      "\n* Model Weights:"
    )
    message(test_statistics, balance_statistics)
  }

  sorted_weights <- dplyr::arrange(x$weights, dplyr::desc(abs(x$weights$weight)))
  for (row in 1:nrow(sorted_weights)) {
    if (abs(round(as.double(sorted_weights$weight[row]), 4)) >= 0.0001) {
      message(paste0(" * ", sorted_weights$location[row], ": ", round(sorted_weights$weight[row], 4)))
    }
  }
}


#' P-values of many null values of the effect
#'
#' Gives the same p-values as one call of `augsynth:::compute_permute_pval()` per null value, but
#' much faster. Each of those calls refits the synthetic control from scratch, although only the
#' treated series changes from one null value to the next. Here the solver is set up once, looks
#' for the weights alone, and starts from the solution for the previous null value.
#'
#' @param augsynth Augsynth object.
#' @param wide_data Its data with the test periods moved to `X`, as `compute_permute_pval()`
#' needs it.
#' @param post_length Number of test periods.
#' @param conformal_type Type of conformal inference used, "iid" or "block".
#' @param ns Number of resamples for "iid" permutations.
#' @param stat_func Function to compute the test statistic.
#' @param max_iter Iterations the solver gets for a null value. If it isn't done by then, that
#' value is refitted from scratch.
#'
#' @return A function that takes null values and returns their p-values. Models with covariates or
#' an outcome model, and data with far more locations than periods, are still refitted one by one.
#'
#' @noRd
null_pvalue_function <- function(augsynth, wide_data, post_length, conformal_type, ns, stat_func,
                                 max_iter = 4000L) {
  one_by_one <- function(nulls) {
    sapply(nulls, function(null) {
      augsynth:::compute_permute_pval(
        wide_data = wide_data,
        ascm = augsynth,
        h0 = null,
        post_length = post_length,
        type = conformal_type,
        q = 1,
        ns = ns,
        stat_func = stat_func
      )
    })
  }

  is_control <- wide_data$trt == 0
  controls <- sum(is_control)
  periods <- ncol(wide_data$X)
  if (augsynth$progfunc != "none" || !augsynth$scm || !is.null(wide_data$Z) ||
    length(augsynth$extra_args) > 0 || controls > 3 * periods) {
    return(one_by_one)
  }

  # A null value only moves the test periods of the treated series
  control_data <- t(wide_data$X[is_control, , drop = FALSE])
  treated <- colMeans(wide_data$X[!is_control, , drop = FALSE])
  test_periods <- as.numeric(seq_len(periods) > periods - post_length)
  if (augsynth$fixedeff) {
    control_data <- sweep(control_data, 2, colMeans(control_data))
    treated <- treated - mean(treated)
    test_periods <- test_periods - mean(test_periods)
  }

  # Least squares for the weights: between 0 and 1, and adding up to 1. Subtracting the average
  # control from both sides changes nothing in the solution, and helps the solver.
  average <- rowMeans(control_data)
  centered <- control_data - average
  treated_product <- c(crossprod(centered, treated - average))
  test_product <- c(crossprod(centered, test_periods))
  model <- osqp::osqp(
    P = Matrix::Matrix(crossprod(centered), sparse = TRUE),
    q = -treated_product,
    A = rbind(Matrix::Matrix(1, 1, controls, sparse = TRUE), Matrix::Diagonal(controls)),
    l = c(1, numeric(controls)),
    u = rep(1, controls + 1),
    pars = osqp::osqpSettings(
      verbose = FALSE, eps_rel = 1e-10, eps_abs = 1e-10, max_iter = max_iter, polishing = TRUE
    )
  )
  update_model <- model@Update
  solve_model <- model@Solve

  # The gaps between the treated series and its synthetic control under a null value
  get_resids <- function(null) {
    update_model(q = null * test_product - treated_product)
    solution <- solve_model()
    if (solution$info$status == "solved") {
      return(treated - null * test_periods - c(control_data %*% solution$x))
    }
    # Rare: too hard for the solver in this form, so refit this value from scratch
    augsynth:::compute_permute_test_stats(
      wide_data = wide_data,
      ascm = augsynth,
      h0 = null,
      post_length = post_length,
      type = "block",
      q = 1,
      ns = ns,
      stat_func = stat_func
    )$resids
  }

  get_pvalue <- function(resids) {
    is_test <- (periods - post_length + 1):periods
    if (conformal_type == "iid") {
      stats <- sapply(1:ns, function(x) stat_func(sample(resids)[is_test]))
    } else {
      # Every block of post_length periods in a row, with the last period next to the first
      circle <- c(resids, resids)
      stats <- sapply(1:periods, function(j) stat_func(circle[j:(j + post_length - 1)]))
    }
    mean(stat_func(resids[is_test]) <= stats)
  }

  function(nulls) {
    resids <- vector("list", length(nulls))
    for (i in order(nulls)) {
      resids[[i]] <- get_resids(nulls[i])
    }
    sapply(resids, get_pvalue)
  }
}


#' GeoLift Confidence Intervals
#'
#' @description
#' `r lifecycle::badge("stable")`
#'
#' Calculate the Aggregate ATT Confidence Intervals
#'
#' @param augsynth Augsynth object.
#' @param treatment_start_time Time index of the start of the treatment.
#' @param treatment_end_time Time index of the end of the treatment.
#' @param alpha Significance level. Set to 0.1 by default.
#' @param stat_func Function to compute the test statistic.
#' @param method A string indicating the method used to calculate the
#' aggregate ATT Confidence Intervals.
#' \itemize{
#'          \item{"conformal":}{ Conformal Inference.}
#'          \item{"jackknife+":}{ Jackknife+.}
#' }
#' @param grid_size Number of grid points to use when inverting the hypothesis
#' test for Conformal Inference.
#' @param conformal_type Type of conformal inference used. Can be either "iid" for Independent and identically
#' distributed or "block" for moving block permutations. Set to "block" by default.
#' @param ns Number of resamples for "iid" permutations if `conformal_type = "iid`. Set to 1000 by default.
#'
#' @return List the Confidence Interval for the specified alpha.
#'
#' @export
ConfIntervals <- function(augsynth,
                          treatment_start_time,
                          treatment_end_time,
                          alpha,
                          stat_func,
                          method,
                          grid_size,
                          conformal_type,
                          ns) {
  ci <- c(NA, NA)

  if (method == "jackknife+") {
    sum_aux <- augsynth_summary(augsynth,
      alpha = alpha,
      inf_type = "jackknife+"
    )
    ci[1] <- sum_aux$average_att$lower_bound
    ci[2] <- sum_aux$average_att$upper_bound
  } else {
    # Prepare data
    wide_data <- augsynth$data
    synth_data <- augsynth$data$synth_data
    n <- nrow(wide_data$X)
    t0 <- dim(synth_data$Z0)[1]
    t_final <- dim(synth_data$Y0plot)[1]
    post_length <- treatment_end_time - treatment_start_time + 1

    # Calculate ATTs and SD
    att <- predict(augsynth, att = T)
    post_att <- att[(t0 + 1):t_final]
    post_sd <- sqrt(mean(post_att^2))

    # Add final period with some data
    new_wide_data <- wide_data
    new_wide_data$X <- cbind(wide_data$X, wide_data$y)
    new_wide_data$y <- matrix(1, nrow = n, ncol = 1)

    # P-value of the null hypothesis that the ATT equals each value
    null_pvalues <- null_pvalue_function(
      augsynth = augsynth,
      wide_data = new_wide_data,
      post_length = post_length,
      conformal_type = conformal_type,
      ns = ns,
      stat_func = stat_func
    )

    # Create grid with zero
    grid <- seq(mean(post_att) - 6 * post_sd, mean(post_att) + 6 * post_sd, length.out = grid_size)
    grid_step <- grid[2] - grid[1]
    grid <- c(0, grid) # Adding 0 to the grid for null troubleshooting
    pvalues <- null_pvalues(grid)
    accepted <- grid[pvalues >= alpha]

    # The grid's step grows with the effect, so a narrow interval can fall between
    # two of its values. In that case look closely around the least rejected one.
    if (length(accepted) == 0) {
      center <- grid[which.max(pvalues)]
      nulls <- seq(center - grid_step, center + grid_step, length.out = 41)
      accepted <- nulls[null_pvalues(nulls) >= alpha]
      grid_step <- grid_step / 20
    }

    # The interval ends up to one step outside the accepted values: refine both ends
    if (length(accepted) > 0) {
      offsets <- grid_step * (1:20) / 20
      nulls <- c(min(accepted) - offsets, max(accepted) + offsets)
      accepted <- c(accepted, nulls[null_pvalues(nulls) >= alpha])
    }

    ci <- c(
      suppressWarnings(min(accepted)),
      suppressWarnings(max(accepted))
    )

    # Change to resampling if no CI is found via conformal
    if (ci[1] == Inf || ci[2] == -Inf) {
      sum_aux <- augsynth_summary(augsynth,
        alpha = alpha,
        inf_type = "jackknife+"
      )
      ci[1] <- sum_aux$average_att$lower_bound
      ci[2] <- sum_aux$average_att$upper_bound
      message("Conformal method of Confidence Interval calculation unsuccessful. Changing Confidence Interval calculation method to jackknife+.")
    }
  }

  return(ci)
}
