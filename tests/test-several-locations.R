# Copyright (c) Meta Platforms, Inc. and its affiliates.
# This source code is licensed under the MIT license found in the
# LICENSE file in the root directory of this source tree.

# summary() of some augsynth versions stops if a model has more than one test location.
# GeoLift() has to run with any number of them, with every kind of confidence interval.
library(GeoLift)
data(GeoLift_Test)
sales <- suppressMessages(GeoDataRead(
  GeoLift_Test,
  date_id = "date", location_id = "location", Y_id = "Y", format = "yyyy-mm-dd"
))

for (locations in list("chicago", c("chicago", "portland"), c("chicago", "portland", "boston"))) {
  for (method in c("conformal", "jackknife+")) {
    for (daily in c(FALSE, TRUE)) {
      test <- suppressWarnings(suppressMessages(GeoLift(
        Y_id = "Y", data = sales, locations = locations,
        treatment_start_time = 91, treatment_end_time = 105,
        ConfidenceIntervals = TRUE, method = method, grid_size = 50, daily_intervals = daily
      )))
      stopifnot(
        is.finite(test$inference$ATT), is.finite(test$inference$pvalue),
        test$lower_bound < test$incremental, test$incremental < test$upper_bound
      )

      # the table of the test locations has their average, if this augsynth has one
      series <- test$summary$treated_table
      if (!is.null(series)) {
        used <- sales$location %in% locations
        stopifnot(
          nrow(series) == 105,
          isTRUE(all.equal(series$Yobs, as.numeric(tapply(sales$Y[used], sales$time[used], mean)))),
          isTRUE(all.equal(series$ATT, test$summary$att$Estimate)),
          identical(series$tx, rep(c(0, 1), c(90, 15)))
        )
      }
    }
  }
}

# a test that lasts a single period, such as one week of weekly data
short <- suppressWarnings(suppressMessages(GeoLift(
  Y_id = "Y", data = sales[sales$time <= 91, ], locations = c("chicago", "portland"),
  treatment_start_time = 91, treatment_end_time = 91, ConfidenceIntervals = TRUE, grid_size = 50
)))
last_day <- sales$time == 91 & sales$location %in% c("chicago", "portland")
expected <- sum(sales$Y[last_day]) / 2 - as.numeric(short$y_hat)[91]
stopifnot(isTRUE(all.equal(short$inference$ATT, expected)), is.finite(short$inference$Perc.Lift))

# where augsynth's own table works, GeoLift's is the same
one <- suppressWarnings(GeoLift::ASCMExecution(
  data = sales, treatment_locations = "chicago",
  treatment_start_time = 91, treatment_end_time = 105, X = c(), model = "none", fixed_effects = TRUE
))$augsynth_model
own <- try(augsynth:::treated_table(one), silent = TRUE)
if (!inherits(own, "try-error")) {
  stopifnot(isTRUE(all.equal(as.data.frame(own), as.data.frame(GeoLift:::average_treated_table(one)))))
}
