# Copyright (c) Meta Platforms, Inc. and its affiliates.
# This source code is licensed under the MIT license found in the
# LICENSE file in the root directory of this source tree.

# GeoLift() leaves out the interval of each test period unless it's asked for them.
# The lift, its p-value and its confidence interval must not change, and the plots
# must still draw the same intervals.
library(GeoLift)
data(GeoLift_Test)
sales <- suppressMessages(GeoDataRead(
  GeoLift_Test,
  date_id = "date", location_id = "location", Y_id = "Y", format = "yyyy-mm-dd"
))
run <- function(...) {
  suppressMessages(GeoLift(
    Y_id = "Y", data = sales, locations = "chicago",
    treatment_start_time = 91, treatment_end_time = 105,
    ConfidenceIntervals = TRUE, grid_size = 50, conformal_type = "block", ...
  ))
}
fast <- run()
full <- run(daily_intervals = TRUE)

same <- c("inference", "y_hat", "ATT", "incremental", "lower_bound", "upper_bound", "df_weights")
stopifnot(identical(fast[same], full[same]))
stopifnot(
  all(is.na(fast$summary$att$lower_bound)),
  !anyNA(full$summary$att[91:105, c("lower_bound", "upper_bound", "p_val")])
)

# DailyIntervals() adds them, and changes nothing if they are there already
stopifnot(identical(DailyIntervals(fast)$summary$att, full$summary$att))
stopifnot(identical(DailyIntervals(full), full))

# the plots draw the same intervals, with or without them in the object
for (type in c("Lift", "ATT", "Incrementality")) {
  drawn <- lapply(list(fast, full), function(x) suppressMessages(plot(x, type = type))$data)
  bounds <- grep("bound", names(drawn[[1]]), value = TRUE)
  stopifnot(length(bounds) == 2, !anyNA(drawn[[1]][91:105, bounds]), identical(drawn[[1]], drawn[[2]]))
}
