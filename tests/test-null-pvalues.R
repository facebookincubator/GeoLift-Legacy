# Copyright (c) Meta Platforms, Inc. and its affiliates.
# This source code is licensed under the MIT license found in the
# LICENSE file in the root directory of this source tree.

# The interval search refits the synthetic control for many null values with one solver.
# Its p-values must be the ones augsynth gets when it refits each of them from scratch.
library(GeoLift)
data(GeoLift_Test)
sales <- suppressMessages(GeoDataRead(
  GeoLift_Test,
  date_id = "date", location_id = "location", Y_id = "Y", format = "yyyy-mm-dd"
))
sales$x <- sales$Y * rep(c(1, 1.1, 0.9), length.out = nrow(sales))
abs_total <- GeoLift::type_of_test(side_of_test = "two_sided")

for (case in list(
  list(type = "block", fixed_effects = TRUE, model = "none", X = c()),
  list(type = "block", fixed_effects = FALSE, model = "none", X = c()),
  list(type = "iid", fixed_effects = TRUE, model = "none", X = c()),
  list(type = "block", fixed_effects = TRUE, model = "ridge", X = c()),
  list(type = "block", fixed_effects = TRUE, model = "none", X = "x")
)) {
  fit <- suppressWarnings(GeoLift::ASCMExecution(
    data = sales, treatment_locations = c("chicago", "portland"),
    treatment_start_time = 91, treatment_end_time = 105,
    X = case$X, model = case$model, fixed_effects = case$fixed_effects
  ))$augsynth_model
  wide_data <- fit$data
  wide_data$X <- cbind(wide_data$X, wide_data$y)
  wide_data$y <- matrix(1, nrow = nrow(wide_data$X), ncol = 1)
  nulls <- c(0, 500, -300, 150, 90, 380)

  set.seed(1)
  one_by_one <- sapply(nulls, function(null) {
    augsynth:::compute_permute_pval(wide_data, fit, null, 15, case$type, 1, 200, abs_total)
  })
  set.seed(1)
  together <- GeoLift:::null_pvalue_function(fit, wide_data, 15, case$type, 200, abs_total)(nulls)
  stopifnot(isTRUE(all.equal(one_by_one, together)), length(unique(together)) > 2)

  # A solver that never finishes: every value is refitted from scratch, with the same result
  set.seed(1)
  refitted <- GeoLift:::null_pvalue_function(
    fit, wide_data, 15, case$type, 200, abs_total,
    max_iter = 1L
  )(nulls)
  stopifnot(isTRUE(all.equal(one_by_one, refitted)))
}
