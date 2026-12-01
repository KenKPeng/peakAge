example_data <- local({
  set.seed(24)
  n_athletes <- 24L
  n_per <- 12L
  athletes <- data.frame(
    Athlete_id = sprintf("A%02d", seq_len(n_athletes)),
    event = factor(rep(c("track", "field"), each = n_athletes / 2L)),
    cohort = rep(c(-0.5, 0.5), times = n_athletes / 2L)
  )
  row_id <- rep(seq_len(n_athletes), each = n_per)
  data <- athletes[row_id, ]
  rownames(data) <- NULL
  data$age <- rep(seq(20, 34, length.out = n_per), times = n_athletes)
  data$indoor <- rbinom(nrow(data), 1, 0.3)

  track <- as.numeric(athletes$event == "track")
  height_effect <- rnorm(n_athletes)
  peak_level <- 0.8 + 0.05 * track + (0.04 + 0.04 * track) * height_effect
  peak_age <- exp(log(27) + 0.03 * track + 0.01 * athletes$cohort +
                    0.05 * (0.5 * height_effect + sqrt(0.75) * rnorm(n_athletes)))
  left <- exp(log(0.009) + 0.2 * track + rnorm(n_athletes, sd = 0.15))
  right <- exp(log(0.006) + rnorm(n_athletes, sd = 0.15))
  residual_sd <- 0.06 * exp(rnorm(n_athletes, sd = 0.3))
  distance <- data$age - peak_age[row_id]
  curvature <- ifelse(distance <= 0, left[row_id], right[row_id])
  error <- rt(nrow(data), df = 8) / sqrt(8 / 6)
  data$y <- peak_level[row_id] - curvature * distance^2 +
    0.04 * data$indoor + residual_sd[row_id] * error
  data
})
