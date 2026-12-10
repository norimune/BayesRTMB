test_that("MAP conditional predictions undo centering of the intercept", {
  set.seed(106)
  dat <- data.frame(x = rep(2:6, each = 6))
  dat$y <- 1 + 2 * dat$x + rnorm(nrow(dat))
  mdl <- rtmb_glmer(y ~ x, data = dat, prior = prior_normal())
  fit <- mdl$optimize(se_method = "none")

  ce <- conditional_effects(fit, "x", resolution = 5)
  expected <- fit$par[["Intercept_c"]] +
    (ce$data$x - mdl$data$X_mean[1L]) * fit$par[["b"]]
  expect_equal(ce$data$estimate, as.numeric(expected))
  expect_true(all(is.na(ce$data$lower)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(plot(ce))
})

test_that("prediction design reuses the fitted polynomial basis", {
  set.seed(107)
  dat <- data.frame(x = seq(1, 5, length.out = 30))
  dat$y <- 2 + dat$x + 0.5 * dat$x^2 + rnorm(nrow(dat), sd = 0.3)
  mdl <- rtmb_lm(y ~ poly(x, 2), data = dat)
  fit <- mdl$optimize(se_method = "none")
  lm_fit <- stats::lm(y ~ poly(x, 2), data = dat)

  # A one-row grid cannot be used to learn a quadratic basis.
  for (resolution in c(1L, 7L)) {
    ce <- conditional_effects(fit, "x", resolution = resolution)$data
    expect_equal(ce$estimate, unname(stats::predict(lm_fit, ce)), tolerance = 1e-4)
  }
  expect_false(is.null(mdl$extra$X_pred_terms))
  mdl$extra$X_pred_terms <- NULL
  ce <- conditional_effects(fit, "x", resolution = 7L)$data
  expect_equal(ce$estimate, unname(stats::predict(lm_fit, ce)), tolerance = 1e-4)
})

test_that("conditional effects use exact names and transformed coefficients", {
  dat <- data.frame(x = 1:3)
  fit <- list(
    model = list(formula = y ~ x, raw_data = dat, data = list(X_mean = 2)),
    par = list(Intercept_c = 7, beta_raw = 100),
    transform = list(b = 2, Intercept = 3)
  )
  map <- structure(fit, class = "map_fit")
  expect_equal(conditional_effects(map, "x", resolution = 3)$data$estimate, c(5, 7, 9))

  fit$draws <- function(inc_transform, inc_generate) {
    expect_true(inc_transform)
    expect_false(inc_generate)
    array(c(6, 8, 99, 101, 1, 3, 4, 2), dim = c(2, 1, 4),
          dimnames = list(NULL, NULL, c("Intercept_c", "beta_raw[x]", "b[x]", "Intercept")))
  }
  mcmc <- structure(fit, class = "mcmc_fit")
  expect_equal(conditional_effects(mcmc, "x", resolution = 3)$data$estimate, c(5, 7, 9))
})

test_that("conditional prediction rejects ordinal models across fit methods", {
  for (family in c("ordered", "sequential")) {
    fit <- list(model = list(formula = y ~ x, raw_data = data.frame(x = 1:3), family = family))
    for (fit_class in c("map_fit", "mcmc_fit", "Classic_Fit", "vb_fit")) {
      expect_error(conditional_effects(structure(fit, class = fit_class), "x"),
                   paste0("not yet available for family '", family, "'"))
    }
  }
})

test_that("the interaction grid keeps small SD slices and categorical levels", {
  dat <- data.frame(x = 1:6, z = (1:6) / 1e4, g = factor(rep(c("A", "B"), 3)))
  dat$unused <- rep(NA_character_, nrow(dat))
  fit <- list(model = list(formula = y ~ x * z + g, raw_data = dat))
  prep <- .ce_prepare_newdata(fit, "x:z", resolution = 3)
  expect_equal(unique(prep$newdata$z), mean(dat$z) + c(-1, 0, 1) * sd(dat$z))
  expect_equal(nrow(prep$newdata), 9L)
  prep <- .ce_prepare_newdata(fit, "x:g", sd_slice = TRUE, resolution = 3)
  expect_identical(as.character(unique(prep$newdata$g)), c("A", "B"))
})

test_that("categorical interaction points stay in view without intervals", {
  dat <- expand.grid(x = factor(c("a", "b")), z = 1:20)
  dat$estimate <- seq_len(nrow(dat))
  dat$lower <- dat$upper <- NA_real_
  ce <- structure(list(data = dat, effect_vars = c("x", "z"),
                       is_numeric = FALSE), class = "ce_rtmb")

  captured <- numeric()
  plot_method <- plot.ce_rtmb
  environment(plot_method) <- new.env(parent = environment(plot_method))
  environment(plot_method)$points <- function(x, y, ...) {
    captured <<- c(captured, x)
    graphics::points(x, y, ...)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(plot_method(ce, xaxs = "i"))
  expect_length(captured, nrow(dat))
  expect_true(all(captured > 0.5 & captured < 2.5))
})
