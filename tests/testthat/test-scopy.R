test_that("bru: inla scopy feature basics", {
  skip_on_cran()
  local_bru_safe_inla()

  # Seed influences data as well as predict()!
  withr::local_seed(123L)

  df <- data.frame(x = 1:10, y = 2:11, z = 3:12, w = 4:13)

  obs <- bru_obs(y ~ ., family = "gaussian", data = df)

  # Should pass:
  cmp <- ~ 0 +
    x(x, model = "iid") +
    x_copy(y, scopy = "x")
  expect_no_error({
    fit <- bru(cmp, obs, options = list(bru_run = FALSE))
  })

  # Should fail as weights is missing from x, but present in x_copy_w:
  cmp <- ~ 0 +
    x(x, model = "iid") +
    x_copy(y, scopy = "x") +
    x_copy_w(z, scopy = "x", weights = w)
  expect_error({
    fit <- bru(cmp, obs, options = list(bru_run = FALSE))
  })

  # Should pass:
  cmp <- ~ 0 +
    x(x, model = "iid", weights = 1) +
    x_copy(y, scopy = "x", weights = 1) +
    x_copy_w(z, scopy = "x", weights = w)
  expect_no_error({
    fit <- bru(cmp, obs, options = list(bru_run = FALSE))
  })

  # Should fail, as group is missing in x_copy and x_copy_w:
  cmp <- ~ 0 +
    x(x, group = 1:3, model = "iid", weights = 1) +
    x_copy(y, scopy = "x", weights = 1) +
    x_copy_w(z, scopy = "x", weights = w)
  expect_error({
    fit <- bru(cmp, obs, options = list(bru_run = FALSE))
  })

  # Should fail, as group is missing in x but present in x_copy:
  cmp <- ~ 0 +
    x(x, model = "iid", weights = 1) +
    x_copy(y, scopy = "x", group = 1, weights = 1) +
    x_copy_w(z, scopy = "x", weights = w)
  expect_error({
    fit <- bru(cmp, obs, options = list(bru_run = FALSE))
  })

  # Should pass:
  cmp <- ~ 0 +
    x(x, model = "iid", group = 1:3, weights = 1) +
    x_copy(y, scopy = "x", group = 2, weights = 1) +
    x_copy_w(z, scopy = "x", group = 3, weights = w)
  expect_no_error({
    fit <- bru(cmp, obs, options = list(bru_run = FALSE))
  })
})


test_that("bru: inla scopy feature", {
  skip_on_cran()
  local_bru_safe_inla()

  # Seed influences data as well as predict()!
  withr::local_seed(123L)

  df1 <- data.frame(x = cos(1:100))
  df2 <- data.frame(x = sin(1:100))
  df1 <- within(df1, {
    y <- 1 + exp(2 * x) + rnorm(length(x), mean = 0, sd = 0.1)
  })
  df2 <- within(df2, {
    y <- 1 + (6 * x) + rnorm(length(x), mean = 0, sd = 0.1)
  })
  cmp <- ~ +1 +
    myLin1(
      x,
      model = "rw1",
      mapper = bru_mapper(
        fmesher::fm_mesh_1d(seq(-1, 1, length.out = 100)),
        indexed = FALSE
      )
    ) +
    myLin2(
      x,
      scopy = "myLin1",
      fixed = FALSE,
      control.scopy = list(covariate = seq(-1, 1, length.out = 100))
    )
  cmps <- bru_comp_list(cmp)

  fit <- bru(
    cmp,
    bru_obs(
      y ~ Intercept + exp(myLin1),
      family = "gaussian",
      data = df1
    ),
    bru_obs(
      y ~ Intercept + (myLin2),
      family = "gaussian",
      data = df2
    ),
    options = list(control.inla = list(int.strategy = "eb"))
  )

  expect_equal(
    fit$summary.fixed["Intercept", "mean"],
    1,
    tolerance = midtol
  )
  expect_equal(
    fit$summary.hyperpar["Beta0 for myLin2 (scopy mean)", "mean"],
    2.967777,
    tolerance = midtol
  )

  skip_if_not_installed("sn")
  pr <- predict(
    fit,
    data.frame(x = c(0.5, 1)),
    ~myLin2,
    n.samples = 500,
    seed = 1L
  )

  expect_equal(pr[, "mean"], c(3, 6), tolerance = midtol)
})


# test_that("bru: Non-copy option", {
#   skip_on_cran()
#   local_bru_safe_inla()
#
#   # Seed influences data as well as predict()!
#   withr::local_seed(123L)
#
#   df1 <- data.frame(x = cos(1:100))
#   df2 <- data.frame(x = sin(1:100))
#   df1 <- within(df1, eta <- 1 + 2 * x)
#   df2 <- within(df2, eta <- 1 + 6 * x)
#   df1 <- within(df1, y <- rnorm(length(eta), mean = eta, sd = 0.1))
#   df2 <- within(df2, y <- rpois(length(x), lambda = exp(eta)))
#
#   cmp <- ~
#     0 + I1(1) + I2(1) +
#     myLin1(x,
#            model = "rw1",
#            mapper = bru_mapper(fm_mesh_1d(seq(-1, 1, length.out = 100)),
#                                indexed = FALSE
#            ),
#            scale.model = TRUE
#     ) +
#         myLin2(x, copy = "myLin1", fixed = FALSE, initial = 1)
# #    myLin2(1)
#   cmps <- bru_comp_list(cmp)
#
#   fit <- bru(
#     cmp,
#     bru_obs(y ~ I1 + myLin1, family = "gaussian", data = df1),
# #    bru_obs(y ~ I2 + myLin2*myLin1, family = "poisson", data = df2),
#     bru_obs(y ~ I2 + myLin2, family = "poisson", data = df2),
#     options = list(control.inla = list(int.strategy = "eb"),
#                    bru_initial = list(myLin2 = 1, myLin1 = rnorm(100)))
#   )
#
#
#   expect_equal(
#     fit$summary.fixed["Intercept", "mean"],
#     1,
#     tolerance = midtol
#   )
#   expect_equal(
#     fit$summary.hyperpar["Beta for myLin2", "mean"],
#     3,
#     tolerance = midtol
#   )
#
#   skip_if_not_installed("sn")
#   pr <- predict(
#     fit,
#     data.frame(x = c(0.5, 1)),
#     ~myLin2,
#     n.samples = 500,
#     seed = 1L
#   )
#
#   expect_equal(pr[, "mean"], c(3, 6), tolerance = midtol)
# })

test_that("Component scopy feature", {
  skip_on_cran()
  local_bru_safe_inla()

  # Seed influences data as well as predict()!
  withr::local_seed(123L)

  mydata <- data.frame(
    x0 = 1,
    x1 = rep(1:20, times = 2) / 10,
    x2 = rep(1:10, each = 4) / 10
  )
  mydata <- within(mydata, {
    y <- rpois(
      nrow(mydata),
      exp(x1^0.5 + x2^0.5 * 2 + x0 * 3)
    )
  })

  inlaform <- y ~ 0 +
    x0 +
    f(x1, model = "rw2", values = sort(unique(mydata$x1)), scale.model = TRUE) +
    f(
      x2,
      scopy = "x1",
      fixed = FALSE,
      control.scopy = list(covariate = sort(unique(mydata$x1)))
    )
  fit <- INLA::inla(
    formula = inlaform,
    data = mydata,
    family = "poisson",
    inla.mode = bru_options_get("inla.mode"),
    control.compute = list(config = TRUE),
    control.inla = list(int.strategy = "eb")
  )

  cmp <- y ~ 0 +
    x0 +
    x1(x1, model = "rw2", scale.model = TRUE) +
    x2(
      x2,
      scopy = "x1",
      fixed = FALSE,
      control.scopy = list(covariate = sort(unique(mydata$x1)))
    )
  fit_bru <- bru(
    cmp,
    family = "poisson",
    data = mydata,
    options = list(control.inla = list(int.strategy = "eb"))
  )

  expect_equal(
    fit_bru$summary.hyperpar$x1$mean,
    fit$summary.hyperpar$x1$mean,
    tolerance = lowtol
  )
  expect_equal(
    fit_bru$summary.hyperpar$x2$mean,
    fit$summary.hyperpar$x2$mean,
    tolerance = lowtol
  )
  expect_equal(
    fit_bru$summary.hyperpar$x1$sd,
    fit$summary.hyperpar$x1$sd,
    tolerance = hitol
  )
  expect_equal(
    fit_bru$summary.hyperpar$x2$sd,
    fit$summary.hyperpar$x2$sd,
    tolerance = hitol
  )
})

## 2026-10-15: There was a bug in inla that prevented scopy with group models
## It printed control.group elements to Model.ini for the scopy component
## The "copy" features did not have that issue, and the fix was to skip writing
## control.group also for scopy.
test_that("Component scopy feature with group", {
  skip_on_cran()
  local_bru_safe_inla()
  skip_if_not(bru_safe_inla(quietly = TRUE, minimum_version = "26.10.16"))

  # Seed influences data as well as predict()!
  withr::local_seed(123L)

  n <- c(16, 8)
  mydata <- data.frame(
    x1 = rep(seq_len(n[1]), times = n[2]),
    x2 = rep(seq_len(n[2]), each = n[1])
  )
  mydata <- data.frame(
    x1 = rep(rnorm(n[1]), times = n[2]),
    x2 = rep(rnorm(n[2]), each = n[1])
  )
  mydata <- rbind(mydata, mydata)
  mydata <- within(mydata, {
    Intercept <- 1
    z <- rep(c(1, 2), times = length(x1) / 2)
    z2 <- rep(c(1, 2), each = length(x1) / 2)
  })
  mydata <- within(mydata, {
    y <- rnorm(
      prod(n),
      x1^1.0 /
        n[1] *
        4 +
        x2^1.0 / n[1] * 4 * 10 * rep(seq_len(n[1]) / n[1], times = n[2])^2,
      1
    )
  })

  inlaform <- y ~ -1 +
    Intercept +
    f(
      x1,
      model = "rw1",
      values = seq_len(n[1]),
      scale.model = TRUE,
      group = z
    ) +
    f(
      x2,
      scopy = "x1",
      group = z2,
      control.scopy = list(covariate = rep(seq_len(n[1]), times = n[2]))
    )
  fit <- INLA::inla(
    formula = inlaform,
    data = mydata,
    family = "normal",
    control.inla = list(int.strategy = "eb"),
    control.compute = list(config = TRUE),
    inla.mode = bru_options_get("inla.mode")
  )

  cmp <- ~ -1 +
    Intercept +
    x1(x1, model = "rw1", scale.model = TRUE, group = z) +
    x2(
      x2,
      scopy = "x1",
      group = z2,
      control.scopy = list(covariate = rep(seq_len(n[1]), times = n[2]))
    )
  fit_bru <- bru(
    cmp,
    formula = y ~ Intercept + x1 + x2,
    family = "normal",
    data = mydata,
    options = list(
      bru_max_iter = 1,
      control.inla = list(int.strategy = "eb")
    )
  )

  ## No match. Unknown cause.
  # expect_equal(
  #   fit_bru$summary.hyperpar$mean,
  #   fit$summary.hyperpar$mean,
  #   tolerance = hitol
  # )
  # expect_equal(
  #   fit_bru$summary.hyperpar$sd,
  #   fit$summary.hyperpar$sd,
  #   tolerance = hitol
  # )
})
