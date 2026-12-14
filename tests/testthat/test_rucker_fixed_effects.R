# The fixed effects standard errors in mr_rucker() should equal the
# closed-form fixed effects values, (X' W X)^-1 with W = 1 / se.outcome^2,
# whatever the residual standard error. These data have a residual standard
# error of about 0.70 in both the IVW and the Egger model (under-dispersion),
# where the fixed effects SEs used to be too small by that factor (#630).

bx <- c(0.07, 0.119, 0.142, 0.078, 0.06, 0.12, 0.103, 0.131, 0.146, 0.061)
by <- c(0.0159, 0.0382, 0.0441, 0.0255, 0.0268, 0.0726, 0.0252, 0.0308, 0.0552, 0.003)
se_out <- rep(0.02, 10)
underdispersed_dat <- data.frame(
  SNP = paste0("rs", 1:10),
  exposure = "X",
  outcome = "Y",
  id.exposure = "X",
  id.outcome = "Y",
  beta.exposure = bx,
  se.exposure = 0.01,
  beta.outcome = by,
  se.outcome = se_out,
  mr_keep = TRUE
)

test_that("mr_rucker() fixed effects SEs match the closed form when the residual SE is below 1", {
  r <- suppressMessages(mr_rucker(underdispersed_dat))[[1]]
  expect_lt(summary(r$lmod_ivw)$sigma, 1)
  expect_lt(summary(r$lmod_egger)$sigma, 1)

  w <- 1 / se_out^2
  se_ivw_fe <- 1 / sqrt(sum(w * bx^2))
  X <- cbind(1, bx)
  V_egger <- solve(t(X) %*% (w * X))

  rk <- r$rucker
  expect_equal(rk$SE[rk$Method == "IVW fixed effects"], se_ivw_fe)
  expect_equal(rk$SE[rk$Method == "Egger fixed effects"], sqrt(V_egger[2, 2]))
  expect_equal(r$intercept$SE[r$intercept$Method == "Egger fixed effects"], sqrt(V_egger[1, 1]))

  # Same as the package's own fixed effects IVW
  fe <- mr_ivw_fe(bx, by, underdispersed_dat$se.exposure, se_out)
  expect_equal(rk$SE[rk$Method == "IVW fixed effects"], fe$se)
})

test_that("mr_rucker() random effects SEs are not smaller than the fixed effects SEs when the residual SE is below 1", {
  r <- suppressMessages(mr_rucker(underdispersed_dat))[[1]]
  rk <- r$rucker
  ic <- r$intercept

  # The residual SE is not allowed to go below 1, so random effects equal fixed effects
  expect_equal(rk$SE[rk$Method == "IVW random effects"], rk$SE[rk$Method == "IVW fixed effects"])
  expect_equal(rk$SE[rk$Method == "Egger random effects"], rk$SE[rk$Method == "Egger fixed effects"])
  expect_equal(ic$SE[ic$Method == "Egger random effects"], ic$SE[ic$Method == "Egger fixed effects"])

  # Same as the package's own (multiplicative random effects) IVW
  re <- mr_ivw(bx, by, underdispersed_dat$se.exposure, se_out)
  expect_equal(rk$SE[rk$Method == "IVW random effects"], re$se)
  expect_equal(rk$P[rk$Method == "IVW random effects"], re$pval)
})

test_that("mr_rucker() random effects SEs and P-values are unchanged when the residual SE is above 1", {
  overdispersed_dat <- underdispersed_dat
  overdispersed_dat$se.outcome <- 0.005
  r <- suppressMessages(mr_rucker(overdispersed_dat))[[1]]
  mod_ivw <- summary(r$lmod_ivw)
  mod_egger <- summary(r$lmod_egger)
  expect_gt(mod_ivw$sigma, 1)
  expect_gt(mod_egger$sigma, 1)

  rk <- r$rucker
  ic <- r$intercept
  # With the default test_dist = "z" the IVW and intercept P-values are normal,
  # the Egger slope P-value is the t-test from lm()
  z_p <- function(cf) unname(2 * stats::pnorm(abs(cf[1] / cf[2]), lower.tail = FALSE))
  expect_equal(rk$SE[rk$Method == "IVW random effects"], stats::coefficients(mod_ivw)[1, 2])
  expect_equal(rk$P[rk$Method == "IVW random effects"], z_p(stats::coefficients(mod_ivw)[1, ]))
  expect_equal(rk$SE[rk$Method == "Egger random effects"], stats::coefficients(mod_egger)[2, 2])
  expect_equal(rk$P[rk$Method == "Egger random effects"], stats::coefficients(mod_egger)[2, 4])
  expect_equal(ic$SE[ic$Method == "Egger random effects"], stats::coefficients(mod_egger)[1, 2])
  expect_equal(ic$P[ic$Method == "Egger random effects"], z_p(stats::coefficients(mod_egger)[1, ]))

  # The t-distribution option gives the lm() P-values
  r_t <- suppressMessages(mr_rucker(overdispersed_dat, parameters = modifyList(default_parameters(), list(test_dist = "t"))))[[1]]
  expect_equal(r_t$rucker$P[r_t$rucker$Method == "IVW random effects"], stats::coefficients(mod_ivw)[1, 4])
  expect_equal(r_t$intercept$P[r_t$intercept$Method == "Egger random effects"], stats::coefficients(mod_egger)[1, 4])
})
