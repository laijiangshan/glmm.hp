test_that("glmm.hp handles parenthesized fixed effects in lmer", {
  mod_plain <- suppressWarnings(
    lme4::lmer(Sepal.Length ~ Petal.Length + Petal.Width + (1 | Species), data = iris)
  )
  mod_scaled <- suppressWarnings(
    lme4::lmer(Sepal.Length ~ scale(Petal.Length) + Petal.Width + (1 | Species), data = iris)
  )

  res_plain <- suppressWarnings(glmm.hp(mod_plain))
  res_scaled <- suppressWarnings(glmm.hp(mod_scaled))

  expect_s3_class(res_scaled, "glmmhp")
  expect_identical(res_scaled$variables, c("scale(Petal.Length)", "Petal.Width"))
  expect_equal(unname(res_scaled$hierarchical.partitioning), unname(res_plain$hierarchical.partitioning))
  expect_s3_class(plot(res_scaled), "ggplot")
})

test_that("glmm.hp handles poly, I, leading random effects, and arithmetic * inside I() in lmer", {
  mod_poly <- suppressWarnings(
    lme4::lmer(
      Sepal.Length ~ (1 | Species) + scale(Petal.Length) + I(Petal.Width^2) + poly(Sepal.Width, 2),
      data = iris
    )
  )
  res_common <- suppressWarnings(glmm.hp(mod_poly, commonality = TRUE))
  expect_s3_class(res_common, "glmmhp")
  expect_identical(
    res_common$variables,
    c("scale(Petal.Length)", "I(Petal.Width^2)", "poly(Sepal.Width, 2)")
  )

  mod_arith <- suppressWarnings(
    lme4::lmer(Sepal.Length ~ I(Petal.Length * 2) + Petal.Width + (1 | Species), data = iris)
  )
  res_arith <- suppressWarnings(glmm.hp(mod_arith))
  expect_identical(res_arith$variables, c("I(Petal.Length * 2)", "Petal.Width"))
})

test_that("glmm.hp handles parenthesized fixed effects in glmer", {
  mod_glmer <- suppressWarnings(
    lme4::glmer(
      cbind(incidence, size - incidence) ~ factor(period) + scale(size) + (1 | herd),
      data = lme4::cbpp,
      family = binomial
    )
  )
  res_glmer <- suppressWarnings(glmm.hp(mod_glmer))
  expect_s3_class(res_glmer, "glmmhp")
  expect_identical(res_glmer$variables, c("factor(period)", "scale(size)"))
})

test_that("glmm.hp handles parenthesized fixed effects in glmmTMB", {
  testthat::skip_if_not_installed("glmmTMB")

  mod_tmb <- suppressWarnings(
    glmmTMB::glmmTMB(
      Sepal.Length ~ scale(Petal.Length) + I(Petal.Width^2) + poly(Sepal.Width, 2) + (1 | Species),
      data = iris
    )
  )
  res_tmb <- suppressWarnings(glmm.hp(mod_tmb))
  expect_identical(
    res_tmb$variables,
    c("scale(Petal.Length)", "I(Petal.Width^2)", "poly(Sepal.Width, 2)")
  )
})

test_that("glmm.hp handles parenthesized fixed effects in lme", {
  testthat::skip_if_not_installed("nlme")

  was_attached <- "package:nlme" %in% search()
  if (!was_attached) {
    suppressPackageStartupMessages(library(nlme))
    on.exit(
      detach("package:nlme", unload = FALSE, character.only = TRUE),
      add = TRUE
    )
  }

  mod_lme <- nlme::lme(
    Sepal.Length ~ I(Petal.Length + Petal.Width) + scale(Sepal.Width),
    random = ~ 1 | Species,
    data = iris
  )
  res_lme <- glmm.hp(mod_lme)
  expect_identical(res_lme$variables, c("I(Petal.Length + Petal.Width)", "scale(Sepal.Width)"))
})

test_that("glmm.hp handles parenthesized fixed effects in glm and lm", {
  mod_glm <- glm(
    Sepal.Length ~ scale(Petal.Length) + I(Petal.Width^2) + poly(Sepal.Width, 2),
    data = iris
  )
  res_glm <- glmm.hp(mod_glm)
  expect_identical(
    res_glm$variables,
    c("scale(Petal.Length)", "I(Petal.Width^2)", "poly(Sepal.Width, 2)")
  )

  mod_lm <- lm(
    Sepal.Length ~ scale(Petal.Length) + I(Petal.Width^2) + poly(Sepal.Width, 2),
    data = iris
  )
  res_lm <- glmm.hp(mod_lm)
  expect_identical(
    res_lm$variables,
    c("scale(Petal.Length)", "I(Petal.Width^2)", "poly(Sepal.Width, 2)")
  )

  res_iv <- glmm.hp(
    mod_lm,
    iv = list(g1 = "scale(Petal.Length)", g2 = c("I(Petal.Width^2)", "poly(Sepal.Width, 2)"))
  )
  expect_identical(res_iv$variables, c("g1", "g2"))
})

test_that("glmm.hp handles numeric subsets and weights in lm and glm", {
  m_first <- lm(Sepal.Length ~ Petal.Length + Petal.Width, data = iris, subset = 1:100)
  r_first <- glmm.hp(m_first)
  expect_equal(
    sum(r_first$hierarchical.partitioning[, "Individual"]),
    r_first$Total.R2,
    tolerance = 1e-3
  )

  m_second <- lm(Sepal.Length ~ Petal.Length + Petal.Width, data = iris, subset = 51:150)
  r_second <- glmm.hp(m_second)
  expect_equal(
    sum(r_second$hierarchical.partitioning[, "Individual"]),
    r_second$Total.R2,
    tolerance = 1e-3
  )

  m_neg <- lm(Sepal.Length ~ scale(Petal.Length) + Petal.Width, data = iris, subset = -(1:50))
  r_neg <- glmm.hp(m_neg)
  expect_equal(r_neg$Total.R2, r_second$Total.R2, tolerance = 1e-6)
  expect_equal(
    sum(r_neg$hierarchical.partitioning[, "Individual"]),
    r_neg$Total.R2,
    tolerance = 1e-3
  )

  d_w <- iris
  d_w$w <- seq_len(nrow(d_w))
  m_glm_w <- glm(Sepal.Length ~ scale(Petal.Length) + Petal.Width, data = d_w, weights = w, subset = 1:100)
  r_glm_w <- glmm.hp(m_glm_w)
  expect_equal(
    sum(r_glm_w$hierarchical.partitioning[, "Individual"]),
    unname(r_glm_w$r.squaredGLMM[1, 1]),
    tolerance = 1e-3
  )

  y_vec <- iris$Sepal.Length
  x1_vec <- iris$Petal.Length
  x2_vec <- iris$Petal.Width
  m_nodata <- lm(y_vec ~ scale(x1_vec) + x2_vec, subset = 1:100)
  r_nodata <- glmm.hp(m_nodata)
  expect_equal(r_nodata$Total.R2, r_first$Total.R2, tolerance = 1e-6)
  expect_equal(
    sum(r_nodata$hierarchical.partitioning[, "Individual"]),
    r_nodata$Total.R2,
    tolerance = 1e-3
  )
})

test_that("glmm.hp avoids caller environment shadowing and handles removed or mutated data in lm and glm", {
  fit_with_df_name <- function() {
    df <- iris
    list(
      lm_plain = lm(Sepal.Length ~ Petal.Length + Petal.Width, data = df),
      lm_scaled = lm(Sepal.Length ~ scale(Petal.Length) + Petal.Width, data = df),
      glm_plain = glm(Sepal.Length ~ Petal.Length + Petal.Width, data = df)
    )
  }
  mods_df <- fit_with_df_name()
  expect_equal(glmm.hp(mods_df$lm_scaled)$Total.R2, glmm.hp(mods_df$lm_plain)$Total.R2, tolerance = 1e-6)
  expect_s3_class(glmm.hp(mods_df$glm_plain), "glmmhp")

  fit_with_collision <- function() {
    d_col <- iris[51:150, ]
    list(
      lm_plain = lm(Sepal.Length ~ Petal.Length + Petal.Width, data = d_col),
      lm_scaled = lm(Sepal.Length ~ scale(Petal.Length) + Petal.Width, data = d_col)
    )
  }
  d_col <- iris[1:50, ]
  mods_col <- fit_with_collision()
  r_col_plain <- glmm.hp(mods_col$lm_plain)
  r_col_scaled <- glmm.hp(mods_col$lm_scaled)
  expect_equal(
    sum(r_col_plain$hierarchical.partitioning[, "Individual"]),
    r_col_plain$Total.R2,
    tolerance = 1e-3
  )
  expect_equal(
    sum(r_col_scaled$hierarchical.partitioning[, "Individual"]),
    r_col_scaled$Total.R2,
    tolerance = 1e-3
  )

  tmp_dat <- iris[1:120, ]
  m_rm <- lm(Sepal.Length ~ Petal.Length + Petal.Width, data = tmp_dat)
  rm(tmp_dat)
  r_rm <- glmm.hp(m_rm)
  expect_equal(sum(r_rm$hierarchical.partitioning[, "Individual"]), r_rm$Total.R2, tolerance = 1e-3)

  d_mut <- iris
  m_mut <- lm(Sepal.Length ~ Petal.Length + Petal.Width, data = d_mut)
  d_mut$Petal.Length <- 0
  r_mut <- glmm.hp(m_mut)
  expect_equal(sum(r_mut$hierarchical.partitioning[, "Individual"]), r_mut$Total.R2, tolerance = 1e-3)
})

test_that("glmm.hp preserves predictor count and asterisk interaction checks", {
  mod_one <- suppressWarnings(
    lme4::lmer(Sepal.Length ~ scale(Petal.Length) + (1 | Species), data = iris)
  )
  expect_error(
    glmm.hp(mod_one),
    "Analysis not conducted. Insufficient number of predictors."
  )

  mod_star <- suppressWarnings(
    lme4::lmer(Sepal.Length ~ Petal.Length * Petal.Width + (1 | Species), data = iris)
  )
  expect_error(
    glmm.hp(mod_star),
    "avoid the asterisk"
  )
})
