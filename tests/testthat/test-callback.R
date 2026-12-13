# Copyright 2026 Robert Carnell

# Arguments passed to fn and jac should not be modified after the call returns,
# even if the user function retains them.

# These tests were developed from the issue #16, a bug report from Taha Eser

# arg ... is passed to nleqslv with additional arguments
record_args <- function(...) {
  fx <- list()
  fcopy <- list()
  jx <- list()
  jcopy <- list()
  fn  <- function(x) {
    fx[[length(fx) + 1L]] <<- x # reference
    fcopy[[length(fcopy) + 1L]] <<- x + 0 # de-referenced
    c(x[1]^2 + x[2]^2 - 2, exp(x[1] - 1) + x[2]^3 - 2)
  }
  jac <- function(x) {
    jx[[length(jx) + 1L]] <<- x
    jcopy[[length(jcopy) + 1L]] <<- x + 0
    matrix(c(2*x[1], exp(x[1] - 1), 2*x[2], 3*x[2]^2), 2)
  }
  res <- nleqslv(c(a = 1.5, b = 1.5), fn, jac, ...)
  list(res = res, fx = fx, fcopy = fcopy, jx = jx, jcopy = jcopy)
}

test_that("retained fn arguments keep their call-time values", {
  # original report: Newton, no global strategy, analytic jacobian
  held <- list()
  copy <- list()
  fn <- function(x) {
    held[[length(held) + 1L]] <<- x
    copy[[length(copy) + 1L]] <<- x + 0
    x - c(1, 2)
  }
  nleqslv(c(0, 0), fn, jac = function(x) diag(2), method = "Newton", global = "none")
  expect_identical(do.call(rbind, held), rbind(c(0, 0), c(0, 0), c(1, 2)))
  expect_identical(held, copy)
})

test_that("retained fn and jac arguments are not overwritten", {
  for (method in c("Broyden", "Newton"))
    for (global in c("dbldog", "pwldog", "qline", "gline", "hook", "none")) {
      r <- record_args(method = method, global = global)
      expect_identical(r$fx, r$fcopy, label = paste(method, global, "fn"))
      expect_identical(r$jx, r$jcopy, label = paste(method, global, "jac"))
      expect_true(length(r$jx) > 0)
      expect_named(r$fx[[length(r$fx)]], c("a", "b"))
      expect_named(r$jx[[1]], c("a", "b"))
    }
})

test_that("retained fn arguments are not overwritten with numerical jacobians", {
  for (jt in list(list(), list(dsub = 1, dsuper = 1))) {
    held <- list()
    copy <- list()
    fn <- function(x) {
      held[[length(held) + 1L]] <<- x
      copy[[length(copy) + 1L]] <<- x + 0
      c(2*x[1] - x[2] - 1, -x[1] + 2*x[2] - x[3], -x[2] + 2*x[3] - 1)
    }
    nleqslv(c(0, 0, 0), fn, method = "Newton", control = jt)
    expect_identical(held, copy)
    expect_true(length(unique(held)) > 1)
  }
})
