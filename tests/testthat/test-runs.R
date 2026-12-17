test_that("sim runs", {
  expect_output(
  r <- hrp2malaRia::hrp2_Simulation(EIR = 1, N = 1000, years = 0.4)
  )
  expect_true("Buffer" %in% names(r))
  
  expect_output(
    r <- hrp2malaRia::hrp2_Simulation(EIR = 1, N = 1000, years = 0.4, 
                                      just_storage_results = TRUE)
  )
  expect_false("Buffer" %in% names(r))
  expect_true("S.dEIR.Expected" %in% names(r))
  expect_true(all(is.finite(r$S.dEIR.Expected)))
  expect_gte(mean(r$S.dEIR.Expected), mean(r$S.dEIR))
})

test_that("severe outputs", {
  set.seed(1)
  expect_output(
    r <- hrp2malaRia::hrp2_Simulation(EIR = 50/365, N = 1000, years = 1,
                                      just_storage_results = TRUE)
  )
  sev <- c("S.Severe", "S.Severe.05", "S.Deaths", "S.Deaths.05")
  expect_true(all(sev %in% names(r)))
  expect_true(all(is.finite(unlist(r[sev]))))
  expect_true(all(unlist(r[sev]) >= 0))
  expect_gt(mean(r$S.Severe.05), mean(r$S.Severe))
})

test_that("PCR 2-10 and diagnostic inputs that change over time", {
  set.seed(1)
  expect_output(
    r1 <- hrp2malaRia::hrp2_Simulation(N = 500, years = 1, rdt.det = 0.25, microscopy.use = 0.1)
  )
  expect_true(all(r1$S.PCR.210 >= r1$S.Micro.210))
  expect_true(all(r1$S.Microscopy.Use == 0.1))

  # a new 1 year run with storage 50 simulates 399 days
  set.seed(1)
  expect_output(
    r2 <- hrp2malaRia::hrp2_Simulation(N = 500, years = 1, rdt.det = rep(0.25, 399),
                                       microscopy.use = rep(0.1, 399))
  )
  expect_identical(r1, r2)
  expect_error(hrp2malaRia::hrp2_Simulation(N = 500, years = 1, microscopy.use = rep(0, 365)), "399")
  expect_error(hrp2malaRia::hrp2_Simulation(N = 500, years = 1, ft = 1.5), "probability")
})

test_that("threshold switch to microscopy", {
  # threshold 0 triggers on the first day with a full 365 day window
  set.seed(1)
  expect_output(
    r <- hrp2malaRia::hrp2_Simulation(N = 500, years = 2, rdt.det = 0, switch.threshold = 0,
                                      switch.delay = 0.5)
  )
  expect_equal(r$Switch.Trigger.Time, 366)
  expect_equal(r$Switch.Time, 366 + round(365 * 0.5))
  expect_true(all(r$S.Microscopy.Use == (r$S.Times >= r$Switch.Time)))

  # the switch holds in a continued run
  set.seed(2)
  expect_output(
    r2 <- hrp2malaRia::hrp2_Simulation(ID = 1, direct.input = r, N = 500, years = 1, rdt.det = 0,
                                       just_storage_results = TRUE)
  )
  expect_equal(unique(r2$Switch.Time), r$Switch.Time)
  expect_true(all(tail(r2$S.Microscopy.Use, 12) == 1))
})

test_that("nmf.ft.DA = FALSE tests every fever in D and A whatever ft", {
  run <- function(...) {
    set.seed(1)
    capture.output(r <- hrp2malaRia::hrp2_Simulation(EIR = 5, N = 1000, years = 1, ft = 0.1, include.nmf = TRUE,
                                                     just_storage_results = TRUE, ...))
    r
  }
  # the default is the fixed behaviour
  expect_identical(run()$S.PCR.All, run(nmf.ft.DA = TRUE)$S.PCR.All)
  expect_false(identical(run(nmf.ft.DA = TRUE)$S.PCR.All, run(nmf.ft.DA = FALSE)$S.PCR.All))
})
