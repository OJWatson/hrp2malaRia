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
