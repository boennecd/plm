# Also run the installed test suite's quadrature checks during R CMD check.
source(file = system.file("tests", "test_pldv.R", package = "plm", mustWork = TRUE))
