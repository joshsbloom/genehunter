test_that("cm_to_theta and theta_to_cm are inverse operations", {
  cm <- c(1, 5, 10, 20, 50)

  for (mf in c("kosambi", "haldane")) {
    theta <- cm_to_theta(cm, map_function = mf)
    expect_true(all(theta > 0 & theta < 0.5))
    cm_back <- theta_to_cm(theta, map_function = mf)
    expect_equal(cm_back, cm, tolerance = 1e-10)
  }
})

test_that("gh_marker validates allele frequencies", {
  expect_error(gh_marker("test", c(0.3, 0.3)), "sum to 1")
  m <- gh_marker("test", c(0.5, 0.5))
  expect_s3_class(m, "gh_marker")
  expect_equal(m$name, "test")
})

test_that("gh_disease_model validates penetrance length", {
  expect_error(gh_disease_model(0.01, c(0.1, 0.9)), "exactly 3")
  dm <- gh_disease_model(0.01, c(0.001, 0.999, 0.999))
  expect_s3_class(dm, "gh_disease_model")
})

test_that("gh_map validates distance count", {
  m1 <- gh_marker("m1", c(0.5, 0.5))
  m2 <- gh_marker("m2", c(0.5, 0.5))
  dm <- gh_disease_model(0.01, c(0, 1, 1))

  expect_error(gh_map(list(m1, m2), c(10, 20), dm), "length\\(markers\\) - 1")
  gm <- gh_map(list(m1, m2), 10, dm)
  expect_s3_class(gm, "gh_map")
})

test_that("write and read locus file round-trips", {
  m1 <- gh_marker("SNP1", c(0.6, 0.4))
  m2 <- gh_marker("SNP2", c(0.3, 0.3, 0.4))
  m3 <- gh_marker("SNP3", c(0.5, 0.5))
  dm <- gh_disease_model(0.01, c(0.001, 0.999, 0.999))
  gm <- gh_map(list(m1, m2, m3), c(10, 15), dm)

  f <- tempfile(fileext = ".dat")
  on.exit(unlink(f))
  write_locus_file(gm, f)

  gm2 <- read_locus_file(f)
  expect_equal(length(gm2$markers), 3)
  expect_equal(gm2$markers[[1]]$name, "SNP1")
  expect_equal(gm2$markers[[2]]$allele_freqs, c(0.3, 0.3, 0.4),
               tolerance = 1e-4)
  expect_equal(gm2$distances, c(10, 15), tolerance = 0.5)
})

test_that("write and read pedigree file round-trips", {
  ped <- data.frame(
    ped_id = c("fam1", "fam1", "fam1"),
    ind_id = c("1", "2", "3"),
    father_id = c("0", "0", "1"),
    mother_id = c("0", "0", "2"),
    sex = c(1L, 2L, 1L),
    affected = c(1L, 1L, 2L),
    marker1_1 = c(1L, 2L, 1L),
    marker1_2 = c(2L, 2L, 2L),
    marker2_1 = c(3L, 1L, 3L),
    marker2_2 = c(4L, 3L, 3L),
    stringsAsFactors = FALSE
  )

  f <- tempfile(fileext = ".pre")
  on.exit(unlink(f))
  write_pedigree_file(ped, f)

  ped2 <- read_pedigree_file(f, n_markers = 2)
  expect_equal(nrow(ped2), 3)
  expect_equal(ped2$ped_id, c("fam1", "fam1", "fam1"))
  expect_equal(ped2$marker1_1, c(1L, 2L, 1L))
  expect_equal(ped2$marker2_2, c(4L, 3L, 3L))
})

test_that("sample data files exist", {
  locus <- system.file("extdata", "linkloci.dat", package = "rgenehunter")
  ped <- system.file("extdata", "linkped.pre", package = "rgenehunter")
  expect_true(nzchar(locus))
  expect_true(nzchar(ped))
})
