local({
  profile <- Sys.getenv("R_PROFILE_USER")
  previous_dir <- getwd()
  if (nzchar(profile)) setwd(dirname(profile))
  tryCatch(source("renv/activate.R"), finally = setwd(previous_dir))
})
