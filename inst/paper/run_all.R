# ==============================================================================
# idacco v1.0.0 — Resumable End-to-End Publication Reproduction Script
# ==============================================================================
# Layout inside package root:
#   idacco/                   (R/C++17 package, v1.0.0; .Rbuildignore ignores project/)
#   idacco/project/           (working directory)
#   idacco/project/data/      (input raw/cleaned datasets)
#   idacco/project/outputs/   (all generated tables, bundles, HTML reports, Word manuscripts)
#
# Consolidated 5-module pipeline:
#   01_sim_benchmarks.Rmd       -> outputs/01_sim_benchmarks/
#   02_sim_design_wcb.Rmd       -> outputs/02_sim_design_wcb/
#   03_empirical_goat.Rmd       -> outputs/03_empirical_goat/
#   04_empirical_wolf.Rmd       -> outputs/04_empirical_wolf/
#   05_runtime_memory_bench.Rmd -> outputs/05_runtime_memory/
#   paper_MER.Rmd               -> outputs/paper_MER.docx
#   supplement_MER.Rmd          -> outputs/supplement_MER.docx
# ==============================================================================

if (basename(getwd()) != "project" && dir.exists("project")) {
  setwd("project")
}
stopifnot(file.exists("../DESCRIPTION"))

# User configuration
N_THREADS      <- 8L
MODE           <- "manuscript"   # "quick" (~3 min) or "manuscript" (publication budgets)
SKIP_IF_EXISTS <- TRUE           # Set FALSE to force full re-execution of all modules
RUN_INSTALL    <- FALSE          # Set TRUE to reinstall idacco from parent package root

dir.create("data",    showWarnings = FALSE, recursive = TRUE)
dir.create("outputs", showWarnings = FALSE, recursive = TRUE)

if (isTRUE(RUN_INSTALL)) {
  devtools::install("..", build_vignettes = TRUE, upgrade = "never")
  devtools::test("..")
}

library(idacco)
stopifnot(packageVersion("idacco") == "1.0.0")

run_module <- function(rmd, out_dir, sentinel_file, params_list) {
  sentinel_path <- file.path(out_dir, sentinel_file)
  if (isTRUE(SKIP_IF_EXISTS) && file.exists(sentinel_path)) {
    message("[SKIP] ", rmd, " -> already present: ", sentinel_path)
    return(invisible(TRUE))
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  message("[RUN ] ", rmd, " -> ", out_dir)
  rmarkdown::render(
    input         = rmd,
    output_format = "html_document",
    output_dir    = out_dir,
    knit_root_dir = getwd(),
    params        = params_list
  )
}

# 1. Core Simulation Benchmarks (Experiments 1-5)
run_module(
  "01_sim_benchmarks.Rmd",
  out_dir       = "outputs/01_sim_benchmarks",
  sentinel_file = "idacco_benchmark_bundle.rds",
  params_list   = list(mode = MODE, n_threads = N_THREADS, seed = 2026,
                       out_dir = "outputs/01_sim_benchmarks")
)

# 2. Design Feasibility, Two-Stage Screening, CR2 Prototype & Streaming WCB-t Validation
run_module(
  "02_sim_design_wcb.Rmd",
  out_dir       = "outputs/02_sim_design_wcb",
  sentinel_file = "wcb_validation_summary.csv",
  params_list   = list(mode = MODE, n_threads = N_THREADS, seed = 2026,
                       out_dir = "outputs/02_sim_design_wcb")
)

# 3. Empirical Case Study 1: AdaptMap Goat 50K (N = 1,468, 48 breeds)
if (file.exists("data/AdaptMap_EnvironmentData_cleaned.dat") &&
    !file.exists("data/AdaptMap_EnvironmentData_cleaned_n1468.dat")) {
  env_df <- utils::read.table("data/AdaptMap_EnvironmentData_cleaned.dat",
                              header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  env_df$IID <- sub("^NO_NRW", "TZ_NRW", env_df$IID)
  env_clean  <- env_df[stats::complete.cases(env_df), , drop = FALSE]
  stopifnot(nrow(env_clean) == 1468L, length(unique(env_clean$Breed)) == 48L)
  utils::write.table(env_clean, "data/AdaptMap_EnvironmentData_cleaned_n1468.dat",
                     sep = "\t", quote = FALSE, row.names = FALSE)
}

run_module(
  "03_empirical_goat.Rmd",
  out_dir       = "outputs/03_empirical_goat",
  sentinel_file = "wcb_goat_nuisance_summary.csv",
  params_list   = list(n_threads = N_THREADS, seed = 2026,
                       out_dir = "outputs/03_empirical_goat")
)

# 4. Empirical Case Study 2: North American Grey Wolf (N = 88, 4 clades)
run_module(
  "04_empirical_wolf.Rmd",
  out_dir       = "outputs/04_empirical_wolf",
  sentinel_file = "wolf_idacco_bundle.rds",
  params_list   = list(data_dir = "data", env_file = "wolf_env_clean.tsv",
                       n_threads = N_THREADS,
                       out_dir = "outputs/04_empirical_wolf")
)

# 5. Computational Runtime & Peak-Memory Benchmark (Appendix S7, Table S19)
run_module(
  "05_runtime_memory_bench.Rmd",
  out_dir       = "outputs/05_runtime_memory",
  sentinel_file = "runtime_memory_summary.csv",
  params_list   = list(
    out_dir      = "outputs/05_runtime_memory",
    threads_grid = sort(unique(c(1L, min(4L, N_THREADS), N_THREADS))),
    wcb_B        = if (identical(MODE, "quick")) 199L else 999L,
    n_reps       = if (identical(MODE, "quick")) 1L else 3L,
    seed         = 2026L
  )
)

# 6. Render Molecular Ecology Resources Manuscript & Supporting Information
message("[RENDER] paper_MER.Rmd -> outputs/paper_MER.docx")
rmarkdown::render("paper_MER.Rmd",
                  output_format = "word_document",
                  output_dir    = "outputs",
                  knit_root_dir = getwd())

message("[RENDER] supplement_MER.Rmd -> outputs/supplement_MER.docx")
rmarkdown::render("supplement_MER.Rmd",
                  output_format = "word_document",
                  output_dir    = "outputs",
                  knit_root_dir = getwd())

message("[DONE] All publication modules and Word manuscripts rendered to outputs/.")
