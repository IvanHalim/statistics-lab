# Batch execution of an R notebook without Jupyter sockets. Called by Python.
# jsonlite/evaluate are optional notebook tooling, not core dependencies.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript execute_one_notebook.R input.ipynb output.ipynb")
for (pkg in c("jsonlite", "evaluate"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install notebook tooling package: ", pkg)
input <- normalizePath(args[1], winslash = "/")
output <- args[2]
root <- dirname(dirname(input)); setwd(root)
notebook <- jsonlite::fromJSON(input, simplifyVector = FALSE)
env <- new.env(parent = globalenv()); count <- 0L
for (i in seq_along(notebook$cells)) {
  cell <- notebook$cells[[i]]
  if (cell$cell_type != "code") next
  count <- count + 1L; outputs <- list()
  code <- paste0(unlist(cell$source), collapse = "")
  # evaluate opens a fresh graphics device per cell; keep a white page so
  # black axis labels remain readable in both light and dark notebook viewers.
  code <- paste0('par(bg = "white")\n', code)
  # stop_on_error=2 exits on the first cell error, never saving a success receipt.
  evaluated <- evaluate::evaluate(code, envir = env, stop_on_error = 2,
                                  keep_warning = TRUE, keep_message = TRUE, new_device = TRUE)
  for (value in evaluated) {
    if (inherits(value, "source")) next
    if (inherits(value, "recordedplot")) {
      path <- tempfile(fileext = ".png")
      grDevices::png(path, width = 1000, height = 650, res = 130, type = "cairo", bg = "white")
      tryCatch(grDevices::replayPlot(value), finally = grDevices::dev.off())
      image <- readBin(path, what = "raw", n = file.info(path)$size); unlink(path)
      outputs[[length(outputs) + 1L]] <- list(output_type = "display_data",
        data = list("image/png" = jsonlite::base64_enc(image)), metadata = structure(list(), names = character()))
    } else if (inherits(value, "warning") || inherits(value, "message")) {
      outputs[[length(outputs) + 1L]] <- list(output_type = "stream", name = "stderr", text = paste0(conditionMessage(value), "\n"))
    } else if (is.character(value)) {
      outputs[[length(outputs) + 1L]] <- list(output_type = "stream", name = "stdout", text = paste0(value, collapse = ""))
    }
  }
  cell$outputs <- outputs; cell$execution_count <- count
  notebook$cells[[i]] <- cell
}
notebook$metadata$statslab_execution <- list(engine = "R batch via evaluate", r_version = as.character(getRversion()),
  note = "All cells executed in order in one fresh R process. Jupyter frontend/kernel transport not exercised.")
# Python restores JSON object/array types after reading this R-produced structure.
jsonlite::write_json(notebook, output, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
cat("Executed", basename(input), ":", count, "code cells\n")
