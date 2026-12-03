# Source from the repository root or any descendant, including notebooks/.
local({
  root <- normalizePath(getwd(), winslash = "/")
  repeat {
    if (file.exists(file.path(root, "DESCRIPTION")) && dir.exists(file.path(root, "R"))) break
    parent <- dirname(root)
    if (identical(parent, root)) stop("Run inside the statistics-lab repository")
    root <- parent
  }
  target <- parent.env(environment())
  for (f in sort(list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE))) sys.source(f, envir = target)
  assign("LAB_ROOT", root, envir = target)
})
