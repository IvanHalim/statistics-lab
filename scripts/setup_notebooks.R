# Run once after installing R and Python's requirements-notebooks.txt.
install.packages(c("IRkernel", "jsonlite", "evaluate"), repos = "https://cloud.r-project.org")
IRkernel::installspec(user = TRUE)
cat("R kernel registered. Start JupyterLab from the project root.\n")
