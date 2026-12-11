# Check selected headline values against the published study.
# Run only after analysis.R has completed with the original dataset.
output_dir <- Sys.getenv("STEPS_OUTPUT_DIR", unset = "outputs")
read_output <- function(filename) {
  path <- file.path(output_dir, filename)
  if (!file.exists(path)) stop("Missing output: ", path)
  read.csv(path, stringsAsFactors = FALSE)
}

population <- read_output("01_Analysis_Population.csv")
protocols <- read_output("05_Raised_BP_By_Protocol.csv")
downward <- read_output("11_Downward_Reclassification_Among_Initially_Raised.csv")

check <- function(label, observed, expected, tolerance = 0.0051) {
  if (length(observed) != 1L || !is.finite(observed)) {
    stop("Missing or invalid result: ", label)
  }
  if (abs(observed - expected) > tolerance) {
    stop(label, ": observed ", observed, "; expected ", expected)
  }
  message("PASS: ", label, " (", observed, ")")
}

check("Common complete-BP sample", population$common_bp_n, 9275, 0)
check("Reading 1 raised BP (%)",
      protocols$percent[protocols$protocol == "raised_r1"], 21.01)
check("Mean readings 2–3 raised BP (%)",
      protocols$percent[protocols$protocol == "raised_mean23"], 17.30)
check("Conditional downward reclassification (%)",
      downward$percent_downward, 22.11)
message("Selected headline checks passed. Review all other outputs separately.")
