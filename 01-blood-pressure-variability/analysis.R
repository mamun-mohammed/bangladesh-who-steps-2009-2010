# ==============================================================================
# Within-Visit Blood Pressure Variability and Protocol-Dependent Hypertension
# Screening Classification in the Bangladesh WHO STEPS 2009–2010 Survey Sample
# ==============================================================================
# Mohammed A. Mamun and colleagues
# International Journal of Hypertension | https://doi.org/10.1155/ijhy/7983924
# See README.md for input data, execution instructions and interpretation.
#
# Analysis conventions
# - Raised BP: SBP >= 140 mmHg or DBP >= 90 mmHg.
# - Primary contrast: Reading 1 versus the mean of Readings 2 and 3.
# - Mean Readings 2–3 is a reference protocol, not a diagnostic gold standard.
# - Protocol comparisons use the same complete-BP sample.
# - Values 77, 88 and 99 are valid BP/pulse measurements, not missing codes.
# - Equal weights are used because participant sampling weights are unavailable;
#   urban/rural strata and PSU clustering are retained for variance estimation.
#   Estimates describe the analytic sample, not weighted national prevalence.
# ==============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

# Configuration: use the default local input or specify paths through environment
# variables. Keep raw data and generated outputs outside public version control.
DATA_FILE <- Sys.getenv("STEPS_DATA_FILE", unset = "bgd2009.csv")
OUT_DIR <- Sys.getenv("STEPS_OUTPUT_DIR", unset = "outputs")
EXPORT_RECORD_QC <- tolower(Sys.getenv("STEPS_EXPORT_RECORD_QC", "false")) == "true"

if (!dir.exists(OUT_DIR)) {
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
}
if (!dir.exists(OUT_DIR)) stop("Cannot create output directory: ", OUT_DIR)

# ------------------------------------------------------------------------------
# 1. PACKAGES
# ------------------------------------------------------------------------------

required <- c(
  "data.table", "dplyr", "tidyr", "survey", "splines",
  "ggplot2", "haven", "irr"
)

missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Install required package(s): ", paste(missing, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(survey)
  library(splines)
  library(ggplot2)
  library(haven)
  library(irr)
})

options(survey.lonely.psu = "adjust")

# ------------------------------------------------------------------------------
# 2. HELPERS
# ------------------------------------------------------------------------------

num <- function(x) suppressWarnings(as.numeric(as.character(x)))

yes01 <- function(x) {
  y <- num(x)
  out <- rep(NA_real_, length(y))
  out[y == 1] <- 1
  out[y == 2] <- 0
  out
}

svy_mean_ci <- function(design, variable) {
  est <- survey::svymean(as.formula(paste0("~", variable)),
                         design = design, na.rm = TRUE)
  ci <- confint(est)
  data.frame(
    variable = variable,
    estimate = unname(coef(est)[1]),
    SE = unname(SE(est)[1]),
    lower95 = unname(ci[1, 1]),
    upper95 = unname(ci[1, 2])
  )
}

cohen_kappa_binary <- function(a, b) {
  keep <- complete.cases(a, b)
  a <- a[keep]
  b <- b[keep]
  tab <- table(factor(a, levels = c(0,1)),
               factor(b, levels = c(0,1)))
  n <- sum(tab)
  po <- sum(diag(tab)) / n
  pa1 <- sum(tab[2, ]) / n
  pa0 <- sum(tab[1, ]) / n
  pb1 <- sum(tab[, 2]) / n
  pb0 <- sum(tab[, 1]) / n
  pe <- pa1 * pb1 + pa0 * pb0
  kappa <- ifelse(1 - pe == 0, NA_real_, (po - pe) / (1 - pe))
  data.frame(n = n, observed_agreement = po, kappa = kappa)
}

# Pooled residual within-subject SD after accounting for subject and reading means.
within_subject_sd <- function(mat) {
  mat <- as.matrix(mat)
  keep <- complete.cases(mat)
  mat <- mat[keep, , drop = FALSE]
  n <- nrow(mat)
  k <- ncol(mat)

  grand <- mean(mat)
  subj_mean <- rowMeans(mat)
  read_mean <- colMeans(mat)

  resid <- matrix(NA_real_, n, k)
  for (j in seq_len(k)) {
    resid[, j] <- mat[, j] - subj_mean - read_mean[j] + grand
  }

  df <- n * k - n - k + 1
  sqrt(sum(resid^2) / df)
}

extract_pr <- function(model) {
  b <- coef(model)
  V <- vcov(model)
  se <- sqrt(diag(V))
  out <- data.frame(
    term = names(b),
    PR = exp(b),
    lower95 = exp(b - 1.96 * se),
    upper95 = exp(b + 1.96 * se),
    p = 2 * pnorm(abs(b / se), lower.tail = FALSE),
    row.names = NULL
  )
  out
}

# ------------------------------------------------------------------------------
# 3. IMPORT
# ------------------------------------------------------------------------------

if (!file.exists(DATA_FILE)) {
  if (DATA_FILE == "bgd2009.csv" && file.exists("bgd2009.sav")) {
    DATA_FILE <- "bgd2009.sav"
  } else {
    stop("Input file not found: ", DATA_FILE,
         ". Provide bgd2009.csv or bgd2009.sav, or set STEPS_DATA_FILE.")
  }
}

ext <- tolower(tools::file_ext(DATA_FILE))

if (ext == "csv") {
  raw <- data.table::fread(DATA_FILE, na.strings = c("", "NA", "NaN")) |>
    as.data.frame()
} else if (ext == "sav") {
  raw <- haven::read_sav(DATA_FILE) |>
    haven::zap_labels() |>
    as.data.frame()
} else {
  stop("Supported input formats are .csv and .sav.")
}

names(raw) <- tolower(names(raw))

core_required <- c(
  "stratum", "psu", "sex", "age",
  "m11a", "m11b", "m12a", "m12b", "m13a", "m13b",
  "m14", "m16a", "m16b", "m16c"
)

miss_core <- setdiff(core_required, names(raw))
if (length(miss_core) > 0) {
  stop("Missing core variables: ", paste(miss_core, collapse = ", "))
}

# Optional variables used if available.
optional_vars <- c("pid", "m3", "m4", "m5", "m7", "m8", "m9", "m10", "t1", "t9")
for (v in optional_vars) {
  if (!v %in% names(raw)) raw[[v]] <- NA
}

# ------------------------------------------------------------------------------
# 4. CONSTRUCT ANALYTIC DATA
# ------------------------------------------------------------------------------

dat <- raw |>
  transmute(
    pid = ifelse(is.na(num(pid)), seq_len(nrow(raw)), num(pid)),
    stratum = num(stratum),
    psu = num(psu),
    sex = num(sex),
    age = num(age),

    height_cm = num(m3),
    weight_kg = ifelse(num(m4) == 666.6, NA_real_, num(m4)),
    pregnant = num(m5),
    waist_cm = num(m7),

    interviewer_id = as.factor(m8),
    device_id = as.factor(m9),
    cuff_size = factor(num(m10), levels = c(1,2,3),
                       labels = c("Small","Medium","Large")),

    current_smoking = yes01(t1),
    current_smokeless = yes01(t9),

    sbp1 = num(m11a),
    dbp1 = num(m11b),
    sbp2 = num(m12a),
    dbp2 = num(m12b),
    sbp3 = num(m13a),
    dbp3 = num(m13b),

    bp_med = yes01(m14),

    hr1 = num(m16a),
    hr2 = num(m16b),
    hr3 = num(m16c)
  ) |>
  mutate(
    analysis_weight = 1,
    residence = factor(stratum, levels = c(1,2),
                       labels = c("Urban","Rural")),
    sex_f = factor(sex, levels = c(1,2),
                   labels = c("Men","Women")),

    # Pregnancy: anthropometry is not used as a predictor when pregnant.
    height_cm = ifelse(sex == 2 & pregnant == 1, NA, height_cm),
    weight_kg = ifelse(sex == 2 & pregnant == 1, NA, weight_kg),
    waist_cm = ifelse(sex == 2 & pregnant == 1, NA, waist_cm),

    bmi = ifelse(
      !is.na(height_cm) & height_cm > 0 & !is.na(weight_kg),
      weight_kg / (height_cm / 100)^2,
      NA_real_
    ),
    bmi = ifelse(bmi >= 10 & bmi <= 70, bmi, NA_real_),
    waist_cm = ifelse(waist_cm >= 40 & waist_cm <= 200, waist_cm, NA_real_),

    complete_bp_all = complete.cases(sbp1, dbp1, sbp2, dbp2, sbp3, dbp3),

    sbp_mean12 = ifelse(complete.cases(sbp1, sbp2),
                        (sbp1 + sbp2) / 2, NA_real_),
    dbp_mean12 = ifelse(complete.cases(dbp1, dbp2),
                        (dbp1 + dbp2) / 2, NA_real_),

    sbp_mean23 = ifelse(complete.cases(sbp2, sbp3),
                        (sbp2 + sbp3) / 2, NA_real_),
    dbp_mean23 = ifelse(complete.cases(dbp2, dbp3),
                        (dbp2 + dbp3) / 2, NA_real_),

    sbp_mean123 = ifelse(complete.cases(sbp1, sbp2, sbp3),
                         (sbp1 + sbp2 + sbp3) / 3, NA_real_),
    dbp_mean123 = ifelse(complete.cases(dbp1, dbp2, dbp3),
                         (dbp1 + dbp2 + dbp3) / 3, NA_real_),

    hr_mean23 = ifelse(complete.cases(hr2, hr3),
                       (hr2 + hr3) / 2, NA_real_),

    d_sbp_21 = sbp2 - sbp1,
    d_sbp_31 = sbp3 - sbp1,
    d_sbp_32 = sbp3 - sbp2,
    d_sbp_mean23_r1 = sbp_mean23 - sbp1,

    d_dbp_21 = dbp2 - dbp1,
    d_dbp_31 = dbp3 - dbp1,
    d_dbp_32 = dbp3 - dbp2,
    d_dbp_mean23_r1 = dbp_mean23 - dbp1,

    d_hr_21 = hr2 - hr1,
    d_hr_31 = hr3 - hr1,
    d_hr_32 = hr3 - hr2,
    d_hr_mean23_r1 = hr_mean23 - hr1,

    raised_r1 = ifelse(
      complete.cases(sbp1, dbp1),
      as.integer(sbp1 >= 140 | dbp1 >= 90), NA_integer_
    ),
    raised_r2 = ifelse(
      complete.cases(sbp2, dbp2),
      as.integer(sbp2 >= 140 | dbp2 >= 90), NA_integer_
    ),
    raised_r3 = ifelse(
      complete.cases(sbp3, dbp3),
      as.integer(sbp3 >= 140 | dbp3 >= 90), NA_integer_
    ),
    raised_mean12 = ifelse(
      complete.cases(sbp_mean12, dbp_mean12),
      as.integer(sbp_mean12 >= 140 | dbp_mean12 >= 90), NA_integer_
    ),
    raised_mean23 = ifelse(
      complete.cases(sbp_mean23, dbp_mean23),
      as.integer(sbp_mean23 >= 140 | dbp_mean23 >= 90), NA_integer_
    ),
    raised_mean123 = ifelse(
      complete.cases(sbp_mean123, dbp_mean123),
      as.integer(sbp_mean123 >= 140 | dbp_mean123 >= 90), NA_integer_
    ),

    htn_r1 = ifelse(
      complete.cases(raised_r1, bp_med),
      as.integer(raised_r1 == 1 | bp_med == 1), NA_integer_
    ),
    htn_mean23 = ifelse(
      complete.cases(raised_mean23, bp_med),
      as.integer(raised_mean23 == 1 | bp_med == 1), NA_integer_
    )
  )

bp <- dat |>
  filter(complete_bp_all) |>
  mutate(
    reclass = case_when(
      raised_r1 == 0 & raised_mean23 == 0 ~ "Stable non-raised",
      raised_r1 == 1 & raised_mean23 == 1 ~ "Stable raised",
      raised_r1 == 1 & raised_mean23 == 0 ~ "Downward reclassification",
      raised_r1 == 0 & raised_mean23 == 1 ~ "Upward reclassification"
    ),
    any_reclass = as.integer(raised_r1 != raised_mean23),
    downward = as.integer(raised_r1 == 1 & raised_mean23 == 0),
    upward = as.integer(raised_r1 == 0 & raised_mean23 == 1),
    class_diff = raised_r1 - raised_mean23,
    threshold_margin = pmax(sbp1 - 140, dbp1 - 90),

    # Defined on the parent analytic dataset so survey-domain analyses can use
    # survey::subset() without rebuilding the sampling design after filtering.
    down_conditional = ifelse(
      raised_r1 == 1,
      as.integer(raised_mean23 == 0),
      NA_integer_
    ),
    margin_cat = cut(
      threshold_margin,
      breaks = c(-Inf, 5, 10, 20, Inf),
      right = FALSE,
      labels = c("0-<5","5-<10","10-<20",">=20")
    ),

    # Cross-variable BP ordering QC. These flags do NOT alter the primary data.
    flag_bp_order_r1 = dbp1 >= sbp1,
    flag_bp_order_r2 = dbp2 >= sbp2,
    flag_bp_order_r3 = dbp3 >= sbp3,
    flag_bp_order = flag_bp_order_r1 | flag_bp_order_r2 | flag_bp_order_r3,
    flag_bp_strict_reversal =
      dbp1 > sbp1 | dbp2 > sbp2 | dbp3 > sbp3
  )

# ------------------------------------------------------------------------------
# 5. PARENT SURVEY DESIGN
# ------------------------------------------------------------------------------

des <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = bp
)

# ------------------------------------------------------------------------------
# 6. DATA CHECKS
# ------------------------------------------------------------------------------

completeness <- data.frame(
  raw_n = nrow(dat),
  common_bp_n = nrow(bp),
  complete_percent = 100 * nrow(bp) / nrow(dat)
)

write.csv(completeness,
          file.path(OUT_DIR, "01_Analysis_Population.csv"),
          row.names = FALSE)

# Flag physiologically extreme values without automatic deletion.
flags <- data.frame(
  variable = c("sbp1","sbp2","sbp3","dbp1","dbp2","dbp3"),
  below_flag = c(
    sum(bp$sbp1 < 60, na.rm=TRUE),
    sum(bp$sbp2 < 60, na.rm=TRUE),
    sum(bp$sbp3 < 60, na.rm=TRUE),
    sum(bp$dbp1 < 30, na.rm=TRUE),
    sum(bp$dbp2 < 30, na.rm=TRUE),
    sum(bp$dbp3 < 30, na.rm=TRUE)
  ),
  above_flag = c(
    sum(bp$sbp1 > 300, na.rm=TRUE),
    sum(bp$sbp2 > 300, na.rm=TRUE),
    sum(bp$sbp3 > 300, na.rm=TRUE),
    sum(bp$dbp1 > 200, na.rm=TRUE),
    sum(bp$dbp2 > 200, na.rm=TRUE),
    sum(bp$dbp3 > 200, na.rm=TRUE)
  )
)

write.csv(flags,
          file.path(OUT_DIR, "02_BP_Plausibility_Flags.csv"),
          row.names = FALSE)

# Cross-variable BP ordering checks. The original recorded values are retained.
bp_order_qc_summary <- data.frame(
  check = c(
    "Participants with any DBP >= SBP",
    "Participants with any DBP > SBP",
    "Reading 1 pairs with DBP >= SBP",
    "Reading 2 pairs with DBP >= SBP",
    "Reading 3 pairs with DBP >= SBP",
    "Total reading pairs with DBP >= SBP"
  ),
  count = c(
    sum(bp$flag_bp_order, na.rm = TRUE),
    sum(bp$flag_bp_strict_reversal, na.rm = TRUE),
    sum(bp$flag_bp_order_r1, na.rm = TRUE),
    sum(bp$flag_bp_order_r2, na.rm = TRUE),
    sum(bp$flag_bp_order_r3, na.rm = TRUE),
    sum(bp$flag_bp_order_r1, na.rm = TRUE) +
      sum(bp$flag_bp_order_r2, na.rm = TRUE) +
      sum(bp$flag_bp_order_r3, na.rm = TRUE)
  )
)

write.csv(
  bp_order_qc_summary,
  file.path(OUT_DIR, "02A_BP_Order_QC_Summary.csv"),
  row.names = FALSE
)

bp_order_flagged_records <- bp |>
  filter(flag_bp_order) |>
  select(
    pid, stratum, psu,
    sbp1, dbp1, sbp2, dbp2, sbp3, dbp3,
    flag_bp_order_r1, flag_bp_order_r2, flag_bp_order_r3,
    flag_bp_strict_reversal,
    raised_r1, raised_mean23, downward, upward, any_reclass
  )

# Participant-level records are not needed for the published aggregate outputs.
# Export only for authorised local quality-control work.
if (EXPORT_RECORD_QC) {
  write.csv(
    bp_order_flagged_records,
    file.path(OUT_DIR, "02B_BP_Order_Flagged_Records.csv"),
    row.names = FALSE
  )
  warning("Participant-level QC file created. Keep it private.", call. = FALSE)
}

# Reproducible Table 1 export from the final cleaned complete-BP sample.
# Percentages here are unweighted analytic-sample percentages, matching the
# manuscript Table 1 convention.
table1_export <- bind_rows(
  data.frame(
    characteristic = "Participants", level = "All",
    N_available = nrow(bp), n = nrow(bp), percent = 100,
    mean = NA_real_, SD = NA_real_
  ),
  data.frame(
    characteristic = "Age, years", level = "Mean (SD)",
    N_available = sum(!is.na(bp$age)), n = NA_real_, percent = NA_real_,
    mean = mean(bp$age, na.rm = TRUE), SD = sd(bp$age, na.rm = TRUE)
  ),
  data.frame(
    characteristic = "Sex", level = c("Men", "Women"),
    N_available = sum(!is.na(bp$sex_f)),
    n = c(sum(bp$sex_f == "Men", na.rm = TRUE),
          sum(bp$sex_f == "Women", na.rm = TRUE)),
    percent = 100 * c(mean(bp$sex_f == "Men", na.rm = TRUE),
                      mean(bp$sex_f == "Women", na.rm = TRUE)),
    mean = NA_real_, SD = NA_real_
  ),
  data.frame(
    characteristic = "Residence", level = c("Urban", "Rural"),
    N_available = sum(!is.na(bp$residence)),
    n = c(sum(bp$residence == "Urban", na.rm = TRUE),
          sum(bp$residence == "Rural", na.rm = TRUE)),
    percent = 100 * c(mean(bp$residence == "Urban", na.rm = TRUE),
                      mean(bp$residence == "Rural", na.rm = TRUE)),
    mean = NA_real_, SD = NA_real_
  ),
  data.frame(
    characteristic = "BMI, kg/m2", level = "Mean (SD)",
    N_available = sum(!is.na(bp$bmi)), n = NA_real_, percent = NA_real_,
    mean = mean(bp$bmi, na.rm = TRUE), SD = sd(bp$bmi, na.rm = TRUE)
  ),
  data.frame(
    characteristic = "Waist circumference, cm", level = "Mean (SD)",
    N_available = sum(!is.na(bp$waist_cm)), n = NA_real_, percent = NA_real_,
    mean = mean(bp$waist_cm, na.rm = TRUE), SD = sd(bp$waist_cm, na.rm = TRUE)
  ),
  data.frame(
    characteristic = "Current smoking", level = "Yes",
    N_available = sum(!is.na(bp$current_smoking)),
    n = sum(bp$current_smoking == 1, na.rm = TRUE),
    percent = 100 * mean(bp$current_smoking == 1, na.rm = TRUE),
    mean = NA_real_, SD = NA_real_
  ),
  data.frame(
    characteristic = "Current smokeless-tobacco use", level = "Yes",
    N_available = sum(!is.na(bp$current_smokeless)),
    n = sum(bp$current_smokeless == 1, na.rm = TRUE),
    percent = 100 * mean(bp$current_smokeless == 1, na.rm = TRUE),
    mean = NA_real_, SD = NA_real_
  ),
  data.frame(
    characteristic = "Current antihypertensive medication", level = "Yes",
    N_available = sum(!is.na(bp$bp_med)),
    n = sum(bp$bp_med == 1, na.rm = TRUE),
    percent = 100 * mean(bp$bp_med == 1, na.rm = TRUE),
    mean = NA_real_, SD = NA_real_
  ),
  data.frame(
    characteristic = "BP cuff size", level = c("Small", "Medium", "Large"),
    N_available = sum(!is.na(bp$cuff_size)),
    n = c(sum(bp$cuff_size == "Small", na.rm = TRUE),
          sum(bp$cuff_size == "Medium", na.rm = TRUE),
          sum(bp$cuff_size == "Large", na.rm = TRUE)),
    percent = 100 * c(mean(bp$cuff_size == "Small", na.rm = TRUE),
                      mean(bp$cuff_size == "Medium", na.rm = TRUE),
                      mean(bp$cuff_size == "Large", na.rm = TRUE)),
    mean = NA_real_, SD = NA_real_
  )
)

write.csv(
  table1_export,
  file.path(OUT_DIR, "02C_Table1_Participant_Characteristics.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 7. SEQUENTIAL BP LEVELS AND PAIRED CHANGES
# ------------------------------------------------------------------------------

level_vars <- c("sbp1","sbp2","sbp3","dbp1","dbp2","dbp3")
bp_levels <- bind_rows(lapply(level_vars, function(v) svy_mean_ci(des, v)))

write.csv(bp_levels,
          file.path(OUT_DIR, "03_BP_Levels_Across_Readings.csv"),
          row.names = FALSE)

change_vars <- c(
  "d_sbp_21","d_sbp_31","d_sbp_32","d_sbp_mean23_r1",
  "d_dbp_21","d_dbp_31","d_dbp_32","d_dbp_mean23_r1"
)

bp_changes <- bind_rows(lapply(change_vars, function(v) svy_mean_ci(des, v)))

write.csv(bp_changes,
          file.path(OUT_DIR, "04_Paired_BP_Changes.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 8. PROTOCOL CLASSIFICATION ON COMMON SAMPLE
# ------------------------------------------------------------------------------

protocol_vars <- c(
  "raised_r1","raised_r2","raised_r3",
  "raised_mean12","raised_mean23","raised_mean123"
)

protocol_table <- bind_rows(lapply(protocol_vars, function(v) {
  x <- bp[[v]]
  est <- svy_mean_ci(des, v)

  data.frame(
    protocol = v,
    N = nrow(bp),
    n_raised = sum(x == 1),
    percent = 100 * mean(x == 1),
    lower95_percent = 100 * est$lower95,
    upper95_percent = 100 * est$upper95
  )
}))

write.csv(protocol_table,
          file.path(OUT_DIR, "05_Raised_BP_By_Protocol.csv"),
          row.names = FALSE)

# Secondary hypertension including medication.
bp_med_complete <- bp |>
  filter(!is.na(bp_med))

des_med <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = bp_med_complete
)

htn_table <- bind_rows(
  transform(svy_mean_ci(des_med, "htn_r1"), protocol = "Reading 1"),
  transform(svy_mean_ci(des_med, "htn_mean23"), protocol = "Mean Readings 2-3")
) |>
  transmute(
    protocol,
    N = nrow(bp_med_complete),
    percent = 100 * estimate,
    lower95_percent = 100 * lower95,
    upper95_percent = 100 * upper95
  )

write.csv(htn_table,
          file.path(OUT_DIR, "06_Hypertension_Including_Medication.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 9. PRIMARY PAIRED CLASSIFICATION DIFFERENCE AND RECLASSIFICATION
# ------------------------------------------------------------------------------

paired_diff <- svy_mean_ci(des, "class_diff") |>
  transmute(
    comparison = "Reading 1 minus mean Readings 2-3",
    difference_percentage_points = 100 * estimate,
    lower95_pp = 100 * lower95,
    upper95_pp = 100 * upper95
  )

write.csv(paired_diff,
          file.path(OUT_DIR, "07_Primary_Paired_Classification_Difference.csv"),
          row.names = FALSE)

reclass_indicators <- c("any_reclass","downward","upward")
reclass_design <- bind_rows(lapply(reclass_indicators, function(v) {
  est <- svy_mean_ci(des, v)
  data.frame(
    outcome = v,
    N = nrow(bp),
    n = sum(bp[[v]] == 1),
    percent = 100 * est$estimate,
    lower95_percent = 100 * est$lower95,
    upper95_percent = 100 * est$upper95
  )
}))

write.csv(reclass_design,
          file.path(OUT_DIR, "08_Reclassification_Design_Based.csv"),
          row.names = FALSE)

transition <- with(
  bp,
  table(
    Reading1 = factor(raised_r1, levels = c(0,1),
                      labels = c("Not raised","Raised")),
    Mean23 = factor(raised_mean23, levels = c(0,1),
                    labels = c("Not raised","Raised"))
  )
)

write.csv(as.data.frame.matrix(transition),
          file.path(OUT_DIR, "09_Transition_Matrix.csv"))

kappa <- cohen_kappa_binary(bp$raised_r1, bp$raised_mean23)

write.csv(kappa,
          file.path(OUT_DIR, "10_Agreement_Kappa.csv"),
          row.names = FALSE)

# Conditional downward reclassification among those raised at Reading 1.
# Use a domain subset of the parent design so PSUs with zero domain members
# remain part of the survey variance structure.
raised1 <- bp |>
  filter(raised_r1 == 1)

des_raised1 <- subset(des, raised_r1 == 1)

down_cond <- svy_mean_ci(des_raised1, "down_conditional") |>
  transmute(
    N_initially_raised = nrow(raised1),
    n_downward = sum(raised1$down_conditional == 1),
    percent_downward = 100 * estimate,
    lower95_percent = 100 * lower95,
    upper95_percent = 100 * upper95
  )

write.csv(down_cond,
          file.path(OUT_DIR, "11_Downward_Reclassification_Among_Initially_Raised.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 10. RELIABILITY / REPEATABILITY
# ------------------------------------------------------------------------------

sbp_mat <- bp[, c("sbp1","sbp2","sbp3")]
dbp_mat <- bp[, c("dbp1","dbp2","dbp3")]

icc_sbp_single <- irr::icc(sbp_mat,
                           model = "twoway",
                           type = "agreement",
                           unit = "single")
icc_sbp_avg <- irr::icc(sbp_mat,
                        model = "twoway",
                        type = "agreement",
                        unit = "average")

icc_dbp_single <- irr::icc(dbp_mat,
                           model = "twoway",
                           type = "agreement",
                           unit = "single")
icc_dbp_avg <- irr::icc(dbp_mat,
                        model = "twoway",
                        type = "agreement",
                        unit = "average")

sw_sbp <- within_subject_sd(sbp_mat)
sw_dbp <- within_subject_sd(dbp_mat)

reliability <- data.frame(
  measure = c("SBP","DBP"),
  ICC_single = c(icc_sbp_single$value, icc_dbp_single$value),
  ICC_single_lower95 = c(icc_sbp_single$lbound, icc_dbp_single$lbound),
  ICC_single_upper95 = c(icc_sbp_single$ubound, icc_dbp_single$ubound),
  ICC_average = c(icc_sbp_avg$value, icc_dbp_avg$value),
  ICC_average_lower95 = c(icc_sbp_avg$lbound, icc_dbp_avg$lbound),
  ICC_average_upper95 = c(icc_sbp_avg$ubound, icc_dbp_avg$ubound),
  within_subject_SD = c(sw_sbp, sw_dbp),
  repeatability_coefficient = 1.96 * sqrt(2) * c(sw_sbp, sw_dbp)
)

write.csv(reliability,
          file.path(OUT_DIR, "12_Reliability_Repeatability.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 11. BLAND-ALTMAN
# ------------------------------------------------------------------------------

ba <- bp |>
  mutate(
    sbp_diff = sbp1 - sbp_mean23,
    sbp_pair_mean = (sbp1 + sbp_mean23) / 2,
    dbp_diff = dbp1 - dbp_mean23,
    dbp_pair_mean = (dbp1 + dbp_mean23) / 2
  )

des_ba <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = ba
)

sbp_bias <- svy_mean_ci(des_ba, "sbp_diff")
dbp_bias <- svy_mean_ci(des_ba, "dbp_diff")

ba_summary <- data.frame(
  measure = c("SBP","DBP"),
  mean_bias = c(sbp_bias$estimate, dbp_bias$estimate),
  mean_bias_lower95 = c(sbp_bias$lower95, dbp_bias$lower95),
  mean_bias_upper95 = c(sbp_bias$upper95, dbp_bias$upper95),
  SD_difference = c(sd(ba$sbp_diff), sd(ba$dbp_diff))
) |>
  mutate(
    lower_LOA = mean_bias - 1.96 * SD_difference,
    upper_LOA = mean_bias + 1.96 * SD_difference
  )

write.csv(ba_summary,
          file.path(OUT_DIR, "13_Bland_Altman_Summary.csv"),
          row.names = FALSE)

prop_sbp <- svyglm(sbp_diff ~ sbp_pair_mean, design = des_ba)
prop_dbp <- svyglm(dbp_diff ~ dbp_pair_mean, design = des_ba)

prop_bias <- bind_rows(
  data.frame(
    measure = "SBP",
    term = names(coef(prop_sbp)),
    estimate = coef(prop_sbp),
    SE = sqrt(diag(vcov(prop_sbp)))
  ),
  data.frame(
    measure = "DBP",
    term = names(coef(prop_dbp)),
    estimate = coef(prop_dbp),
    SE = sqrt(diag(vcov(prop_dbp)))
  )
) |>
  mutate(
    lower95 = estimate - 1.96 * SE,
    upper95 = estimate + 1.96 * SE,
    p = 2 * pnorm(abs(estimate / SE), lower.tail = FALSE)
  )

write.csv(prop_bias,
          file.path(OUT_DIR, "14_Bland_Altman_Proportional_Bias.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 12. THRESHOLD PROXIMITY
# ------------------------------------------------------------------------------

# threshold_margin, margin_cat, and down_conditional were created before the
# parent survey design, so this remains a true survey-domain analysis.
raised1 <- bp |>
  filter(raised_r1 == 1)

des_raised1 <- subset(des, raised_r1 == 1)

margin_cat_raw <- svyby(
  ~down_conditional,
  ~margin_cat,
  design = des_raised1,
  FUN = svymean,
  na.rm = TRUE,
  vartype = "se"
) |>
  as.data.frame()

# survey::svyby() normally names the standard-error column "se" for one
# outcome; retain a guard for package-version naming differences.
se_candidates <- grep("^se($|\\.)", names(margin_cat_raw), value = TRUE)
if (length(se_candidates) < 1L) {
  stop("Could not identify the SE column returned by svyby().")
}
margin_cat_raw$se <- margin_cat_raw[[se_candidates[1]]]

margin_counts <- raised1 |>
  group_by(margin_cat) |>
  summarise(
    N = dplyr::n(),
    n_downward = sum(down_conditional == 1, na.rm = TRUE),
    .groups = "drop"
  )

margin_cat_table <- margin_cat_raw |>
  transmute(
    margin_cat = as.character(margin_cat),
    down_conditional = down_conditional,
    se = se,
    lower95_untruncated = down_conditional - 1.96 * se,
    upper95_untruncated = down_conditional + 1.96 * se,
    lower95 = pmax(0, lower95_untruncated),
    upper95 = pmin(1, upper95_untruncated),
    percent = 100 * down_conditional,
    lower95_percent = 100 * lower95,
    upper95_percent = 100 * upper95
  ) |>
  left_join(
    margin_counts |> mutate(margin_cat = as.character(margin_cat)),
    by = "margin_cat"
  ) |>
  select(
    margin_cat, N, n_downward,
    down_conditional, se,
    lower95_untruncated, upper95_untruncated,
    lower95, upper95,
    percent, lower95_percent, upper95_percent
  )

write.csv(
  margin_cat_table,
  file.path(OUT_DIR, "15_Downward_Reclassification_By_Threshold_Margin.csv"),
  row.names = FALSE
)

# Spline model for probability of downward reclassification.
# This main threshold-proximity curve is intentionally UNADJUSTED.
# It describes the measurement/classification relationship itself rather than
# an etiological association. Participant characteristics are handled in the
# subsequent regression models.

margin_knots <- as.numeric(
  quantile(
    raised1$threshold_margin,
    probs = c(0.05, 0.35, 0.65, 0.95),
    na.rm = TRUE
  )
)

if (length(unique(margin_knots)) < 4L) {
  stop(
    "Threshold-margin spline knots are duplicated. ",
    "Inspect the threshold_margin distribution before modelling."
  )
}

margin_basis <- splines::ns(
  raised1$threshold_margin,
  knots = margin_knots[2:3],
  Boundary.knots = margin_knots[c(1, 4)]
)

if (ncol(margin_basis) != 3L) {
  stop(
    "Expected 3 threshold-margin spline basis columns; got ",
    ncol(margin_basis), "."
  )
}

colnames(margin_basis) <- paste0("margin_ns", 1:3)

# Map the raised-domain spline basis back to the parent analytic dataset by PID
# before subsetting the survey design. This preserves the original PSU structure.
if (anyDuplicated(bp$pid)) {
  stop("PID must be unique before mapping spline basis columns to the parent design.")
}

bp_margin_parent <- bp |>
  dplyr::select(-dplyr::any_of(paste0("margin_ns", 1:4)))

for (j in seq_len(ncol(margin_basis))) {
  bp_margin_parent[[colnames(margin_basis)[j]]] <- NA_real_
}

idx_raised <- match(raised1$pid, bp_margin_parent$pid)
if (anyNA(idx_raised)) {
  stop("Could not map all raised-domain rows back to the parent analytic dataset.")
}

for (j in seq_len(ncol(margin_basis))) {
  bp_margin_parent[[colnames(margin_basis)[j]]][idx_raised] <- margin_basis[, j]
}

raised1 <- bp_margin_parent |>
  filter(raised_r1 == 1)

des_margin_parent <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = bp_margin_parent
)

des_raised1 <- subset(des_margin_parent, raised_r1 == 1)

margin_model <- svyglm(
  down_conditional ~ margin_ns1 + margin_ns2 + margin_ns3,
  design = des_raised1,
  family = quasibinomial()
)

# Joint test of the flexible threshold-margin relationship.
margin_joint_test <- survey::regTermTest(
  margin_model,
  ~ margin_ns1 + margin_ns2 + margin_ns3
)

writeLines(
  capture.output(margin_joint_test),
  file.path(OUT_DIR, "16A_Threshold_Margin_Joint_Test.txt")
)

grid <- data.frame(
  threshold_margin = seq(
    margin_knots[1],
    margin_knots[4],
    length.out = 200
  )
)

B_margin <- splines::ns(
  grid$threshold_margin,
  knots = margin_knots[2:3],
  Boundary.knots = margin_knots[c(1, 4)]
)

grid$margin_ns1 <- B_margin[, 1]
grid$margin_ns2 <- B_margin[, 2]
grid$margin_ns3 <- B_margin[, 3]

pred <- predict(
  margin_model,
  newdata = grid,
  type = "link",
  se.fit = TRUE
)

# survey::predict.svyglm returns a "svystat" vector; variance is an attribute.
grid$fit_link <- as.numeric(pred)
pred_var <- attr(pred, "var")

if (is.null(pred_var)) {
  stop("Prediction variances were not returned by predict.svyglm().")
}

if (is.matrix(pred_var)) {
  grid$se_link <- sqrt(pmax(diag(pred_var), 0))
} else {
  grid$se_link <- sqrt(pmax(as.numeric(pred_var), 0))
}

if (length(grid$fit_link) != nrow(grid) ||
    length(grid$se_link) != nrow(grid)) {
  stop("Threshold prediction length mismatch.")
}

grid$probability <- plogis(grid$fit_link)
grid$lower95 <- plogis(grid$fit_link - 1.96 * grid$se_link)
grid$upper95 <- plogis(grid$fit_link + 1.96 * grid$se_link)

write.csv(
  grid,
  file.path(
    OUT_DIR,
    "16_Threshold_Margin_Predicted_Probability.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 13. DETERMINANTS OF DOWNWARD RECLASSIFICATION
# ------------------------------------------------------------------------------

# Define the complete-case model domain on the parent dataset.
bp_model_parent <- bp_margin_parent
bp_model_parent$model_complete <- with(
  bp_model_parent,
  raised_r1 == 1 & complete.cases(
    down_conditional, threshold_margin,
    age, sex_f, residence,
    bmi, waist_cm, current_smoking, current_smokeless,
    bp_med, cuff_size
  )
)

model_dat <- bp_model_parent |>
  filter(model_complete)

# Precompute age spline basis on exactly the intended complete-case model domain.
age_basis_model <- splines::ns(model_dat$age, df = 4)
colnames(age_basis_model) <- paste0("age_ns", 1:4)

# Construct the threshold-margin spline separately on the complete-case
# regression domain using the same pre-specified knots. The domain-specific
# basis need not be numerically identical to that for all initially raised
# participants.
margin_basis_model <- splines::ns(
  model_dat$threshold_margin,
  knots = margin_knots[2:3],
  Boundary.knots = margin_knots[c(1, 4)]
)
colnames(margin_basis_model) <- paste0("margin_ns", 1:3)

# Diagnostic only: compare the raised-domain and model-domain bases on the
# same complete-case rows. Equality is not required to fit the specified
# regression models; the diagnostic records differences between the bases.
existing_margin_basis <- as.matrix(
  model_dat[, paste0("margin_ns", 1:3), drop = FALSE]
)
if (!identical(dim(existing_margin_basis), dim(margin_basis_model))) {
  stop("Unexpected threshold spline dimension mismatch in model sample.")
}
model_basis_max_abs_difference <- max(
  abs(existing_margin_basis - unclass(margin_basis_model))
)
if (!is.finite(model_basis_max_abs_difference)) {
  stop("Non-finite threshold spline basis diagnostic in model sample.")
}
write.csv(
  data.frame(
    model_sample_n = nrow(model_dat),
    spline_basis_columns = ncol(margin_basis_model),
    maximum_absolute_difference = model_basis_max_abs_difference,
    knots_05 = margin_knots[1], knots_35 = margin_knots[2],
    knots_65 = margin_knots[3], knots_95 = margin_knots[4]
  ),
  file.path(OUT_DIR, "16B_Model_Margin_Spline_Basis_Diagnostic.csv"),
  row.names = FALSE
)

# Map both model-domain spline bases to their matching parent records by
# unique PID before survey-domain subsetting. This retains the parent survey
# structure for variance estimation and preserves the fitted basis values,
# knots and model specification.
bp_model_parent <- bp_model_parent |>
  dplyr::select(-dplyr::any_of(paste0("age_ns", 1:4)))

for (j in seq_len(ncol(age_basis_model))) {
  bp_model_parent[[colnames(age_basis_model)[j]]] <- NA_real_
}

idx_model <- match(model_dat$pid, bp_model_parent$pid)
if (anyNA(idx_model) || anyDuplicated(idx_model)) {
  stop("Cannot uniquely map complete-case model rows to the parent design.")
}

for (j in seq_len(ncol(age_basis_model))) {
  bp_model_parent[[colnames(age_basis_model)[j]]][idx_model] <- age_basis_model[, j]
}
for (j in seq_len(ncol(margin_basis_model))) {
  bp_model_parent[[colnames(margin_basis_model)[j]]][idx_model] <- margin_basis_model[, j]
}

# Check the mapped values, rather than comparing bases computed on different
# sets of participants.
stopifnot(isTRUE(all.equal(
  unname(as.matrix(bp_model_parent[
    idx_model, paste0("margin_ns", 1:3), drop = FALSE
  ])),
  unname(unclass(margin_basis_model)),
  tolerance = 1e-12, check.attributes = FALSE
)))

model_dat <- bp_model_parent |>
  filter(model_complete)

des_model_parent <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = bp_model_parent
)

des_model <- subset(des_model_parent, model_complete)

# Model A1: demographic characteristics
m1 <- svyglm(
  down_conditional ~
    age_ns1 + age_ns2 + age_ns3 + age_ns4 +
    sex_f + residence,
  design = des_model,
  family = quasipoisson(link = "log")
)

# Model A2: add anthropometric and behavioural characteristics
m2 <- svyglm(
  down_conditional ~
    age_ns1 + age_ns2 + age_ns3 + age_ns4 +
    sex_f + residence +
    bmi + waist_cm + current_smoking + current_smokeless,
  design = des_model,
  family = quasipoisson(link = "log")
)

# Model A3: participant-characteristics model.
m3 <- svyglm(
  down_conditional ~
    age_ns1 + age_ns2 + age_ns3 + age_ns4 +
    sex_f + residence +
    bmi + waist_cm + current_smoking + current_smokeless +
    bp_med + cuff_size,
  design = des_model,
  family = quasipoisson(link = "log")
)

# Model B: measurement-instability model.
# Adds nonlinear distance above the Reading-1 threshold to determine whether
# apparent participant-characteristic associations remain after accounting for
# proximity to the 140/90 decision boundary.
m4 <- svyglm(
  down_conditional ~
    age_ns1 + age_ns2 + age_ns3 + age_ns4 +
    sex_f + residence +
    bmi + waist_cm + current_smoking + current_smokeless +
    bp_med + cuff_size +
    margin_ns1 + margin_ns2 + margin_ns3,
  design = des_model,
  family = quasipoisson(link = "log")
)

# Full coefficient output retained for reproducibility.
model_results_full <- bind_rows(
  transform(extract_pr(m1), model = "Model A1"),
  transform(extract_pr(m2), model = "Model A2"),
  transform(extract_pr(m3), model = "Model A3"),
  transform(extract_pr(m4), model = "Model B")
)

write.csv(
  model_results_full,
  file.path(OUT_DIR, "17A_Downward_Reclassification_PR_Models_FULL.csv"),
  row.names = FALSE
)

# Publication-ready coefficient table:
# remove intercepts and spline-basis coefficients, which are not directly
# interpretable epidemiologically.
model_results_publication <- model_results_full |>
  filter(
    term != "(Intercept)",
    !grepl("^age_ns", term),
    !grepl("^margin_ns", term)
  )

write.csv(
  model_results_publication,
  file.path(OUT_DIR, "17_Downward_Reclassification_PR_Models_PUBLICATION.csv"),
  row.names = FALSE
)

# Joint Wald-type tests for overall associations represented by spline terms.
joint_test_to_df <- function(model, formula_term, model_name, construct) {
  z <- survey::regTermTest(model, formula_term)
  data.frame(
    model = model_name,
    construct = construct,
    test_statistic = unname(z$Ftest),
    df_num = unname(z$df),
    df_den = if (!is.null(z$ddf)) unname(z$ddf) else NA_real_,
    p = unname(z$p)
  )
}

joint_tests <- bind_rows(
  joint_test_to_df(
    m1,
    ~ age_ns1 + age_ns2 + age_ns3 + age_ns4,
    "Model A1", "Age (4-df spline)"
  ),
  joint_test_to_df(
    m2,
    ~ age_ns1 + age_ns2 + age_ns3 + age_ns4,
    "Model A2", "Age (4-df spline)"
  ),
  joint_test_to_df(
    m3,
    ~ age_ns1 + age_ns2 + age_ns3 + age_ns4,
    "Model A3", "Age (4-df spline)"
  ),
  joint_test_to_df(
    m4,
    ~ age_ns1 + age_ns2 + age_ns3 + age_ns4,
    "Model B", "Age (4-df spline)"
  ),
  joint_test_to_df(
    m4,
    ~ margin_ns1 + margin_ns2 + margin_ns3,
    "Model B", "Threshold proximity (spline)"
  )
)

write.csv(
  joint_tests,
  file.path(OUT_DIR, "17B_Joint_Tests_Age_and_Threshold_Proximity.csv"),
  row.names = FALSE
)

# Explicitly document model denominators/event counts.
model_counts <- data.frame(
  analysis = c(
    "All initially raised participants",
    "Complete-case determinant model sample"
  ),
  N = c(
    nrow(raised1),
    nrow(model_dat)
  ),
  downward_events = c(
    sum(raised1$down_conditional == 1, na.rm = TRUE),
    sum(model_dat$down_conditional == 1, na.rm = TRUE)
  )
)

write.csv(
  model_counts,
  file.path(OUT_DIR, "17C_Model_Sample_Sizes_and_Events.csv"),
  row.names = FALSE
)

# Measurement-process assessment.
# Interviewer ID is not available in the analytic file. Device ID has many
# levels, so it is described rather than forced into the primary regression.
device_counts <- model_dat |>
  count(device_id, name = "n") |>
  arrange(desc(n))

write.csv(
  device_counts,
  file.path(OUT_DIR, "18_Device_ID_Distribution.csv"),
  row.names = FALSE
)

measurement_sensitivity_note <- c(
  paste0(
    "Interviewer ID usable levels in model sample: ",
    nlevels(droplevels(model_dat$interviewer_id))
  ),
  paste0(
    "Device ID levels in model sample: ",
    nlevels(droplevels(model_dat$device_id))
  ),
  "Cuff size is retained in the main participant-characteristics model.",
  "Interviewer ID is not used because it is unavailable in the analytic dataset.",
  "Device ID is described but is not forced into the main model because of its many levels."
)

writeLines(
  measurement_sensitivity_note,
  file.path(OUT_DIR, "18_Measurement_Process_Note.txt")
)

# ------------------------------------------------------------------------------
# 13A. SECONDARY PAIRWISE PROTOCOL RECLASSIFICATION VS MEAN READINGS 2-3
# ------------------------------------------------------------------------------

secondary_protocols <- c(
  raised_r1 = "Reading 1",
  raised_r2 = "Reading 2",
  raised_r3 = "Reading 3",
  raised_mean12 = "Mean readings 1-2",
  raised_mean123 = "Mean all three readings"
)

pairwise_protocol_results <- bind_rows(lapply(
  names(secondary_protocols),
  function(v) {
    tmp <- bp |>
      mutate(
        alt = .data[[v]],
        ref = raised_mean23,
        diff = alt - ref,
        any_reclass_tmp = as.integer(alt != ref),
        downward_tmp = as.integer(alt == 1 & ref == 0),
        upward_tmp = as.integer(alt == 0 & ref == 1)
      )

    dtmp <- svydesign(
      ids = ~psu,
      strata = ~stratum,
      weights = ~analysis_weight,
      nest = TRUE,
      data = tmp
    )

    est_diff <- svy_mean_ci(dtmp, "diff")
    est_any <- svy_mean_ci(dtmp, "any_reclass_tmp")
    est_down <- svy_mean_ci(dtmp, "downward_tmp")
    est_up <- svy_mean_ci(dtmp, "upward_tmp")

    data.frame(
      alternative_protocol = unname(secondary_protocols[[v]]),
      reference_protocol = "Mean readings 2-3",
      N = nrow(tmp),
      paired_difference_pp = 100 * est_diff$estimate,
      paired_difference_lower95_pp = 100 * est_diff$lower95,
      paired_difference_upper95_pp = 100 * est_diff$upper95,
      any_reclassification_percent = 100 * est_any$estimate,
      any_reclassification_lower95 = 100 * est_any$lower95,
      any_reclassification_upper95 = 100 * est_any$upper95,
      downward_percent = 100 * est_down$estimate,
      upward_percent = 100 * est_up$estimate
    )
  }
))

write.csv(
  pairwise_protocol_results,
  file.path(OUT_DIR, "18A_Secondary_Protocol_Reclassification_vs_Mean23.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 14. SENSITIVITY: EXCLUDE ANTIHYPERTENSIVE MEDICATION USERS
# ------------------------------------------------------------------------------

nomed <- bp |>
  filter(bp_med == 0)

des_nomed <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = nomed
)

sens_nomed <- bind_rows(
  transform(svy_mean_ci(des_nomed, "raised_r1"), protocol = "Reading 1"),
  transform(svy_mean_ci(des_nomed, "raised_mean23"), protocol = "Mean Readings 2-3"),
  transform(svy_mean_ci(des_nomed, "class_diff"), protocol = "Paired difference")
)

write.csv(sens_nomed,
          file.path(OUT_DIR, "19_Sensitivity_Exclude_Medication_Users.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 15. SENSITIVITY: SBP-ONLY AND DBP-ONLY RECLASSIFICATION
# ------------------------------------------------------------------------------

bp <- bp |>
  mutate(
    sbp_high_r1 = as.integer(sbp1 >= 140),
    sbp_high_m23 = as.integer(sbp_mean23 >= 140),
    dbp_high_r1 = as.integer(dbp1 >= 90),
    dbp_high_m23 = as.integer(dbp_mean23 >= 90),

    sbp_reclass = as.integer(sbp_high_r1 != sbp_high_m23),
    dbp_reclass = as.integer(dbp_high_r1 != dbp_high_m23),

    sbp_down = as.integer(sbp_high_r1 == 1 & sbp_high_m23 == 0),
    dbp_down = as.integer(dbp_high_r1 == 1 & dbp_high_m23 == 0)
  )

des2 <- svydesign(
  ids = ~psu,
  strata = ~stratum,
  weights = ~analysis_weight,
  nest = TRUE,
  data = bp
)

sens_component <- bind_rows(lapply(
  c("sbp_reclass","dbp_reclass","sbp_down","dbp_down"),
  function(v) {
    est <- svy_mean_ci(des2, v)
    data.frame(
      outcome = v,
      percent = 100 * est$estimate,
      lower95_percent = 100 * est$lower95,
      upper95_percent = 100 * est$upper95
    )
  }
))

write.csv(sens_component,
          file.path(OUT_DIR, "20_SBP_DBP_Component_Reclassification.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 15A. DATA-QUALITY SENSITIVITY: EXCLUDE ANY DBP >= SBP PAIR
# ------------------------------------------------------------------------------
# This is a sensitivity analysis only. The all-record N=9,275 analysis remains
# the primary analysis because the source values cannot be corrected from the
# available documentation. No SBP/DBP values are swapped or silently deleted.

bp_order_sens <- bp |>
  filter(!flag_bp_order)

des_order_sens <- subset(des, !flag_bp_order)

qc_r1 <- svy_mean_ci(des_order_sens, "raised_r1")
qc_m23 <- svy_mean_ci(des_order_sens, "raised_mean23")
qc_diff <- svy_mean_ci(des_order_sens, "class_diff")
qc_any <- svy_mean_ci(des_order_sens, "any_reclass")
qc_down <- svy_mean_ci(des_order_sens, "downward")
qc_up <- svy_mean_ci(des_order_sens, "upward")

qc_classification_sensitivity <- bind_rows(
  data.frame(
    metric = "Participants retained",
    N = nrow(bp_order_sens), n = NA_real_,
    estimate = nrow(bp_order_sens), lower95 = NA_real_, upper95 = NA_real_,
    unit = "n"
  ),
  data.frame(
    metric = "Initially raised at Reading 1",
    N = nrow(bp_order_sens),
    n = sum(bp_order_sens$raised_r1 == 1),
    estimate = 100 * qc_r1$estimate,
    lower95 = 100 * qc_r1$lower95,
    upper95 = 100 * qc_r1$upper95,
    unit = "percent"
  ),
  data.frame(
    metric = "Raised at mean Readings 2-3",
    N = nrow(bp_order_sens),
    n = sum(bp_order_sens$raised_mean23 == 1),
    estimate = 100 * qc_m23$estimate,
    lower95 = 100 * qc_m23$lower95,
    upper95 = 100 * qc_m23$upper95,
    unit = "percent"
  ),
  data.frame(
    metric = "Reading 1 minus mean Readings 2-3",
    N = nrow(bp_order_sens), n = NA_real_,
    estimate = 100 * qc_diff$estimate,
    lower95 = 100 * qc_diff$lower95,
    upper95 = 100 * qc_diff$upper95,
    unit = "percentage points"
  ),
  data.frame(
    metric = c("Any reclassification", "Downward reclassification",
               "Upward reclassification"),
    N = nrow(bp_order_sens),
    n = c(sum(bp_order_sens$any_reclass == 1),
          sum(bp_order_sens$downward == 1),
          sum(bp_order_sens$upward == 1)),
    estimate = 100 * c(qc_any$estimate, qc_down$estimate, qc_up$estimate),
    lower95 = 100 * c(qc_any$lower95, qc_down$lower95, qc_up$lower95),
    upper95 = 100 * c(qc_any$upper95, qc_down$upper95, qc_up$upper95),
    unit = "percent"
  )
)

write.csv(
  qc_classification_sensitivity,
  file.path(OUT_DIR, "20A_BP_Order_QC_Classification_Sensitivity.csv"),
  row.names = FALSE
)

# Reliability/repeatability and Bland-Altman dispersion sensitivity.
sbp_mat_qc <- bp_order_sens[, c("sbp1","sbp2","sbp3")]
dbp_mat_qc <- bp_order_sens[, c("dbp1","dbp2","dbp3")]

icc_sbp_single_qc <- irr::icc(
  sbp_mat_qc, model = "twoway", type = "agreement", unit = "single"
)
icc_dbp_single_qc <- irr::icc(
  dbp_mat_qc, model = "twoway", type = "agreement", unit = "single"
)

sw_sbp_qc <- within_subject_sd(sbp_mat_qc)
sw_dbp_qc <- within_subject_sd(dbp_mat_qc)

sbp_diff_qc <- bp_order_sens$sbp1 - bp_order_sens$sbp_mean23
dbp_diff_qc <- bp_order_sens$dbp1 - bp_order_sens$dbp_mean23

qc_reliability_sensitivity <- data.frame(
  sample = rep(c("All recorded BP pairs", "Exclude any DBP >= SBP"), each = 2),
  N = rep(c(nrow(bp), nrow(bp_order_sens)), each = 2),
  measure = rep(c("SBP", "DBP"), times = 2),
  ICC_single = c(
    icc_sbp_single$value, icc_dbp_single$value,
    icc_sbp_single_qc$value, icc_dbp_single_qc$value
  ),
  within_subject_SD = c(sw_sbp, sw_dbp, sw_sbp_qc, sw_dbp_qc),
  repeatability_coefficient = 1.96 * sqrt(2) *
    c(sw_sbp, sw_dbp, sw_sbp_qc, sw_dbp_qc),
  lower_LOA = c(
    ba_summary$lower_LOA[ba_summary$measure == "SBP"],
    ba_summary$lower_LOA[ba_summary$measure == "DBP"],
    mean(sbp_diff_qc) - 1.96 * sd(sbp_diff_qc),
    mean(dbp_diff_qc) - 1.96 * sd(dbp_diff_qc)
  ),
  upper_LOA = c(
    ba_summary$upper_LOA[ba_summary$measure == "SBP"],
    ba_summary$upper_LOA[ba_summary$measure == "DBP"],
    mean(sbp_diff_qc) + 1.96 * sd(sbp_diff_qc),
    mean(dbp_diff_qc) + 1.96 * sd(dbp_diff_qc)
  )
)

write.csv(
  qc_reliability_sensitivity,
  file.path(OUT_DIR, "20B_BP_Order_QC_Reliability_Sensitivity.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 16. HEART RATE (SUPPLEMENTARY)
# ------------------------------------------------------------------------------

hr_complete <- bp |>
  filter(complete.cases(hr1, hr2, hr3, hr_mean23)) |>
  mutate(
    hr_change = hr_mean23 - hr1,
    sbp_change = sbp_mean23 - sbp1,
    dbp_change = dbp_mean23 - dbp1
  )

hr_summary <- data.frame(
  measure = c("HR1","HR2","HR3","Mean23-minus-R1"),
  estimate = c(
    mean(hr_complete$hr1),
    mean(hr_complete$hr2),
    mean(hr_complete$hr3),
    mean(hr_complete$hr_change)
  )
)

hr_cor <- data.frame(
  comparison = c("HR change vs SBP change","HR change vs DBP change"),
  pearson_r = c(
    cor(hr_complete$hr_change, hr_complete$sbp_change),
    cor(hr_complete$hr_change, hr_complete$dbp_change)
  ),
  spearman_rho = c(
    cor(hr_complete$hr_change, hr_complete$sbp_change, method = "spearman"),
    cor(hr_complete$hr_change, hr_complete$dbp_change, method = "spearman")
  )
)

write.csv(hr_summary,
          file.path(OUT_DIR, "S1_Heart_Rate_Summary.csv"),
          row.names = FALSE)

write.csv(hr_cor,
          file.path(OUT_DIR, "S2_Heart_Rate_BP_Cochange.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# 17. PUBLICATION FIGURES
# ------------------------------------------------------------------------------

# Export vector PDFs and 300 dpi PNGs from the existing fitted models and
# analysis objects. Plot titles are omitted to match the publication layout.
# The Bland–Altman figure contains participant-level measurement pairs; keep
# generated files local and review data-sharing permissions before release.

save_publication_figure <- function(plot_object, pdf_filename, png_filename,
                              width, height) {
  ggplot2::ggsave(
    filename = file.path(OUT_DIR, pdf_filename),
    plot = plot_object,
    device = grDevices::pdf,
    width = width, height = height, units = "in",
    useDingbats = FALSE,
    bg = "white"
  )
  # Retain original PNG filenames for compatibility with manuscript assembly.
  ggplot2::ggsave(
    filename = file.path(OUT_DIR, png_filename),
    plot = plot_object,
    device = "png",
    width = width, height = height, units = "in",
    dpi = 300,
    bg = "white"
  )
}

# 17.1 Figure 1: Sequential SBP and DBP readings -------------------------------
plot_levels <- bp_levels |>
  dplyr::mutate(
    measure = ifelse(grepl("^sbp", variable), "SBP", "DBP"),
    reading = as.integer(sub(".*([123])$", "\\1", variable))
  )

p1 <- ggplot2::ggplot(
  plot_levels, ggplot2::aes(x = reading, y = estimate, group = measure)
) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = lower95, ymax = upper95),
                         width = 0.08) +
  ggplot2::facet_wrap(~measure, scales = "free_y", ncol = 1) +
  ggplot2::scale_x_continuous(
    breaks = 1:3, labels = c("Reading 1", "Reading 2", "Reading 3")
  ) +
  ggplot2::labs(
    x = "Measurement sequence",
    y = "Mean blood pressure (mmHg)"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_blank())

save_publication_figure(p1, "Figure_1.pdf",
                  "Figure_1_BP_Sequential_Readings.png", 7, 8)

# 17.2 Supplementary Figure S1: Bland–Altman ----------------------------------
ba_long <- dplyr::bind_rows(
  data.frame(measure = "SBP", pair_mean = ba$sbp_pair_mean,
             difference = ba$sbp_diff),
  data.frame(measure = "DBP", pair_mean = ba$dbp_pair_mean,
             difference = ba$dbp_diff)
)

ba_lines <- ba_summary |>
  dplyr::select(measure, mean_bias, lower_LOA, upper_LOA)

p2 <- ggplot2::ggplot(
  ba_long, ggplot2::aes(x = pair_mean, y = difference)
) +
  ggplot2::geom_point(alpha = 0.2, size = 0.7) +
  ggplot2::geom_hline(data = ba_lines,
                      ggplot2::aes(yintercept = mean_bias), linewidth = 0.6) +
  ggplot2::geom_hline(data = ba_lines,
                      ggplot2::aes(yintercept = lower_LOA),
                      linetype = "dashed") +
  ggplot2::geom_hline(data = ba_lines,
                      ggplot2::aes(yintercept = upper_LOA),
                      linetype = "dashed") +
  ggplot2::facet_wrap(~measure, scales = "free") +
  ggplot2::labs(
    x = "Mean of Reading 1 and mean Readings 2-3 (mmHg)",
    y = "Reading 1 minus mean Readings 2-3 (mmHg)"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_blank())

save_publication_figure(p2, "Supplementary_Figure_S1.pdf",
                  "Figure_2_Bland_Altman.png", 9, 5)

# 17.3 Figure 2: Raised-BP classification by protocol --------------------------
protocol_plot <- protocol_table |>
  dplyr::mutate(
    protocol_label = dplyr::recode(
      protocol,
      raised_r1 = "Reading 1",
      raised_r2 = "Reading 2",
      raised_r3 = "Reading 3",
      raised_mean12 = "Mean readings 1-2",
      raised_mean23 = "Mean readings 2-3",
      raised_mean123 = "Mean all three readings"
    )
  )

p3 <- ggplot2::ggplot(
  protocol_plot,
  ggplot2::aes(x = reorder(protocol_label, percent), y = percent)
) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = lower95_percent, ymax = upper95_percent),
    width = 0.12
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    x = NULL,
    y = "Participants classified with raised BP (%)"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_blank())

save_publication_figure(p3, "Figure_2.pdf",
                  "Figure_3_Classification_By_Protocol.png", 8, 5)

# 17.4 Figure 3: Threshold-proximity spline ------------------------------------
# Renders the uncertainty ribbon before the curve, so the curve stays visible.
p4 <- ggplot2::ggplot(
  grid, ggplot2::aes(x = threshold_margin, y = probability)
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = lower95, ymax = upper95), alpha = 0.2
  ) +
  ggplot2::geom_line() +
  ggplot2::labs(
    x = "Distance above the Reading 1 decision boundary (mmHg)",
    y = "Probability of downward reclassification"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(plot.title = ggplot2::element_blank())

save_publication_figure(p4, "Figure_3.pdf",
                  "Figure_4_Threshold_Proximity.png", 8, 5)

# ------------------------------------------------------------------------------
# 18. SESSION / SUMMARY
# ------------------------------------------------------------------------------

summary_lines <- c(
  paste0("Raw N: ", nrow(dat)),
  paste0("Common complete BP sample N: ", nrow(bp)),
  paste0("Initially raised at Reading 1: ", sum(bp$raised_r1 == 1)),
  paste0("Downward reclassification: ", sum(bp$downward == 1)),
  paste0("Upward reclassification: ", sum(bp$upward == 1)),
  paste0("Any reclassification: ", sum(bp$any_reclass == 1)),
  paste0("Participants with any DBP >= SBP pair: ",
         sum(bp$flag_bp_order, na.rm = TRUE)),
  paste0("QC sensitivity retained N: ", nrow(bp_order_sens)),
  "",
  "Primary paired classification result:",
  paste0(
    round(paired_diff$difference_percentage_points, 3),
    " percentage points (95% CI ",
    round(paired_diff$lower95_pp, 3), " to ",
    round(paired_diff$upper95_pp, 3), ")"
  ),
  "",
  "Interpret mean Readings 2-3 as a STEPS reference protocol, not a diagnostic gold standard.",
  "",
  "Final analysis includes:",
  "- unadjusted threshold-proximity spline;",
  "- participant-characteristics Model A3;",
  "- threshold-adjusted measurement-instability Model B;",
  "- joint spline tests rather than interpreting spline-basis coefficients;",
  "- secondary pairwise protocol reclassification comparisons;",
  "- parent-design survey-domain variance handling;",
  "- explicit DBP >= SBP quality-control sensitivity;",
  "- reproducible Table 1 and threshold-category CI exports."
)

writeLines(summary_lines,
           file.path(OUT_DIR, "00_Main_Analysis_Summary.txt"))

capture.output(sessionInfo(),
               file = file.path(OUT_DIR, "99_Session_Info.txt"))

cat("\nAnalysis complete.\n")
cat("Outputs saved to: ", OUT_DIR, "\n", sep = "")
