# ---------------------------------------------------------------------------
# Supplementary Data file: the numbers behind every figure
#
# Writes figures/supplementary_data.xlsx with a README sheet and one sheet per
# figure:
#   - forest plots:              point estimate, SE (when the figure used one),
#                                and the 95% CI exactly as plotted
#   - MAL-ED longitudinal (4):   estimate and 95% CI at each month
#   - effect modification (2, S4, S5, S8 by study): MSM intercept and slope,
#                                each with SE and 95% CI, their covariance, and
#                                the Wald p-value for slope = 0
#   - overlap diagnostics (S17): histogram bin edges and counts per group
#
# How it works: each figure script is run unchanged in its own environment with
# ggsave() replaced by a recorder. Nothing is written to figures/; instead,
# every variable that exists at the moment the script would save a figure is
# kept, and the plotted numbers are read from there. So the values in the
# workbook are the values the figure scripts plot.
#
# Run from the repository root (needs the real results/ files, plus the
# openxlsx package: renv::install("openxlsx")):
#   Rscript code/create_figures/supplementary_data.R
# ---------------------------------------------------------------------------

here::i_am("code/create_figures/supplementary_data.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(grid)
  library(openxlsx)
})
# Figure S17 uses impute_covariates() and one_hot_encode() from abxGrowth
if (requireNamespace("abxGrowth", quietly = TRUE)) {
  suppressPackageStartupMessages(library(abxGrowth))
}

# some figure scripts read results with paths relative to the repository root
setwd(here::here())

script_dir <- here::here("code/create_figures")
out_file   <- here::here("figures/supplementary_data.xlsx")

OUTCOME_NOTE <- "All effects are differences in HAZ. 95% CIs are as plotted in the figure."

# ---------------------------------------------------------------------------
# Figures to export
#   stem:   figure file name (without extension) that the script saves
#   script: figure script that makes it
#   sheet:  worksheet name (max 31 characters)
#   type:   how to read the plotted numbers (see extractors below)
#   args:   extra arguments for the extractor
# Some figure numbers appear twice (S7, S8, S15, S16) because scripts were
# renumbered over time; both versions are exported, delete what you don't use.
# ---------------------------------------------------------------------------

figures <- list(
  list(stem = "fig_1_case_control_results_two_level", script = "figure_1_case_control.R",
       sheet = "Fig1", type = "forest"),
  list(stem = "fig_2_effect_mod_ipd", script = "figure_2_effect_mod_age.R",
       sheet = "Fig2", type = "msm",
       args = list(modifier = "Age (months)",
                   panels = c(no_etiology_msm  = "A. Diarrhea with no etiology",
                              case_control_msm = "B. Non-diarrheal control"))),
  list(stem = "fig_3_no_etiology_results_two_level", script = "figure_3_no_etiology.R",
       sheet = "Fig3", type = "forest"),
  list(stem = "fig_4_longitudinal", script = "figure_4_MALED_longitudinal.R",
       sheet = "Fig4", type = "forest", args = list(obj = "combined_plot_data")),
  list(stem = "fig_5_abx_sus", script = "figure_5_abx_sus.R",
       sheet = "Fig5", type = "forest", args = list(obj = "subgroup_df")),

  list(stem = "fig_S1_obs_abx_use_severity", script = "figure_S1_sev_strat_case_control.R",
       sheet = "FigS1", type = "forest"),
  list(stem = "fig_S2_case_control_three_level", script = "figure_S2_case_control_three_level.R",
       sheet = "FigS2", type = "forest"),
  list(stem = "fig_S3_obs_abx_use_age_stratified", script = "figure_S3_observed_abx_use_age.R",
       sheet = "FigS3", type = "forest"),
  list(stem = "fig_S4_case_control_effect_mod_by_study", script = "figure_S4_case_control_effect_mod.R",
       sheet = "FigS4", type = "msm",
       args = list(modifier = "Age (months)",
                   panels = c(gems_msm = "GEMS", maled_msm = "MAL-ED", vida_msm = "VIDA"))),
  list(stem = "fig_S5_effect_mod_enr_haz", script = "figure_S5_effect_heterogeneity_haz.R",
       sheet = "FigS5", type = "msm",
       args = list(modifier = "Baseline HAZ",
                   panels = c(no_etiology_msm  = "A. Case-only (no etiology comparison)",
                              case_control_msm = "B. Case-control"))),
  list(stem = "fig_S6_sens_loo_case_control", script = "figure_S6_loo_case_control.R",
       sheet = "FigS6_LOO_case_control", type = "loo",
       args = list(results = "results_cc", labels = "study_labels_cc", p = "p_study_case_control")),
  list(stem = "fig_S7_no_etiology_age_stratified", script = "figure_S7_age_strat_no_etiology.R",
       sheet = "FigS7_age_strat_no_etiology", type = "forest"),
  list(stem = "fig_S7_no_etiology_results_three_level", script = "figure_S7_no_etiology_three_level.R",
       sheet = "FigS7_3level_no_etiology", type = "forest"),
  list(stem = "fig_S8_case_control_age_stratified", script = "figure_S7_age_strat_no_etiology.R",
       sheet = "FigS8_age_strat_case_control", type = "forest"),
  list(stem = "fig_S8_no_etiology_effect_mod_by_study", script = "figure_S8_no_etiology_effect_mod.R",
       sheet = "FigS8_effmod_no_etiology", type = "msm",
       args = list(modifier = "Age (months)",
                   panels = c(abcd_msm = "ABCD", efgh_msm = "EFGH", gems_msm = "GEMS",
                              maled_msm = "MAL-ED", vida_msm = "VIDA"))),
  list(stem = "fig_S9_sens_loo_no_etiology", script = "figure_S9_loo_no_etiology.R",
       sheet = "FigS9_LOO_no_etiology", type = "loo",
       args = list(results = "results", labels = "study_labels", p = "p_study_case_only")),
  list(stem = "fig_S10_dysentery_age_specific_cc", script = "figure_S10_S11_dysentery.R",
       sheet = "FigS10", type = "forest"),
  list(stem = "fig_S11_dysentery_age_specific_no_etiology", script = "figure_S10_S11_dysentery.R",
       sheet = "FigS11", type = "forest"),
  list(stem = "fig_S12_serotype_case_control", script = "figure_S12_S13_serotype.R",
       sheet = "FigS12", type = "forest"),
  list(stem = "fig_S13_serotype_no_etiology", script = "figure_S12_S13_serotype.R",
       sheet = "FigS13", type = "forest"),
  list(stem = "fig_S14_case_control_culture", script = "figure_S14_culture_case_control.R",
       sheet = "FigS14", type = "forest"),
  list(stem = "fig_S15_no_etiology_culture_results", script = "figure_S15_culture_no_etiology.R",
       sheet = "FigS15_culture_no_etiology", type = "forest"),
  list(stem = "fig_S15_sens_loo_no_etiology", script = "figure_S14_effect_heterogeneity_site.R",
       sheet = "FigS15_LOO_no_etiology", type = "loo",
       args = list(results = "results", labels = "study_labels", p = "p_study_case_only")),
  list(stem = "fig_S16_other_diarrhea", script = "figure_S16_other_diarrhea.R",
       sheet = "FigS16_other_diarrhea", type = "forest"),
  list(stem = "fig_S16_sens_loo_case_control", script = "figure_S14_effect_heterogeneity_site.R",
       sheet = "FigS16_LOO_case_control", type = "loo",
       args = list(results = "results_cc", labels = "study_labels_cc", p = "p_study_case_control")),
  list(stem = "fig_S17_overlap_diagnostics", script = "figure_S17_overlap_diagnostics.R",
       sheet = "FigS17", type = "hist"),
  list(stem = "fig_S18_control_only_EED_35", script = "figure_S18_S19_S20_EED.R",
       sheet = "FigS18", type = "forest"),
  list(stem = "fig_S19_control_only_EED_30", script = "figure_S18_S19_S20_EED.R",
       sheet = "FigS19", type = "forest"),
  list(stem = "fig_S20_case_only_EED_no_etiology_35", script = "figure_S18_S19_S20_EED.R",
       sheet = "FigS20", type = "forest")
)

stopifnot(!anyDuplicated(vapply(figures, `[[`, "", "sheet")),
          all(nchar(vapply(figures, `[[`, "", "sheet")) <= 31))

# ---------------------------------------------------------------------------
# Run a figure script, recording the variables present at each ggsave()
# Returns list(snapshots = <list named by figure stem, each a list of the
# variables at that ggsave()>, error = <message, or NULL>). If the script
# fails partway, figures it saved before the error are still returned.
# ---------------------------------------------------------------------------

run_figure_script <- function(script) {
  env <- new.env(parent = globalenv())
  snapshots <- list()
  env$ggsave <- function(filename, ...) {
    stem <- tools::file_path_sans_ext(basename(filename))
    # same figure saved as .png and .pdf: keep the first
    if (is.null(snapshots[[stem]])) {
      snapshots[[stem]] <<- as.list(parent.frame(), all.names = TRUE)
    }
    invisible(filename)
  }
  error <- tryCatch({
    sys.source(file.path(script_dir, script), envir = env)
    NULL
  }, error = function(e) conditionMessage(e))
  list(snapshots = snapshots, error = error)
}

# ---------------------------------------------------------------------------
# Labels
# ---------------------------------------------------------------------------

# antibiotic group names in results -> labels used in the figures
relabel_abx <- function(x) {
  x <- gsub("_", " ", sub("^msm_", "", as.character(x)))
  map <- c("WHO approved abx"            = "Guideline recommended antibiotics",
           "WHO recommended antibiotics" = "Guideline recommended antibiotics",
           "Maybe effective abx"         = "Possibly effective antibiotics",
           "Maybe effective antibiotics" = "Possibly effective antibiotics",
           "No Ineffective abx"          = "No or ineffective antibiotics",
           "Ineffective or no abx"       = "No or ineffective antibiotics",
           "No azithromycin"             = "Placebo",
           "1"                           = "Guideline recommended antibiotics",
           "0"                           = "No guideline recommended antibiotics")
  ifelse(x %in% names(map), map[x], x)
}

# result columns -> worksheet headers (in this order, when present)
FOREST_COLUMNS <- c(
  study_label = "Panel",
  group       = "Group",
  age         = "Age group",
  month_num   = "Month",
  subgroup    = "Subgroup",
  abx         = "Antibiotic group",
  pt_est      = "Estimate",
  se          = "SE",
  lower_ci    = "Lower 95% CI",
  upper_ci    = "Upper 95% CI"
)

tidy_forest <- function(df) {
  df <- as.data.frame(df)
  keep <- intersect(names(FOREST_COLUMNS), names(df))
  df <- df[, keep, drop = FALSE]
  df[] <- lapply(df, function(col) {
    if (is.factor(col)) col <- as.character(col)
    if (is.matrix(col)) col <- as.numeric(col)
    if (is.numeric(col)) col <- unname(col)
    col
  })
  names(df) <- FOREST_COLUMNS[keep]
  rownames(df) <- NULL
  df
}

# ---------------------------------------------------------------------------
# Extractors: (snapshot, args) -> data frame for the sheet
# ---------------------------------------------------------------------------

# Forest plots (and Fig 4): the data frame the script plotted
extract_forest <- function(snap, obj = "plot_data") {
  df <- snap[[obj]]
  if (is.null(df)) stop("No '", obj, "' when the figure was saved")
  tidy_forest(df)
}

# Leave-one-out forest plots: plot_data is built inside plot_loo_results(),
# so rebuild it with the script's own extract_loo_results()
extract_loo <- function(snap, results, labels, p) {
  res <- snap[[results]]
  lab <- snap[[labels]]
  df <- do.call(rbind, Map(snap$extract_loo_results, res, lab))
  df$subgroup <- relabel_abx(df$subgroup)
  out <- tidy_forest(df)
  out[["Study heterogeneity p-value (joint Wald)"]] <-
    ifelse(out$Panel == "Full IPD", as.numeric(snap[[p]]), NA_real_)
  out
}

# Effect modification: linear MSM est = intercept + slope * modifier
extract_msm <- function(snap, modifier, panels) {
  rows <- list()
  for (obj in names(panels)) {
    msm_list <- snap[[obj]]
    if (is.null(msm_list)) stop("No '", obj, "' when the figure was saved")
    for (msm_name in names(msm_list)) {
      msm <- msm_list[[msm_name]]
      if (!is.list(msm) || is.null(msm$coefficients)) next   # not a fitted MSM
      b <- as.numeric(msm$coefficients)
      V <- as.matrix(msm$cov)
      if (length(b) != 2) {
        stop(obj, "$", msm_name, " has ", length(b),
             " coefficients; expected intercept + slope")
      }
      se <- sqrt(diag(V))
      rows[[length(rows) + 1]] <- data.frame(
        Panel                         = panels[[obj]],
        `Antibiotic group`            = relabel_abx(msm_name),
        Modifier                      = modifier,
        Intercept                     = b[1],
        `Intercept SE`                = se[1],
        `Intercept lower 95% CI`      = b[1] - 1.96 * se[1],
        `Intercept upper 95% CI`      = b[1] + 1.96 * se[1],
        Slope                         = b[2],
        `Slope SE`                    = se[2],
        `Slope lower 95% CI`          = b[2] - 1.96 * se[2],
        `Slope upper 95% CI`          = b[2] + 1.96 * se[2],
        `Cov(intercept, slope)`       = V[1, 2],
        `Effect modification p-value (Wald, slope = 0)` =
          2 * pnorm(-abs(b[2] / se[2])),
        check.names = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

# Overlap diagnostics: bin edges and counts of each histogram panel
extract_hist <- function(snap) {
  panels <- list(
    list(plot = snap$plots$p2,    panel = "A", title = "Attribution propensity: case-only analysis"),
    list(plot = snap$plots_cc$p2, panel = "B", title = "Case-control propensity: case-control analysis"),
    list(plot = snap$plots$p1,    panel = "C", title = "Antibiotic propensity: case-only analysis"),
    list(plot = snap$plots_cc$p1, panel = "D", title = "Antibiotic propensity: case-control analysis"),
    list(plot = snap$plots$p3,    panel = "E", title = "Outcome observation propensity: case-only analysis"),
    list(plot = snap$plots_cc$p3, panel = "F", title = "Outcome observation propensity: case-control analysis")
  )
  do.call(rbind, lapply(panels, function(pn) {
    built <- ggplot_build(pn$plot)
    layer <- Filter(function(d) all(c("count", "xmin", "xmax") %in% names(d)), built$data)
    if (!length(layer)) stop("No histogram layer in panel ", pn$panel)
    bins <- layer[[1]]
    # group index -> fill label (fill is the only discrete aesthetic)
    g <- pn$plot$data$group
    lv <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g)))
    data.frame(
      Panel              = pn$panel,
      `Panel title`      = pn$title,
      Group              = lv[bins$group],
      `Bin lower edge`   = bins$xmin,
      `Bin upper edge`   = bins$xmax,
      Count              = bins$count,
      check.names = FALSE
    )
  }))
}

extractors <- list(forest = extract_forest, loo = extract_loo,
                   msm = extract_msm, hist = extract_hist)

SHEET_NOTES <- list(
  forest = OUTCOME_NOTE,
  loo    = paste(OUTCOME_NOTE, "Study heterogeneity p-value is shown on the Full IPD rows."),
  msm    = paste("Effect (HAZ difference) = Intercept + Slope x Modifier, from a linear",
                 "marginal structural model. Curve 95% CI at modifier value m:",
                 "estimate +/- 1.96 x sqrt(Var(Intercept) + m^2 Var(Slope) + 2m Cov(intercept, slope)).",
                 "Intercept is the effect at modifier = 0."),
  hist   = "Histogram of predicted probabilities: bin edges and number of children per bin, as plotted."
)

# ---------------------------------------------------------------------------
# Run every script once, then build each sheet
# ---------------------------------------------------------------------------

pdf(NULL)   # scripts that build grobs need a graphics device; draw nowhere

scripts <- unique(vapply(figures, `[[`, "", "script"))
runs <- list()
for (script in scripts) {
  message("Running ", script)
  runs[[script]] <- run_figure_script(script)
}

sheets <- list()
readme <- data.frame()
for (fig in figures) {
  run <- runs[[fig$script]]
  snap <- run$snapshots[[fig$stem]]
  status <- "OK"
  if (is.null(snap)) {
    status <- if (!is.null(run$error)) {
      paste("Script failed before saving this figure:", run$error)
    } else {
      "Script did not save this figure"
    }
  } else {
    df <- tryCatch(do.call(extractors[[fig$type]], c(list(snap), fig$args)),
                   error = function(e) {
                     status <<- paste("Extraction failed:", conditionMessage(e))
                     NULL
                   })
    if (!is.null(df)) sheets[[fig$sheet]] <- list(data = df, fig = fig)
  }
  readme <- rbind(readme, data.frame(
    Sheet = fig$sheet,
    `Figure file` = fig$stem,
    `Figure script` = file.path("code/create_figures", fig$script),
    Contents = switch(fig$type,
                      forest = "Point estimates and 95% CIs",
                      loo    = "Point estimates and 95% CIs (leave-one-study-out)",
                      msm    = "MSM intercept and slope with SEs, 95% CIs and covariance",
                      hist   = "Histogram bin counts"),
    Status = status,
    check.names = FALSE
  ))
}

invisible(dev.off())

# ---------------------------------------------------------------------------
# Write workbook
# ---------------------------------------------------------------------------

wb <- createWorkbook()
bold <- createStyle(textDecoration = "bold")
header <- createStyle(textDecoration = "bold", border = "bottom", wrapText = TRUE)

addWorksheet(wb, "README")
writeData(wb, "README", "Supplementary Data: numerical values underlying each figure", startRow = 1)
addStyle(wb, "README", bold, rows = 1, cols = 1)
writeData(wb, "README", paste("Generated", format(Sys.Date()), "by code/create_figures/supplementary_data.R.",
                              "Values are stored at full precision; figure labels round to 2 decimals."),
          startRow = 2)
writeData(wb, "README", readme, startRow = 4, headerStyle = header)
setColWidths(wb, "README", cols = 1:5, widths = c(30, 45, 55, 55, 40))

for (sheet in names(sheets)) {
  s <- sheets[[sheet]]
  addWorksheet(wb, sheet)
  writeData(wb, sheet, paste0("Figure file: ", s$fig$stem), startRow = 1)
  addStyle(wb, sheet, bold, rows = 1, cols = 1)
  writeData(wb, sheet, SHEET_NOTES[[s$fig$type]], startRow = 2)
  writeData(wb, sheet, s$data, startRow = 4, headerStyle = header)
  setColWidths(wb, sheet, cols = seq_len(ncol(s$data)), widths = 18)
  freezePane(wb, sheet, firstActiveRow = 5)
}

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
saveWorkbook(wb, out_file, overwrite = TRUE)

message("\nWrote ", out_file, " (", length(sheets), " of ", length(figures), " figures)")
failed <- readme[readme$Status != "OK", c("Sheet", "Status")]
if (nrow(failed)) {
  message("Not exported:")
  print(failed, row.names = FALSE)
}
