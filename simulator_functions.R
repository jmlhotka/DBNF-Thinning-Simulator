# =============================================================================
# simulator_functions.R
# Functions behind the DBNF thinning simulator Shiny app.
#
# Collected from the project scripts, function definitions only (the "Run"
# sections are left out so nothing executes when this file is sourced):
#   01_stand_summary.R   tree list prep and per-acre summaries
#   02_stand_graphics.R  stand graphics
#   03_thinning.R        DBH-threshold and crown-class thinning
#   04_cf_volume.R       CF-per-tree models (now wrapped in fit_cf_models())
#   05_projection.R      5-year growth model and 20-year projection
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

ba_factor <- 0.005454154   # ft^2 per in^2 of DBH

# =============================================================================
# 01_stand_summary.R
# =============================================================================

prep_stand <- function(stand, dbh_width = 2, cc_order = c("D", "C", "I", "O")) {

  cc_levels <- c(intersect(cc_order, unique(stand$CC)),
                 setdiff(sort(unique(stand$CC)), cc_order))

  stand %>%
    transmute(
      Plot,
      Species   = droplevels(as.factor(Species)),
      spp.group,
      DBH       = DBH.in,
      # Class midpoints: with 2-in classes, 7-8 in -> 8, 9-10 in -> 10, ...
      DBHclass  = dbh_width * floor((DBH.in + dbh_width / 2) / dbh_width),
      CC        = factor(CC, levels = cc_levels),
      TPA,
      BA        = BA.ac,
      CF        = CF.ac,
      MerchCF   = Merch.CF.ac,
      BF        = BF.ac
    )
}

summary_vars <- c("TPA", "BA", "CF", "MerchCF", "BF")

# Percent of total; returns 0s (not NaN) when the total is 0
pct_of_total <- function(x) {
  tot <- sum(x)
  if (tot > 0) {
    100 * x / tot
  } else {
    rep(0, length(x))
  }
}

summarize_by <- function(trees, group_vars = character(0)) {
  trees %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(across(all_of(summary_vars), sum), .groups = "drop") %>%
    mutate(
      QMD = sqrt((BA / TPA) / 0.005454154),
      across(all_of(summary_vars), pct_of_total, .names = "pct_{.col}")
    )
}

stand_table <- function(trees, value = "TPA", rows = "Species",
                        cols = "DBHclass") {

  tbl <- trees %>%
    group_by(across(all_of(c(rows, cols)))) %>%
    summarise(val = sum(.data[[value]]), .groups = "drop") %>%
    arrange(.data[[cols]]) %>%
    pivot_wider(names_from = all_of(cols), values_from = val,
                values_fill = 0) %>%
    mutate(across(all_of(rows), as.character)) %>%
    arrange(.data[[rows]])

  tbl <- tbl %>% mutate(Total = rowSums(across(-all_of(rows))))

  total_row <- tbl %>%
    summarise(across(-all_of(rows), sum)) %>%
    mutate(!!rows := "Total")

  bind_rows(tbl, total_row)
}

round_tbl <- function(df, digits = 1) {
  mutate(df, across(where(is.numeric), ~ round(.x, digits)))
}

# =============================================================================
# 02_stand_graphics.R
# =============================================================================

var_labels <- c(
  TPA     = "Density (trees/ac)",
  BA      = "Basal area (ft²/ac)",
  CF      = "Cubic foot volume (ft³/ac)",
  MerchCF = "Merchantable volume (ft³/ac)",
  BF      = "Board-foot volume (bd ft/ac)"
)

cc_labels <- c(D = "Dominant", C = "Codominant",
               I = "Intermediate", O = "Overtopped")

cc_cols <- c(D = "#0f4a96", C = "#2370cd", I = "#519ced", O = "#84b9f3")

series_cols <- c("#257de0", "#f47230", "#00b894", "#f2a600",
                 "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
other_col   <- "#9c9c9c"

make_species_colors <- function(trees, by = "BA") {
  spp <- trees %>%
    group_by(Species) %>%
    summarise(v = sum(.data[[by]]), .groups = "drop") %>%
    arrange(desc(v)) %>%
    pull(Species) %>%
    as.character()

  if (length(spp) > length(series_cols)) {
    spp <- spp[seq_len(length(series_cols) - 1)]
  }
  c(setNames(series_cols[seq_along(spp)], spp), Other = other_col)
}

add_scenario <- function(trees, label = "Pre-thin") {
  if (!"Scenario" %in% names(trees)) trees$Scenario <- label
  if (!is.factor(trees$Scenario)) {
    trees$Scenario <- factor(trees$Scenario, levels = unique(trees$Scenario))
  }
  trees
}

apply_species_colors <- function(trees, spp_cols) {
  trees %>%
    mutate(
      Species = as.character(Species),
      Species = if_else(Species %in% names(spp_cols), Species, "Other"),
      Species = factor(Species, levels = names(spp_cols))
    )
}

facet_scenarios <- function(d, ...) {
  if (nlevels(droplevels(d$Scenario)) > 1) facet_wrap(~ Scenario, ...) else NULL
}

num_fmt <- function(value) {
  if (value %in% c("TPA", "BA")) label_number(accuracy = 0.1, big.mark = ",")
  else label_number(accuracy = 1, big.mark = ",")
}

species_axis_levels <- function(d) {
  first <- d %>%
    filter(Scenario == levels(Scenario)[1]) %>%
    group_by(Species) %>%
    summarise(v = sum(val), .groups = "drop") %>%
    arrange(v) %>%
    pull(Species) %>%
    as.character()
  all_spp <- unique(as.character(d$Species))
  c(setdiff(all_spp, first), first)
}

theme_stand <- function(base_size = 12, horizontal = FALSE) {
  grid_line <- element_line(color = "grey90", linewidth = 0.3)
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = if (horizontal) grid_line else element_blank(),
      panel.grid.major.y = if (horizontal) element_blank() else grid_line,
      axis.text          = element_text(color = "grey35"),
      axis.title         = element_text(color = "grey25"),
      strip.text         = element_text(face = "bold", hjust = 0),
      plot.title         = element_text(face = "bold"),
      plot.title.position = "plot",
      legend.title       = element_text(color = "grey25")
    )
}

plot_diam_dist <- function(trees, spp_cols, value = "TPA", dbh_width = 2,
                           title = NULL) {
  d <- trees %>%
    add_scenario() %>%
    apply_species_colors(spp_cols) %>%
    group_by(Scenario, DBHclass, Species) %>%
    summarise(val = sum(.data[[value]]), .groups = "drop")

  brks <- seq(min(d$DBHclass), max(d$DBHclass), by = dbh_width)
  if (is.null(title)) title <- paste(var_labels[[value]], "by DBH class")

  ggplot(d, aes(x = DBHclass, y = val, fill = Species)) +
    geom_col(width = dbh_width * 0.85, color = "white", linewidth = 0.3) +
    scale_fill_manual(values = spp_cols) +
    scale_x_continuous(breaks = brks) +
    scale_y_continuous(labels = num_fmt(value),
                       expand = expansion(mult = c(0, 0.05))) +
    facet_scenarios(d, ncol = 1) +
    labs(x = "DBH class (in)", y = var_labels[[value]], fill = "Species",
         title = title) +
    theme_stand()
}

plot_species_comp <- function(trees, spp_cols, value = "BA", title = NULL) {
  d <- trees %>%
    add_scenario() %>%
    apply_species_colors(spp_cols) %>%
    group_by(Scenario, Species) %>%
    summarise(val = sum(.data[[value]]), .groups = "drop") %>%
    group_by(Scenario) %>%
    mutate(pct = 100 * val / sum(val)) %>%
    ungroup()

  d <- d %>%
    mutate(SppAxis = factor(as.character(Species),
                            levels = species_axis_levels(d)),
           lab = paste0(num_fmt(value)(val), "  (", round(pct), "%)"))

  if (is.null(title)) title <- paste("Species composition:", var_labels[[value]])

  ggplot(d, aes(x = val, y = SppAxis, fill = Species)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = lab), hjust = -0.1, size = 3.5, color = "grey25") +
    scale_fill_manual(values = spp_cols, guide = "none") +
    scale_x_continuous(labels = num_fmt(value),
                       expand = expansion(mult = c(0, 0.25))) +
    facet_scenarios(d, nrow = 1) +
    labs(x = var_labels[[value]], y = NULL, title = title) +
    theme_stand(horizontal = TRUE)
}

plot_cc_species <- function(trees, spp_cols, value = "BA", as_percent = FALSE,
                            title = NULL) {
  d <- trees %>%
    add_scenario() %>%
    apply_species_colors(spp_cols) %>%
    group_by(Scenario, Species, CC) %>%
    summarise(val = sum(.data[[value]]), .groups = "drop")

  d <- d %>%
    mutate(SppAxis = factor(as.character(Species),
                            levels = species_axis_levels(d)))

  extra_cc <- setdiff(levels(d$CC), names(cc_cols))
  fill_cols <- c(cc_cols, setNames(rep(other_col, length(extra_cc)), extra_cc))
  fill_labs <- c(cc_labels, setNames(extra_cc, extra_cc))

  if (is.null(title)) title <- paste("Crown class by species:", var_labels[[value]])

  stack <- if (as_percent) position_fill(reverse = TRUE)
  else position_stack(reverse = TRUE)
  x_lab <- if (as_percent) paste("Share of species", tolower(var_labels[[value]]))
  else var_labels[[value]]
  x_fmt <- if (as_percent) label_percent() else num_fmt(value)

  ggplot(d, aes(x = val, y = SppAxis, fill = CC)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3, position = stack) +
    scale_fill_manual(values = fill_cols, labels = function(b) fill_labs[b]) +
    scale_x_continuous(labels = x_fmt, expand = expansion(mult = c(0, 0.05))) +
    facet_scenarios(d, nrow = 1) +
    labs(x = x_lab, y = NULL, fill = "Crown class", title = title) +
    theme_stand(horizontal = TRUE)
}

plot_volume_dbh <- function(trees, spp_cols, value = "BF", dbh_width = 2,
                            title = NULL) {
  plot_diam_dist(trees, spp_cols, value = value, dbh_width = dbh_width,
                 title = title)
}

# =============================================================================
# 03_thinning.R
# =============================================================================

per_acre_cols <- c("TPA", "BA", "CF", "MerchCF", "BF")

split_trees <- function(trees, keep_frac) {
  scale_rows <- function(f) {
    trees %>%
      mutate(.f = f) %>%
      filter(.f > 0) %>%
      mutate(across(all_of(per_acre_cols), ~ .x * .f)) %>%
      select(-.f)
  }
  list(residual = scale_rows(keep_frac),
       removed  = scale_rows(1 - keep_frac))
}

thin_stand <- function(trees, dbh_above = NULL, cc_remove = NULL,
                       inclusive = FALSE) {

  keep <- rep(1, nrow(trees))

  if (!is.null(dbh_above)) {
    cut <- if (inclusive) trees$DBH >= dbh_above else trees$DBH > dbh_above
    keep[cut] <- 0
  }

  if (!is.null(cc_remove)) {
    if (any(cc_remove < 0 | cc_remove > 1)) {
      stop("cc_remove proportions must be between 0 and 1")
    }
    unknown <- setdiff(names(cc_remove), as.character(unique(trees$CC)))
    if (length(unknown) > 0) {
      warning("No trees in crown class(es): ", paste(unknown, collapse = ", "))
    }
    p <- unname(cc_remove[as.character(trees$CC)])
    p[is.na(p)] <- 0
    keep <- keep * (1 - p)
  }

  split_trees(trees, keep)
}

thin_summary_table <- function(trees, thin) {
  stand_row <- function(x, label) {
    summarize_by(x) %>%
      select(TPA, BA, QMD, CF, MerchCF, BF) %>%
      mutate(Stand = label)
  }

  bind_rows(stand_row(trees,         "Pre-thin"),
            stand_row(thin$removed,  "Removed"),
            stand_row(thin$residual, "Residual")) %>%
    pivot_longer(-Stand, names_to = "Metric") %>%
    pivot_wider(names_from = Stand, values_from = value) %>%
    mutate(
      pct_removed = if_else(Metric == "QMD", NA_real_,
                            100 * Removed / `Pre-thin`)
    )
}

thin_by_group <- function(trees, thin, group = "Species", value = "BA") {
  grp_sum <- function(x, label) {
    x %>%
      group_by(across(all_of(group))) %>%
      summarise(v = sum(.data[[value]]), .groups = "drop") %>%
      mutate(Stand = label)
  }

  tbl <- bind_rows(grp_sum(trees,         "Pre-thin"),
                   grp_sum(thin$removed,  "Removed"),
                   grp_sum(thin$residual, "Residual")) %>%
    pivot_wider(names_from = Stand, values_from = v, values_fill = 0)

  for (col in c("Removed", "Residual")) {
    if (!col %in% names(tbl)) tbl[[col]] <- 0
  }

  tbl <- tbl %>%
    select(all_of(group), `Pre-thin`, Removed, Residual) %>%
    arrange(.data[[group]]) %>%
    mutate(across(all_of(group), as.character))

  total_row <- tbl %>%
    summarise(across(c(`Pre-thin`, Removed, Residual), sum)) %>%
    mutate(!!group := "Total")

  bind_rows(tbl, total_row) %>%
    mutate(pct_removed = if_else(`Pre-thin` > 0,
                                 100 * Removed / `Pre-thin`, NA_real_))
}

plot_thin_summary <- function(trees, thin,
                              title = "Stand before and after thinning") {

  metric_labels <- c(
    TPA     = "Trees per acre",
    BA      = "Basal area (ft²/ac)",
    QMD     = "QMD (in)",
    CF      = "Total volume (ft³/ac)",
    MerchCF = "Merch. volume (ft³/ac)",
    BF      = "Sawtimber volume (bd ft/ac)"
  )
  stand_cols <- c("Pre-thin" = "#6b6b6b", "Residual" = "#257de0",
                  "Removed"  = "#f47230")
  volume_metrics <- c("CF", "MerchCF", "BF")

  d <- thin_summary_table(trees, thin) %>%
    select(-pct_removed) %>%
    pivot_longer(c(`Pre-thin`, Removed, Residual),
                 names_to = "Stand", values_to = "value") %>%
    mutate(
      value  = if_else(is.finite(value), value, NA_real_),
      lab    = if_else(Metric %in% volume_metrics,
                       label_comma(accuracy = 1)(value),
                       label_number(accuracy = 0.1)(value)),
      Stand  = factor(Stand, levels = c("Pre-thin", "Residual", "Removed")),
      Metric = factor(metric_labels[Metric], levels = metric_labels)
    )

  ggplot(d, aes(x = Stand, y = value, fill = Stand)) +
    geom_col(width = 0.7, na.rm = TRUE) +
    geom_text(aes(label = lab), vjust = -0.4, size = 3.3,
              color = "grey25", na.rm = TRUE) +
    facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = stand_cols, guide = "none") +
    scale_y_continuous(labels = label_number(big.mark = ","),
                       expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      axis.text          = element_text(color = "grey35"),
      strip.text         = element_text(face = "bold", hjust = 0),
      plot.title         = element_text(face = "bold"),
      plot.title.position = "plot"
    )
}

# =============================================================================
# 04_cf_volume.R
# =============================================================================

is_log_model <- function(model) {
  grepl("^log\\(", deparse(formula(model)[[2]]))
}

predict_cf <- function(model, newdata) {
  p <- predict(model, newdata = newdata)
  if (is_log_model(model)) exp(p) * exp(sigma(model)^2 / 2) else p
}

# The two models 05_projection.R can use (m_pow_grp and m_pow_grps in 04),
# fit from the pre-thin tree list. CF per tree = FS CF.ac / unrounded TPA.
fit_cf_models <- function(trees) {
  cf_trees <- trees %>%
    mutate(TPA_exact = BA / (ba_factor * DBH^2),
           cf_tree   = CF / TPA_exact)
  list(
    m_pow_grp  = lm(log(cf_tree) ~ log(DBH) + spp.group, data = cf_trees),
    m_pow_grps = lm(log(cf_tree) ~ log(DBH) * spp.group, data = cf_trees)
  )
}

# =============================================================================
# 05_projection.R
# =============================================================================

dg_parms <- data.frame(
  spp.group = c("wo", "so", "bo", "co", "hi", "rm", "intolerant", "tolerant"),
  b0 = c(0.619868751, 0.063092364, 0.774190413, 0.661596433, 0.546129091,
         1.363038385, 1.790992036, 1.177605383),
  b1 = c(0.158416960, 0.263706436, 0.136875482, 0.114221668, 0.125467189,
         0.083318766, 0, 0.062487221),
  b2 = c(-0.031521088, -0.027660501, -0.027192012, -0.025602130, -0.010194589,
         -0.021061952, -0.033337514, 0),
  b3 = c(-0.004174514, -0.001542030, -0.000771366, 0.001903159, -0.002700334,
         -0.00515907, -0.005681563, -0.009459726),
  b4 = c(0.005002281, 0.006438264, 0, 0, 0, 0, 0, 0),
  sigma = c(0.2017754, 0.1801197, 0.1978674, 0.1795661, 0.04587641,
            0.07255596, 0.2354534, 0.177481),
  surv.b0 = c(3.881838321, 1.402440227, 2.626295791, 44.52937837, 35.83948467,
              29.8121833, 2.788637677,  1.215733889),
  surv.b1 = c(0.327121658, 0.213535620, 0.112304633, 0, 0.52489164,
              -0.3104685, 0.132795169, 0.112313184),
  surv.b2 = c(-0.006103181, -0.003559828, -0.001660187, -0.01857781, -0.02768867,
              0, -0.002478351, -0.001789789),
  surv.b3 = c(-0.276116736, -0.176894498, -0.217483885, -1.86932972, -1.66818639,
              -1.0239858, -0.110087744, -0.031541088)
)

add_competition <- function(df) {
  df %>%
    mutate(
      BA.ha = TPH.tree * 0.00007854 * DBH.cm^2,
      TPA   = TPH.tree / 2.471,
      D     = (DBH.cm / 2.54)   * TPA,
      D2    = (DBH.cm / 2.54)^2 * TPA
    ) %>%
    group_by(Study, Plot) %>%
    mutate(
      Stocking = (-0.00507 * sum(TPA)) + (0.01698 * sum(D)) + (0.00317 * sum(D2)),
      BAL      = sapply(DBH.cm, function(d) sum(BA.ha[DBH.cm > d]))
    ) %>%
    ungroup() %>%
    select(-BA.ha, -TPA, -D, -D2) %>%
    as.data.frame()
}

project <- function(data, survival_mode = "model", annual_mort = 0.01,
                    period_yrs = 5) {
  dimensions <- data.frame(data)
  dimensions$this_order <- 1:length(dimensions$spp.group)
  dimensions <- merge(y = dimensions, x = dg_parms, all.y = TRUE, all.x = FALSE)
  dimensions <- dimensions[order(dimensions$this_order, decreasing = FALSE), ]

  dimensions$baskerville.cf <- with(dimensions,
    ifelse(wt.model == 0, exp(sigma**2 / 2), exp((DBH.cm * sigma**2) / 2)))

  dimensions$dbh.growth <- with(dimensions,
    (baskerville.cf * exp(b0 + b1*log.DBH.cm + b2*BAL + b3*Stocking + b4*SI.QUVE)) - 1)

  dimensions$dbh.growth <- pmax(dimensions$dbh.growth, 0)

  dimensions$survival <- switch(survival_mode,
    model = with(dimensions,
                 1 / (1 + exp(-surv.b0 - surv.b1*DBH.cm - surv.b2*sq.DBH.cm - surv.b3*BAL))),
    background = (1 - annual_mort)^period_yrs,
    none = 1,
    stop("survival_mode must be 'model', 'background' or 'none'"))

  output <- with(dimensions, data.frame(
    Study = Study, Plot = Plot, Tree = Tree, Status = 1,
    spp.group = spp.group, species = species,
    DBH.cm = DBH.cm + dbh.growth,
    TPH.tree = TPH.tree * survival,
    SI.QUVE = SI.QUVE, wt.model = wt.model))
  output$log.DBH.cm <- log(output$DBH.cm)
  output$sq.DBH.cm  <- output$DBH.cm^2

  output <- add_competition(output)
  output[order(output$Study, output$Plot, -output$DBH.cm), ]
}

prep_for_model <- function(tree_list, n_plots, SI, weighted_groups,
                           study = "DBNF") {

  missing_grp <- setdiff(unique(tree_list$spp.group), dg_parms$spp.group)
  if (length(missing_grp) > 0) {
    stop("spp.group not in the model parameters: ",
         paste(missing_grp, collapse = ", "))
  }

  tree_list %>%
    mutate(
      Study      = study,
      Tree       = row_number(),
      Status     = 1,
      species    = as.character(Species),
      spp.group  = as.character(spp.group),
      wt.model   = as.integer(spp.group %in% weighted_groups),
      TPA_exact  = BA / (ba_factor * DBH^2),
      cf_tree0   = CF / TPA_exact,
      DBH0       = DBH,
      DBH.cm     = DBH * 2.54,
      TPH.tree   = TPA_exact * n_plots * 2.471,
      log.DBH.cm = log(DBH.cm),
      sq.DBH.cm  = DBH.cm^2,
      SI.QUVE    = SI
    ) %>%
    add_competition()
}

model_cols <- c("Study", "Plot", "Tree", "Status", "spp.group", "species",
                "DBH.cm", "TPH.tree", "BAL", "log.DBH.cm", "sq.DBH.cm",
                "Stocking", "SI.QUVE", "wt.model")

to_stand_units <- function(proj, cal, n_plots, cf_model) {
  proj %>%
    left_join(cal, by = "Tree") %>%
    mutate(
      DBH = DBH.cm / 2.54,
      TPA = TPH.tree / 2.471 / n_plots,
      BA  = ba_factor * DBH^2 * TPA,
      cf_tree = cf_tree0 *
        predict_cf(cf_model, data.frame(DBH = DBH,  spp.group = spp.group)) /
        predict_cf(cf_model, data.frame(DBH = DBH0, spp.group = spp.group)),
      CF  = cf_tree * TPA
    )
}

run_projection <- function(tree_list, scenario, n_periods, period_yrs,
                           n_plots, SI, weighted_groups, cf_model,
                           survival_mode = "background", annual_mort = 0.01) {

  d0  <- prep_for_model(tree_list, n_plots, SI, weighted_groups)
  cal <- d0 %>% select(Tree, cf_tree0, DBH0)

  d     <- d0[, model_cols]
  snaps <- list(d %>% mutate(Year = 0))
  for (k in seq_len(n_periods)) {
    d <- project(d, survival_mode, annual_mort, period_yrs)
    snaps[[k + 1]] <- d %>% mutate(Year = k * period_yrs)
  }

  bind_rows(snaps) %>%
    to_stand_units(cal, n_plots, cf_model) %>%
    mutate(Scenario = scenario)
}

stand_by_year <- function(proj) {
  proj %>%
    group_by(Scenario, Year) %>%
    summarise(TPA = sum(TPA), BA = sum(BA), CF = sum(CF), .groups = "drop") %>%
    mutate(QMD = sqrt((BA / TPA) / ba_factor)) %>%
    select(Scenario, Year, TPA, BA, QMD, CF)
}

compare_final <- function(unthinned, thinned, year = 20) {
  pick <- function(p, yr, key) {
    stand_by_year(p) %>%
      filter(Year == yr) %>%
      select(TPA, BA, QMD, CF) %>%
      mutate(Stand = key)
  }

  bind_rows(pick(unthinned, 0,    "pre"),
            pick(unthinned, year, "unthin_end"),
            pick(thinned,   0,    "post"),
            pick(thinned,   year, "thin_end")) %>%
    pivot_longer(-Stand, names_to = "Metric") %>%
    pivot_wider(names_from = Stand, values_from = value) %>%
    mutate(unthin_chg = unthin_end - pre,
           thin_chg   = thin_end - post) %>%
    select(Metric, pre, unthin_end, unthin_chg, post, thin_end, thin_chg) %>%
    setNames(c("Metric", "Pre-thin",
               paste("Unthinned, year", year), "Unthinned change",
               "Post-thin",
               paste("Thinned, year", year), "Thinned change"))
}

growth_check <- function(proj, period_yrs = 5) {
  y0 <- proj %>% filter(Year == 0) %>%
    select(Tree, spp.group, DBH_0 = DBH, TPA_0 = TPA)
  y1 <- proj %>% filter(Year == period_yrs) %>%
    select(Tree, DBH_1 = DBH, TPA_1 = TPA)

  inner_join(y0, y1, by = "Tree") %>%
    group_by(spp.group) %>%
    summarise(
      n_records      = n(),
      mean_DBH       = mean(DBH_0),
      dbh_in_per_yr  = mean((DBH_1 - DBH_0) / period_yrs),
      survival_5yr   = sum(TPA_1) / sum(TPA_0),
      .groups = "drop"
    )
}

mortality_note <- function(survival_mode, annual_mort) {
  mort <- switch(survival_mode,
                 background = paste0(annual_mort * 100, "% annual background mortality"),
                 none       = "no mortality",
                 model      = "modeled mortality")
  paste0("5-year diameter growth model; ", mort, "; no ingrowth.")
}

plot_projection <- function(unthinned, thinned, year = 20,
                            title = paste0("Stand now and in ", year,
                                           " years: unthinned vs thinned"),
                            caption = NULL) {
  metric_labels <- c(TPA = "Trees per acre",
                     BA  = "Basal area (ft²/ac)",
                     QMD = "QMD (in)",
                     CF  = "Total volume (ft³/ac)")

  lv <- c("Unthinned\nyear 0", paste0("Unthinned\nyear ", year),
          "Thinned\nyear 0",   paste0("Thinned\nyear ", year))
  bar_cols <- setNames(c("#b5b5b5", "#6b6b6b", "#84b9f3", "#1b64be"), lv)

  d <- bind_rows(
    stand_by_year(unthinned) %>% filter(Year %in% c(0, year)),
    stand_by_year(thinned)   %>% filter(Year %in% c(0, year))
  ) %>%
    pivot_longer(c(TPA, BA, QMD, CF), names_to = "Metric") %>%
    mutate(
      Stand  = factor(paste0(Scenario, "\nyear ", Year), levels = lv),
      lab    = if_else(Metric == "CF", label_comma(accuracy = 1)(value),
                       label_number(accuracy = 0.1)(value)),
      Metric = factor(metric_labels[Metric], levels = metric_labels)
    )

  ggplot(d, aes(x = Stand, y = value, fill = Stand)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = lab), vjust = -0.4, size = 3.2, color = "grey25") +
    facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = bar_cols, guide = "none") +
    scale_y_continuous(labels = label_number(big.mark = ","),
                       expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = NULL, title = title, caption = caption) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      axis.text          = element_text(color = "grey35"),
      strip.text         = element_text(face = "bold", hjust = 0),
      plot.title         = element_text(face = "bold"),
      plot.title.position = "plot",
      plot.caption       = element_text(color = "grey45")
    )
}

# =============================================================================
# New for the app
# =============================================================================

# Projected tree list -> the columns the 02 graphics expect
proj_to_trees <- function(proj, year, dbh_width = 2) {
  proj %>%
    filter(Year == year) %>%
    mutate(Species  = factor(species),
           DBHclass = dbh_width * floor((DBH + dbh_width / 2) / dbh_width))
}

# Trend over the 5-year steps: thinned vs unthinned, one panel per metric
plot_trend <- function(unthinned, thinned, caption = NULL) {
  metric_labels <- c(TPA = "Trees per acre",
                     BA  = "Basal area (ft²/ac)",
                     QMD = "QMD (in)",
                     CF  = "Total volume (ft³/ac)")
  d <- bind_rows(stand_by_year(unthinned), stand_by_year(thinned)) %>%
    pivot_longer(c(TPA, BA, QMD, CF), names_to = "Metric") %>%
    mutate(Metric   = factor(metric_labels[Metric], levels = metric_labels),
           Scenario = factor(Scenario, levels = c("Unthinned", "Thinned")))

  ggplot(d, aes(Year, value, color = Scenario)) +
    geom_line(linewidth = 1) +
    geom_point(size = 2) +
    facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
    scale_color_manual(values = c(Unthinned = "#6b6b6b", Thinned = "#1b64be")) +
    scale_x_continuous(breaks = unique(d$Year)) +
    scale_y_continuous(labels = label_number(big.mark = ",")) +
    labs(x = "Years after thinning", y = NULL, color = NULL,
         title = "Stand development over the projection", caption = caption) +
    theme_stand() +
    theme(legend.position = "top", legend.justification = "left",
          plot.caption = element_text(color = "grey45"))
}
