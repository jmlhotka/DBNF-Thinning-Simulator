# =============================================================================
# app.R
# DBNF Thinning Simulator: Brushy Ridge Stand 12
#
# Keep these three files in the same folder:
#   app.R  ·  simulator_functions.R  ·  BrushyRidge_Stand12.csv
# Run with shiny::runApp() from that folder, or the "Run App" button in RStudio.
#
# Tabs:
#   1. Current stand     pre-thin summaries and graphics
#   2. After thinning    what one of the two thinnings removes and leaves
#   3. 20 years later    thinned vs unthinned stand after the 20-year projection
# =============================================================================

library(shiny)
library(bslib)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

source("simulator_functions.R")

# ---- Data (as in "Thinning Simulator Program.R") -----------------------------

stand <- read.csv("BrushyRidge_Stand12.csv", header = TRUE,
                  fileEncoding = "UTF-8-BOM")
stand$Species <- as.factor(stand$Species)

stand$spp.group <- "tolerant"
stand$spp.group[stand$Species == "LITU"] <- "intolerant"
stand$spp.group[stand$Species == "ACRU"] <- "rm"
stand$spp.group[stand$Species == "PIEC"] <- "intolerant"
stand$spp.group[stand$Species == "QUAL"] <- "wo"
stand$spp.group[stand$Species == "QUPR"] <- "co"
stand$spp.group[stand$Species == "QUVE"] <- "bo"
stand$spp.group[stand$Species == "QUCO"] <- "so"

dbh_width <- 2
trees     <- prep_stand(stand, dbh_width, c("D", "C", "I", "O"))
spp_cols  <- make_species_colors(trees)      # fixed species colors everywhere
cf_models <- fit_cf_models(trees)

# Fixed projection settings (from 05_projection.R)
period_yrs      <- 5
proj_yrs        <- 20
n_periods       <- proj_yrs / period_yrs
weighted_groups <- c("rm", "hi")

cc_present <- levels(droplevels(trees$CC))
cc_default <- c(D = 0, C = 25, I = 50, O = 100)   # % of BA removed (03 example)
dbh_min    <- floor(min(trees$DBH))
dbh_max    <- ceiling(max(trees$DBH))

# ---- Display helpers ---------------------------------------------------------

fmt1 <- function(x) format(round(x, 1), nsmall = 1, big.mark = ",")
fmt0 <- function(x) format(round(x), big.mark = ",")

pretty_names <- c(
  TPA = "TPA", BA = "BA (ft²/ac)", CF = "CF (ft³/ac)",
  MerchCF = "Merch CF (ft³/ac)", BF = "BF (bd ft/ac)", QMD = "QMD (in)",
  pct_TPA = "% TPA", pct_BA = "% BA", pct_CF = "% CF",
  pct_MerchCF = "% Merch CF", pct_BF = "% BF", pct_removed = "% removed",
  DBHclass = "DBH class (in)", CC = "Crown class"
)
tidy_tbl <- function(df, digits = 1) {
  df <- round_tbl(df, digits)
  hit <- names(df) %in% names(pretty_names)
  names(df)[hit] <- pretty_names[names(df)[hit]]
  df
}

metric_box <- function(title, value, sub = NULL, theme = "light") {
  value_box(title = title,
            value = span(value, style = "font-size: 1.35rem;"),
            if (!is.null(sub)) p(sub, class = "small mb-0"),
            theme = theme, max_height = "130px", fill = FALSE)
}

value_choices <- c("Trees per acre" = "TPA", "Basal area" = "BA",
                   "Total CF" = "CF", "Merchantable CF" = "MerchCF",
                   "Board feet" = "BF")
proj_value_choices <- value_choices[1:3]   # growth model projects TPA, BA, CF

# Side-by-side species panels need more room on the right for the bar labels
wide_labels <- function(p, value) {
  suppressMessages(p + scale_x_continuous(labels = num_fmt(value),
                                          expand = expansion(mult = c(0, 0.5))))
}

plot_card <- function(title, ...) {
  card(full_screen = TRUE, fill = FALSE, card_header(title),
       card_body(..., fillable = FALSE))
}

# ---- UI ------------------------------------------------------------------------

ui <- page_sidebar(
  title = "DBNF Thinning Simulator · Brushy Ridge Stand 12",
  theme = bs_theme(version = 5, primary = "#1b64be"),
  fillable = FALSE,

  sidebar = sidebar(
    width = 320,
    h5("Thinning"),
    radioButtons(
      "method", NULL,
      choices = c("Diameter threshold" = "dbh",
                  "Crown class (share of BA)" = "cc")
    ),

    conditionalPanel(
      "input.method == 'dbh'",
      sliderInput("dbh_above", "Remove all trees with DBH above (in)",
                  min = dbh_min, max = dbh_max, value = 15, step = 1),
      checkboxInput("inclusive", "Also remove trees exactly at the threshold",
                    FALSE)
    ),

    conditionalPanel(
      "input.method == 'cc'",
      p("Percent of each crown class's basal area to remove",
        class = "small text-muted mb-2"),
      lapply(cc_present, function(cc) {
        sliderInput(paste0("cc_", cc), cc_labels[[cc]], min = 0, max = 100,
                    value = cc_default[[cc]], step = 5, post = "%")
      })
    ),

    hr(),
    accordion(
      open = FALSE,
      accordion_panel(
        "Projection settings",
        selectInput("survival_mode", "Mortality",
                    c("Background (fixed annual rate)" = "background",
                      "None" = "none",
                      "Survival model (over-predicts here)" = "model")),
        conditionalPanel(
          "input.survival_mode == 'background'",
          numericInput("annual_mort", "Annual mortality (%)", 1,
                       min = 0, max = 10, step = 0.25)
        ),
        numericInput("SI", "Site index (SI.QUVE, ft)", 70, min = 40, max = 100),
        numericInput("n_plots", "Plots in the cruise", 10, min = 1, step = 1),
        selectInput("cf_model", "CF volume model",
                    c("Power, group intercepts" = "m_pow_grp",
                      "Power, group slopes" = "m_pow_grps"))
      )
    ),
    p(class = "small text-muted mt-2",
      "Projection: 5-year diameter growth model run four times (20 years), ",
      "no ingrowth. CF is projected from the calibrated volume model; ",
      "merchantable CF and board feet are not projected.")
  ),

  navset_underline(
    id = "tabs",

    # ---- 1. Current stand ----------------------------------------------------
    nav_panel(
      "Current stand",
      uiOutput("pre_boxes"),
      layout_columns(
        col_widths = c(7, 5),
        plot_card("Diameter distribution",
                  selectInput("pre_dd_var", NULL, value_choices, "TPA",
                              width = "220px"),
                  plotOutput("pre_dd", height = "400px")),
        plot_card("Species composition",
                  selectInput("pre_sc_var", NULL, value_choices, "BA",
                              width = "220px"),
                  plotOutput("pre_sc", height = "400px"))
      ),
      layout_columns(
        col_widths = c(6, 6),
        plot_card("Crown class by species",
                  checkboxInput("pre_cc_pct", "Show as share of each species", FALSE),
                  plotOutput("pre_cc", height = "380px")),
        card(card_header("Summary tables"),
             navset_pill(
               nav_panel("By species",     tableOutput("pre_tbl_spp")),
               nav_panel("By DBH class",   tableOutput("pre_tbl_dbh")),
               nav_panel("By crown class", tableOutput("pre_tbl_cc"))
             ))
      )
    ),

    # ---- 2. After thinning ---------------------------------------------------
    nav_panel(
      "After thinning",
      uiOutput("thin_desc"),
      uiOutput("post_boxes"),
      plot_card("Before and after", plotOutput("thin_summary", height = "460px")),
      layout_columns(
        col_widths = c(6, 6),
        plot_card("Diameter distribution: pre-thin vs residual",
                  selectInput("post_dd_var", NULL, value_choices, "TPA",
                              width = "220px"),
                  plotOutput("post_dd", height = "560px")),
        plot_card("Species composition: pre-thin vs residual",
                  selectInput("post_sc_var", NULL, value_choices, "BA",
                              width = "220px"),
                  plotOutput("post_sc", height = "300px"),
                  plotOutput("post_cc", height = "300px"))
      ),
      card(card_header("What was removed"),
           navset_pill(
             nav_panel("Whole stand",      tableOutput("thin_tbl_stand")),
             nav_panel("BA by species",    tableOutput("thin_tbl_spp")),
             nav_panel("BA by crown class", tableOutput("thin_tbl_cc")),
             nav_panel("TPA by DBH class", tableOutput("thin_tbl_dbh"))
           ))
    ),

    # ---- 3. 20 years later ---------------------------------------------------
    nav_panel(
      "20 years later",
      uiOutput("yr20_boxes"),
      layout_columns(
        col_widths = c(7, 5),
        plot_card("Now and in 20 years", plotOutput("proj_bars", height = "440px")),
        plot_card("Development over time", plotOutput("proj_trend", height = "440px"))
      ),
      layout_columns(
        col_widths = c(6, 6),
        plot_card("Diameter distribution: post-thin, and both stands at year 20",
                  selectInput("yr20_dd_var", NULL, proj_value_choices, "TPA",
                              width = "220px"),
                  plotOutput("yr20_dd", height = "720px")),
        layout_columns(
          col_widths = 12,
          plot_card("Species composition at year 20",
                    selectInput("yr20_sc_var", NULL, proj_value_choices, "BA",
                                width = "220px"),
                    plotOutput("yr20_sc", height = "300px")),
          card(card_header("Comparison table"),
               navset_pill(
                 nav_panel("Year 20 vs now", tableOutput("proj_tbl")),
                 nav_panel("5-year steps",   tableOutput("proj_trend_tbl")),
                 nav_panel("Growth check",
                           p(class = "small text-muted mt-2",
                             "First 5-year period, thinned stand: mean DBH ",
                             "growth (in/yr) and 5-year survival by species group."),
                           tableOutput("growth_tbl"))
               ))
        )
      )
    )
  )
)

# ---- Server --------------------------------------------------------------------

server <- function(input, output, session) {

  # ---- Thinning ----------------------------------------------------------------

  thin_inputs <- reactive({
    list(method    = input$method,
         dbh_above = input$dbh_above,
         inclusive = input$inclusive,
         cc        = sapply(cc_present, function(cc) input[[paste0("cc_", cc)]]))
  }) %>% debounce(400)

  thin <- reactive({
    ti <- thin_inputs()
    if (ti$method == "dbh") {
      thin_stand(trees, dbh_above = ti$dbh_above, inclusive = ti$inclusive)
    } else {
      thin_stand(trees, cc_remove = setNames(ti$cc / 100, cc_present))
    }
  })

  residual_ok <- reactive({
    r <- thin()$residual
    nrow(r) > 0 && sum(r$TPA) > 0.01
  })

  need_residual <- function() {
    validate(need(residual_ok(),
                  "This thinning removes every tree. Ease it off to see a residual stand."))
  }

  # ---- Projection ---------------------------------------------------------------

  proj_settings <- reactive({
    list(survival_mode = input$survival_mode,
         annual_mort   = if (is.na(input$annual_mort)) 0 else input$annual_mort / 100,
         SI            = input$SI,
         n_plots       = input$n_plots,
         cf_model      = cf_models[[input$cf_model]])
  })

  run_proj <- function(tree_list, label) {
    s <- proj_settings()
    validate(need(!is.na(s$SI) && !is.na(s$n_plots) && s$n_plots >= 1,
                  "Enter a site index and number of plots."))
    run_projection(tree_list, label, n_periods, period_yrs, s$n_plots, s$SI,
                   weighted_groups, s$cf_model, s$survival_mode, s$annual_mort)
  }

  proj_unthinned <- reactive(run_proj(trees, "Unthinned"))
  proj_thinned   <- reactive({
    need_residual()
    run_proj(thin()$residual, "Thinned")
  })

  proj_caption <- reactive({
    s <- proj_settings()
    mortality_note(s$survival_mode, s$annual_mort)
  })

  # ---- 1. Current stand ----------------------------------------------------------

  output$pre_boxes <- renderUI({
    s <- summarize_by(trees)
    layout_column_wrap(
      width = 1/5, fill = FALSE,
      metric_box("Trees per acre", fmt1(s$TPA)),
      metric_box("Basal area",     paste(fmt1(s$BA), "ft²/ac")),
      metric_box("QMD",            paste(fmt1(s$QMD), "in")),
      metric_box("Total volume",   paste(fmt0(s$CF), "ft³/ac")),
      metric_box("Sawtimber",      paste(fmt0(s$BF), "bd ft/ac"))
    )
  })

  output$pre_dd <- renderPlot(plot_diam_dist(trees, spp_cols, input$pre_dd_var,
                                             dbh_width, title = ""), res = 96)
  output$pre_sc <- renderPlot(plot_species_comp(trees, spp_cols, input$pre_sc_var,
                                                title = ""), res = 96)
  output$pre_cc <- renderPlot(plot_cc_species(trees, spp_cols, "BA",
                                              as_percent = input$pre_cc_pct,
                                              title = ""), res = 96)

  output$pre_tbl_spp <- renderTable(
    summarize_by(trees, "Species") %>% arrange(desc(BA)) %>%
      select(Species, TPA, BA, QMD, CF, MerchCF, BF, pct_BA) %>% tidy_tbl(),
    striped = TRUE, spacing = "s", digits = 1)
  output$pre_tbl_dbh <- renderTable(
    summarize_by(trees, "DBHclass") %>%
      select(DBHclass, TPA, BA, CF, MerchCF, BF, pct_TPA) %>% tidy_tbl(),
    striped = TRUE, spacing = "s", digits = 1)
  output$pre_tbl_cc <- renderTable(
    summarize_by(trees, "CC") %>%
      select(CC, TPA, BA, QMD, CF, BF, pct_BA) %>% tidy_tbl(),
    striped = TRUE, spacing = "s", digits = 1)

  # ---- 2. After thinning ---------------------------------------------------------

  output$thin_desc <- renderUI({
    ti <- thin_inputs()
    txt <- if (ti$method == "dbh") {
      paste0("Diameter threshold: every tree with DBH ",
             if (ti$inclusive) "at or above " else "above ", ti$dbh_above,
             " in is removed.")
    } else {
      parts <- paste0(cc_labels[cc_present], " ", ti$cc, "%")
      paste0("Crown class thinning, share of each class's BA removed: ",
             paste(parts, collapse = ", "), ".")
    }
    p(class = "text-muted mb-1", txt)
  })

  output$post_boxes <- renderUI({
    pre <- summarize_by(trees)
    res <- if (residual_ok()) summarize_by(thin()$residual) else
      tibble(TPA = 0, BA = 0, QMD = NA_real_, CF = 0, BF = 0)
    rem_pct <- function(v) paste0(fmt0(100 * (1 - res[[v]] / pre[[v]])), "% removed")
    layout_column_wrap(
      width = 1/5, fill = FALSE,
      metric_box("Residual TPA", fmt1(res$TPA), rem_pct("TPA"), "primary"),
      metric_box("Residual BA",  paste(fmt1(res$BA), "ft²/ac"), rem_pct("BA"), "primary"),
      metric_box("Residual QMD", if (is.na(res$QMD)) "–" else paste(fmt1(res$QMD), "in"),
                 paste("was", fmt1(pre$QMD), "in"), "primary"),
      metric_box("Residual CF",  paste(fmt0(res$CF), "ft³/ac"), rem_pct("CF"), "primary"),
      metric_box("Residual BF",  paste(fmt0(res$BF), "bd ft/ac"), rem_pct("BF"), "primary")
    )
  })

  pre_post <- reactive({
    need_residual()
    bind_rows(trees            %>% mutate(Scenario = "Pre-thin"),
              thin()$residual  %>% mutate(Scenario = "Post-thin"))
  })

  output$thin_summary <- renderPlot(plot_thin_summary(trees, thin(), title = ""), res = 96)
  output$post_dd <- renderPlot(plot_diam_dist(pre_post(), spp_cols,
                                              input$post_dd_var, dbh_width, title = ""), res = 96)
  output$post_sc <- renderPlot(wide_labels(plot_species_comp(pre_post(), spp_cols,
                                                 input$post_sc_var, title = ""),
                                             input$post_sc_var), res = 96)
  output$post_cc <- renderPlot(plot_cc_species(pre_post(), spp_cols, "BA",
                                               title = "Crown class by species: BA"), res = 96)

  output$thin_tbl_stand <- renderTable(
    thin_summary_table(trees, thin()) %>%
      mutate(Metric = recode(Metric, !!!as.list(pretty_names[1:6]))) %>%
      tidy_tbl(),
    striped = TRUE, spacing = "s", digits = 1, na = "–")
  output$thin_tbl_spp <- renderTable(
    tidy_tbl(thin_by_group(trees, thin(), "Species", "BA")),
    striped = TRUE, spacing = "s", digits = 1, na = "–")
  output$thin_tbl_cc <- renderTable(
    tidy_tbl(thin_by_group(trees, thin(), "CC", "BA")),
    striped = TRUE, spacing = "s", digits = 1, na = "–")
  output$thin_tbl_dbh <- renderTable(
    tidy_tbl(thin_by_group(trees, thin(), "DBHclass", "TPA")),
    striped = TRUE, spacing = "s", digits = 1, na = "–")

  # ---- 3. 20 years later -----------------------------------------------------------

  output$yr20_boxes <- renderUI({
    th <- stand_by_year(proj_thinned())
    un <- stand_by_year(proj_unthinned())
    t0 <- filter(th, Year == 0); t20 <- filter(th, Year == proj_yrs)
    u20 <- filter(un, Year == proj_yrs)
    chg <- function(v, f) paste0("from ", f(t0[[v]]), " post-thin · unthinned ",
                                 f(u20[[v]]))
    layout_column_wrap(
      width = 1/4, fill = FALSE,
      metric_box("Thinned TPA, year 20", fmt1(t20$TPA), chg("TPA", fmt1), "primary"),
      metric_box("Thinned BA, year 20",  paste(fmt1(t20$BA), "ft²/ac"),
                 chg("BA", fmt1), "primary"),
      metric_box("Thinned QMD, year 20", paste(fmt1(t20$QMD), "in"),
                 chg("QMD", fmt1), "primary"),
      metric_box("Thinned CF, year 20",  paste(fmt0(t20$CF), "ft³/ac"),
                 chg("CF", fmt0), "primary")
    )
  })

  output$proj_bars <- renderPlot(
    plot_projection(proj_unthinned(), proj_thinned(), proj_yrs, title = "",
                    caption = proj_caption()), res = 96)
  output$proj_trend <- renderPlot(
    plot_trend(proj_unthinned(), proj_thinned()), res = 96)

  yr20_stack <- reactive({
    bind_rows(
      proj_to_trees(proj_thinned(),   0,        dbh_width) %>% mutate(Scenario = "Post-thin"),
      proj_to_trees(proj_thinned(),   proj_yrs, dbh_width) %>% mutate(Scenario = "Thinned, year 20"),
      proj_to_trees(proj_unthinned(), proj_yrs, dbh_width) %>% mutate(Scenario = "Unthinned, year 20")
    )
  })

  output$yr20_dd <- renderPlot(plot_diam_dist(yr20_stack(), spp_cols,
                                              input$yr20_dd_var, dbh_width, title = ""), res = 96)
  output$yr20_sc <- renderPlot(plot_species_comp(
    filter(yr20_stack(), Scenario != "Post-thin"), spp_cols,
    input$yr20_sc_var, title = "") %>% wide_labels(input$yr20_sc_var), res = 96)

  output$proj_tbl <- renderTable(
    compare_final(proj_unthinned(), proj_thinned(), proj_yrs) %>%
      mutate(Metric = recode(Metric, !!!as.list(pretty_names[c("TPA", "BA", "CF", "QMD")]))) %>%
      round_tbl(),
    striped = TRUE, spacing = "s", digits = 1)
  output$proj_trend_tbl <- renderTable(
    bind_rows(stand_by_year(proj_unthinned()), stand_by_year(proj_thinned())) %>%
      tidy_tbl() %>% mutate(Year = as.integer(Year)),
    striped = TRUE, spacing = "s", digits = 1)
  output$growth_tbl <- renderTable(
    round_tbl(growth_check(proj_thinned(), period_yrs), 3),
    striped = TRUE, spacing = "s", digits = 3)
}

shinyApp(ui, server)
