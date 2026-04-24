suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})

locate_app_dir_fig8 <- function() {
  candidates <- c(
    tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL),
    tryCatch(getSrcDirectory(function(){}), error = function(e) NULL),
    getwd()
  )
  candidates <- Filter(function(x) !is.null(x) && nzchar(x), candidates)
  for (cand in candidates) {
    cand <- tryCatch(normalizePath(cand, winslash = "/", mustWork = TRUE), error = function(e) NA_character_)
    if (!is.na(cand) && file.exists(file.path(cand, "app.R"))) {
      return(cand)
    }
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

app_dir_fig8 <- locate_app_dir_fig8()
model_path_fig8 <- normalizePath(
  file.path(app_dir_fig8, "model", "fig8_model_package.rds"),
  winslash = "/",
  mustWork = TRUE
)
example_path_fig8 <- normalizePath(
  file.path(app_dir_fig8, "example_input.csv"),
  winslash = "/",
  mustWork = TRUE
)

model_pkg_fig8 <- readRDS(model_path_fig8)
example_input_fig8 <- read.csv(example_path_fig8, check.names = FALSE, stringsAsFactors = FALSE)

closest_hazard_app_fig8 <- function(basehaz_df, horizon_days) {
  eligible <- which(basehaz_df$time <= horizon_days)
  idx <- if (length(eligible) == 0L) 1L else max(eligible)
  basehaz_df$hazard[idx]
}

predict_survival_app_fig8 <- function(risk_score, basehaz_df, horizon_days) {
  h0 <- closest_hazard_app_fig8(basehaz_df, horizon_days)
  exp(-h0 * exp(risk_score))
}

compute_prediction_fig8 <- function(expr_values, stage_value) {
  expr_values <- as.numeric(expr_values)
  names(expr_values) <- model_pkg_fig8$signature_genes

  scaling <- model_pkg_fig8$gene_scaling
  coeff <- model_pkg_fig8$gene_coefficients
  clinic_coeff <- model_pkg_fig8$clinic_coefficients

  z_expr <- (expr_values - scaling$mean[match(names(expr_values), scaling$gene)]) /
    scaling$sd[match(names(expr_values), scaling$gene)]
  gene_risk <- sum(z_expr * coeff$coefficient[match(names(expr_values), coeff$gene)])
  stage_num <- unname(model_pkg_fig8$stage_map[[stage_value]])
  risk_score <- clinic_coeff$coefficient[clinic_coeff$term == "gene_risk"] * gene_risk +
    clinic_coeff$coefficient[clinic_coeff$term == "stage_num"] * stage_num

  horizons <- model_pkg_fig8$timepoints
  surv_probs <- vapply(
    horizons,
    function(days) predict_survival_app_fig8(risk_score, model_pkg_fig8$baseline_hazard, days),
    numeric(1)
  )

  contribution <- data.frame(
    gene = names(expr_values),
    expression = expr_values,
    z_expr = z_expr,
    coefficient = coeff$coefficient[match(names(expr_values), coeff$gene)],
    weighted_contribution = z_expr * coeff$coefficient[match(names(expr_values), coeff$gene)],
    stringsAsFactors = FALSE
  )
  contribution <- contribution[order(-abs(contribution$weighted_contribution)), , drop = FALSE]

  list(
    gene_risk = gene_risk,
    risk_score = risk_score,
    stage_num = stage_num,
    risk_group = if (risk_score >= model_pkg_fig8$training_median_risk) "High risk" else "Low risk",
    survival = surv_probs,
    contribution = contribution
  )
}

make_survival_plot_fig8 <- function(pred_obj) {
  plot_df <- data.frame(
    horizon = factor(names(pred_obj$survival), levels = names(pred_obj$survival)),
    survival = as.numeric(pred_obj$survival),
    stringsAsFactors = FALSE
  )

  ggplot(plot_df, aes(x = horizon, y = survival, group = 1)) +
    geom_line(linewidth = 0.9, color = "#1F3B73") +
    geom_point(size = 3, color = "#B55D60") +
    scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
    labs(x = NULL, y = "Predicted overall survival") +
    theme_classic(base_size = 12, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.5, color = "#303030"),
      axis.text = element_text(color = "#222222"),
      plot.margin = margin(6, 6, 6, 6)
    )
}

ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      body { background: #fbfbf8; font-family: Arial, Helvetica, sans-serif; color: #1f1f1f; }
      .app-title { font-size: 28px; font-weight: 700; color: #1F3B73; margin-bottom: 6px; }
      .app-subtitle { font-size: 14px; color: #555555; margin-bottom: 20px; max-width: 920px; }
      .section-card { background: #ffffff; border: 1px solid #e7e3dc; border-radius: 14px; padding: 16px 18px; margin-bottom: 16px; }
      .metric-box { background: #ffffff; border: 1px solid #e8e3da; border-radius: 12px; padding: 14px 16px; min-height: 110px; }
      .metric-label { font-size: 12px; color: #666666; text-transform: uppercase; letter-spacing: 0.05em; }
      .metric-value { font-size: 28px; font-weight: 700; color: #B55D60; margin-top: 6px; }
      .metric-note { font-size: 13px; color: #4c4c4c; margin-top: 4px; }
      .small-note { font-size: 12px; color: #6a6a6a; line-height: 1.5; }
      .risk-high { color: #B55D60; font-weight: 700; }
      .risk-low { color: #2A9D8F; font-weight: 700; }
    "))
  ),
  div(class = "app-title", "Ferro-Aging Clinicogenomic Survival Predictor"),
  div(
    class = "app-subtitle",
    "This local Shiny application applies the locked 9-gene ferro-aging signature together with pathological stage to estimate individualized 1-, 3-, and 5-year overall survival probabilities in HCC."
  ),
  fluidRow(
    column(
      width = 4,
      div(
        class = "section-card",
        h4("Input"),
        tabsetPanel(
          id = "input_mode",
          tabPanel(
            "Manual entry",
            selectInput("stage", "Pathological stage", choices = c("I", "II", "III", "IV"), selected = example_input_fig8$stage[[1]]),
            lapply(model_pkg_fig8$signature_genes, function(gene) {
              numericInput(
                inputId = paste0("gene_", gene),
                label = gene,
                value = as.numeric(example_input_fig8[[gene]][1]),
                width = "100%"
              )
            }),
            actionButton("load_example", "Load example case"),
            actionButton("reset_inputs", "Reset")
          ),
          tabPanel(
            "CSV upload",
            fileInput("upload_csv", "Upload one-row CSV", accept = ".csv"),
            p(class = "small-note", "The CSV must contain the nine signature genes and a stage column using I, II, III, or IV."),
            tags$code("PTBP1, ATP1B3, HMOX1, RAP1GAP, NR1D1, FCER1G, SDC3, PTK7, MAP7D1, stage")
          )
        ),
        hr(),
        p(class = "small-note", "Expression values should match the normalized expression scale used in the training workflow. The bundled example file can be used as a formatting template.")
      )
    ),
    column(
      width = 8,
      fluidRow(
        column(4, div(class = "metric-box", div(class = "metric-label", "Gene-risk score"), textOutput("gene_risk_text"), div(class = "metric-note", "Weighted 9-gene signature score"))),
        column(4, div(class = "metric-box", div(class = "metric-label", "Final clinicogenomic score"), textOutput("risk_score_text"), div(class = "metric-note", "Gene-risk plus stage contribution"))),
        column(4, div(class = "metric-box", div(class = "metric-label", "Risk group"), uiOutput("risk_group_text"), div(class = "metric-note", "Relative to the training median cutoff")))
      ),
      div(
        class = "section-card",
        h4("Predicted survival"),
        fluidRow(
          column(6, plotOutput("survival_plot", height = 290)),
          column(
            6,
            tableOutput("survival_table"),
            p(class = "small-note", "Predictions are retrospective model-based estimates derived from the locked TCGA-trained clinicogenomic Cox framework.")
          )
        )
      ),
      div(
        class = "section-card",
        h4("Gene-level contribution"),
        tableOutput("contribution_table")
      )
    )
  )
)

server <- function(input, output, session) {
  observeEvent(input$load_example, {
    updateSelectInput(session, "stage", selected = example_input_fig8$stage[[1]])
    for (gene in model_pkg_fig8$signature_genes) {
      updateNumericInput(session, paste0("gene_", gene), value = as.numeric(example_input_fig8[[gene]][1]))
    }
  })

  observeEvent(input$reset_inputs, {
    updateSelectInput(session, "stage", selected = "I")
    for (gene in model_pkg_fig8$signature_genes) {
      updateNumericInput(session, paste0("gene_", gene), value = 0)
    }
  })

  uploaded_values <- reactive({
    req(input$upload_csv)
    df <- read.csv(input$upload_csv$datapath, check.names = FALSE, stringsAsFactors = FALSE)
    validate(need(nrow(df) >= 1, "Uploaded CSV must contain at least one row."))
    missing_cols <- setdiff(c(model_pkg_fig8$signature_genes, "stage"), colnames(df))
    validate(need(length(missing_cols) == 0, paste("Missing required columns:", paste(missing_cols, collapse = ", "))))
    as.list(df[1, c(model_pkg_fig8$signature_genes, "stage"), drop = FALSE])
  })

  current_input <- reactive({
    if (!is.null(input$upload_csv)) {
      vals <- uploaded_values()
      expr <- vapply(model_pkg_fig8$signature_genes, function(gene) as.numeric(vals[[gene]]), numeric(1))
      stage_value <- as.character(vals$stage)
    } else {
      expr <- vapply(model_pkg_fig8$signature_genes, function(gene) input[[paste0("gene_", gene)]], numeric(1))
      stage_value <- input$stage
    }
    validate(need(stage_value %in% names(model_pkg_fig8$stage_map), "Stage must be one of I, II, III, or IV."))
    list(expr = expr, stage = stage_value)
  })

  prediction <- reactive({
    cur <- current_input()
    compute_prediction_fig8(cur$expr, cur$stage)
  })

  output$gene_risk_text <- renderText(sprintf("%.3f", prediction()$gene_risk))
  output$risk_score_text <- renderText(sprintf("%.3f", prediction()$risk_score))
  output$risk_group_text <- renderUI({
    group <- prediction()$risk_group
    cls <- if (identical(group, "High risk")) "risk-high" else "risk-low"
    div(class = cls, group)
  })

  output$survival_plot <- renderPlot({
    make_survival_plot_fig8(prediction())
  }, res = 110)

  output$survival_table <- renderTable({
    data.frame(
      Horizon = c("1 year", "3 years", "5 years"),
      Probability = sprintf("%.1f%%", 100 * as.numeric(prediction()$survival)),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }, striped = TRUE, bordered = FALSE, spacing = "m", width = "100%")

  output$contribution_table <- renderTable({
    head(
      transform(
        prediction()$contribution,
        expression = round(expression, 3),
        z_expr = round(z_expr, 3),
        coefficient = round(coefficient, 3),
        weighted_contribution = round(weighted_contribution, 3)
      ),
      9
    )
  }, striped = TRUE, bordered = FALSE, spacing = "s", width = "100%")
}

shinyApp(ui = ui, server = server)
