fitness_design_ui <- function() tagList(
  panel_card(
    "Comparison design",
    uiOutput("fitness_design_state"),
    uiOutput("fitness_design_cards"),
    tags$div(
      class = "ytab-actions",
      uiOutput("fitness_design_generate_action"),
      actionButton("fitness_refresh_design", "Refresh design", class = "btn-secondary"),
      actionButton("fitness_review_issues", "Review design issues", class = "btn-secondary"),
      actionButton("fitness_continue_analysis", "Continue to analysis", class = "btn-primary")
    ),
    uiOutput("fitness_design_presets"),
    DT::DTOutput("fitness_design_table"),
    tags$details(id = "fitness_design_issues_details", class = "ytab-more-options",
                 tags$summary("Design issues"),
                 DT::DTOutput("fitness_design_issues_table")),
    tags$details(class = "ytab-more-options", tags$summary("Input details"),
                 DT::DTOutput("fitness_design_input_details"))
  )
)

# Two columns, as Resampling has: the controls in a panel on the left, this method's own notes beside them. The
# normalization names are not spelt out again here -- Site Normalization is where they are chosen and explained.
fitness_run_ui <- function() ytab_two_column_layout(
  controls = ytab_control_panel("Local-abundance z-score",
    uiOutput("fitness_normalization_selector"),
    helpText("BGC from the latest normalization run is the default. Gene values are the normalized site counts summed per gene, per million; CPM needs no normalization run."),
    selectizeInput("fitness_comparisons", "Comparisons to analyze", choices = character(),
                   multiple = TRUE, options = list(placeholder = "Select valid comparisons\u2026")),
    uiOutput("fitness_selection_summary"),
    tags$div(class = "ytab-actions",
      actionButton("fitness_select_all", "Select all valid", class = "btn-secondary"),
      actionButton("fitness_clear_selection", "Clear selection", class = "btn-secondary")),
    tags$details(class = "ytab-more-options", tags$summary("Review selected comparisons"),
                 DT::DTOutput("fitness_selected_preview")),
    radioButtons("fitness_execution_mode", "Execution mode",
                 choices = list("Preview analysis" = "preview", "Run analysis" = "run"),
                 selected = "preview", inline = TRUE),
    tags$details(class = "ytab-more-options", tags$summary("Advanced settings"),
                 textInput("fitness_analysis_id", "Analysis ID", "treated_vs_parent_raw_cpm"),
                 # A gene is called on |z| alone; it becomes a hit when its effect is also large enough,
                 # and only hits are ranked and labelled. Two-fold is the published requirement.
                 numericInput("fitness_hit_min_log2fc", "Minimum |log2FC| for a call to be a hit", 1,
                              min = 0, max = 10, step = .25),
                 # A large fold change is cheap on few sites, while |z| already divides the effect by the
                 # noise expected at that abundance, so significance leads unless a user asks otherwise.
                 selectInput("fitness_hit_order", "Rank hits by",
                             c("Significance, then effect (recommended)" = "significance",
                               "Effect size, then significance" = "effect"))),
    uiOutput("fitness_run_summary"),
    uiOutput("fitness_run_action"),
    job_progress_ui("fitness_job"),
    tags$details(class = "ytab-technical-details", tags$summary("Technical details"),
                 tags$div(class = "ytab-technical-console", verbatimTextOutput("fitness_technical")))),
  main = tvc_zscore_methods_text())


