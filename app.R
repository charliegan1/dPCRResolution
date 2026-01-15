library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)

# --- 1. Global Helpers ---

# Robust Resolution calculation (1D separation metric used for both real and sim data)
calc_res <- function(data_vec) {
  if (length(data_vec) < 50) return(NA)
  # Use quantiles to set stable starting centers for k-means
  start_centers <- quantile(data_vec, probs = c(0.1, 0.9), na.rm = TRUE)
  km <- try(kmeans(data_vec, centers = start_centers), silent = TRUE)
  
  if (inherits(km, "try-error")) return(NA)
  
  c1 <- data_vec[km$cluster == which.min(km$centers)]
  c2 <- data_vec[km$cluster == which.max(km$centers)]
  
  m1 <- mean(c1, na.rm = TRUE); m2 <- mean(c2, na.rm = TRUE)
  s1 <- sd(c1, na.rm = TRUE); s2 <- sd(c2, na.rm = TRUE)
  
  if (is.na(s1) || is.na(s2) || (s1 + s2) == 0) return(NA)
  
  score <- abs(m2 - m1) / (2 * (s1 + s2))
  return(round(score, 2))
}

# Standard 96-well grid template for heatmaps
plate_template <- expand.grid(Row = LETTERS[1:8], Col = 1:12, stringsAsFactors = FALSE) %>%
  mutate(
    Well = paste0(Row, sprintf("%02d", Col)),
    Col = factor(Col),
    Row = factor(Row, levels = rev(LETTERS[1:8]))
  )

# --- 2. UI Definition ---

ui <- fluidPage(
  titlePanel("Advanced dPCR Resolution & Plate Analyzer"),
  
  tabsetPanel(
    # TAB 1: 2D SIMULATOR
    tabPanel("1. 2D Cluster Simulator",
             sidebarLayout(
               sidebarPanel(
                 h4("Cluster Settings"),
                 sliderInput("sd_neg", "Negative Cluster SD:", min = 50, max = 500, value = 200),
                 sliderInput("sd_pos", "Positive Cluster SD:", min = 50, max = 5000, value = 1000),
                 hr(),
                 sliderInput("mean_neg", "Negative Mean:", min = 0, max = 2000, value = 1000),
                 sliderInput("mean_pos", "Positive Mean:", min = 2000, max = 15000, value = 6000),
                 hr(),
                 sliderInput("rain_pct", "Rain Percentage (%):", min = 0, max = 20, value = 2, step = 0.5),
                 helpText("Rain is not calculated into the resolution score and is for visual purposes only."),
                 actionButton("regen", "Regenerate Plot", icon = icon("sync"))
               ),
               mainPanel(
                 plotOutput("simPlot", height = "600px"),
                 wellPanel(h3(textOutput("simScore")), p("A score > 2.0 indicates sufficient cluster separation."))
               )
             )
    ),
    
    # TAB 2: SINGLE FILE ANALYZER (RESTORED WITH VERDICTS)
    tabPanel("2. Single File Analyzer",
             sidebarLayout(
               sidebarPanel(
                 fileInput("upload", "Upload Amplitude CSV", accept = ".csv"),
                 numericInput("skip_rows", "Header Skip Rows:", value = 4),
                 hr(),
                 uiOutput("x_axis_ui"),
                 uiOutput("y_axis_ui"),
                 actionButton("run_analysis", "Analyze All Channels", class = "btn-success")
               ),
               mainPanel(
                 plotOutput("single_data_plot", height = "450px"),
                 h4("Channel Resolutions"),
                 tableOutput("single_res_table"),
                 hr(),
                 h4("Quality Verdicts"),
                 uiOutput("verdict_ui")
               )
             )
    ),
    
    # TAB 3: MULTI-WELL VIEW
    tabPanel("3. Multi-Well View (96-Well)",
             sidebarLayout(
               sidebarPanel(
                 fileInput("batch_files", "Upload Amplitude CSVs", multiple = TRUE, accept = ".csv"),
                 numericInput("batch_skip", "Header Skip Rows:", value = 4),
                 hr(),
                 h4("Statistics Filter"),
                 helpText("Deselect wells to exclude them from the summary table calculation (Heatmaps show all data)."),
                 uiOutput("well_selector_ui"),
                 hr(),
                 actionButton("process_batch", "Run Plate Analysis", class = "btn-primary", icon = icon("th"))
               ),
               mainPanel(
                 h3("Full Plate Heatmaps"),
                 fluidRow(
                   column(4, plotOutput("heat1", height = "250px")),
                   column(4, plotOutput("heat2", height = "250px")),
                   column(4, plotOutput("heat3", height = "250px"))
                 ),
                 fluidRow(
                   column(4, plotOutput("heat4", height = "250px")),
                   column(4, plotOutput("heat5", height = "250px")),
                   column(4, plotOutput("heat6", height = "250px"))
                 ),
                 hr(),
                 h4("Plate Summary (Included Wells Only)"),
                 tableOutput("batch_summary_table")
               )
             )
    )
  )
)

# --- 3. Server Logic ---

server <- function(input, output, session) {
  
  # --- TAB 1: 2D SIMULATOR LOGIC ---
  sim_data <- reactive({
    input$regen
    n_total <- 4000
    n_rain <- floor(n_total * (input$rain_pct / 100))
    n_cl <- floor((n_total - n_rain) / 4)
    
    # Generate 4 Clusters for 2D View
    d1 <- data.frame(X = rnorm(n_cl, input$mean_neg, input$sd_neg), Y = rnorm(n_cl, input$mean_neg, input$sd_neg), Type = "Negative")
    d2 <- data.frame(X = rnorm(n_cl, input$mean_pos, input$sd_pos), Y = rnorm(n_cl, input$mean_neg, input$sd_neg), Type = "Ch1+")
    d3 <- data.frame(X = rnorm(n_cl, input$mean_neg, input$sd_neg), Y = rnorm(n_cl, input$mean_pos, input$sd_pos), Type = "Ch2+")
    d4 <- data.frame(X = rnorm(n_cl, input$mean_pos, input$sd_pos), Y = rnorm(n_cl, input$mean_pos, input$sd_pos), Type = "Double")
    rain <- data.frame(X = runif(n_rain, input$mean_neg, input$mean_pos), Y = runif(n_rain, input$mean_neg, input$mean_pos), Type = "Rain")
    
    bind_rows(d1, d2, d3, d4, rain)
  })
  
  output$simPlot <- renderPlot({
    ggplot(sim_data(), aes(x = X, y = Y, color = Type)) +
      geom_point(alpha = 0.4) +
      scale_color_manual(values = c("Negative"="grey", "Ch1+"="blue", "Ch2+"="green", "Double"="orange", "Rain"="black")) +
      theme_minimal() + labs(title = "Simulated 2D dPCR Distribution", x = "Channel 1", y = "Channel 2")
  })
  
  output$simScore <- renderText({
    score <- abs(input$mean_pos - input$mean_neg) / (2 * (input$sd_pos + input$sd_neg))
    paste("Resolution Score (Calculated):", round(score, 2))
  })
  
  # --- TAB 2: SINGLE FILE ANALYZER LOGIC ---
  raw_single_data <- reactive({ req(input$upload); read.csv(input$upload$datapath, skip = input$skip_rows) })
  
  output$x_axis_ui <- renderUI({ 
    req(raw_single_data()); selectInput("x_axis", "X-Axis:", choices = names(raw_single_data()), selected = names(raw_single_data())[1]) 
  })
  
  output$y_axis_ui <- renderUI({ 
    req(raw_single_data()); selectInput("y_axis", "Y-Axis:", choices = names(raw_single_data()), selected = names(raw_single_data())[2]) 
  })
  
  single_analysis <- eventReactive(input$run_analysis, {
    df <- raw_single_data()
    amp_cols <- names(df)[grep("Amplitude", names(df), ignore.case = TRUE)]
    if(length(amp_cols) > 6) amp_cols <- amp_cols[1:6]
    
    bind_rows(lapply(amp_cols, function(col) {
      res <- calc_res(df[[col]])
      data.frame(Channel = col, Resolution = res)
    }))
  })
  
  output$single_data_plot <- renderPlot({
    req(input$x_axis, input$y_axis)
    ggplot(raw_single_data(), aes_string(x = input$x_axis, y = input$y_axis)) +
      geom_point(alpha = 0.2, color = "darkblue") + theme_bw()
  })
  
  output$single_res_table <- renderTable({ single_analysis() })
  
  # Resolution Score Verdicts (RESTORED)
  output$verdict_ui <- renderUI({
    res_df <- single_analysis()
    req(res_df)
    lines <- lapply(1:nrow(res_df), function(i) {
      r <- res_df$Resolution[i]
      if(is.na(r)) return(NULL)
      status <- if(r > 2.0) "Excellent" else if(r > 1.2) "Moderate" else "Poor"
      color <- if(r > 2.0) "#1a9641" else if(r > 1.2) "#fdae61" else "#d7191c"
      tags$div(style = paste0("color:", color, "; font-weight: bold; margin-bottom: 5px;"),
               paste0(res_df$Channel[i], ": ", status, " (Score: ", r, ")"))
    })
    do.call(tagList, lines)
  })
  
  # --- TAB 3: MULTI-WELL VIEW LOGIC ---
  raw_plate_results <- eventReactive(input$process_batch, {
    req(input$batch_files)
    files <- input$batch_files
    withProgress(message = 'Calculating Plate...', value = 0, {
      all_data <- lapply(1:nrow(files), function(i) {
        well_id <- str_extract(files$name[i], "([A-H][0-9]{1,2})(?=_Amplitude)")
        if(is.na(well_id)) well_id <- paste0("Err_", i)
        df <- read.csv(files$datapath[i], skip = input$batch_skip)
        amp_cols <- names(df)[grep("Amplitude", names(df), ignore.case = TRUE)]
        if(length(amp_cols) > 6) amp_cols <- amp_cols[1:6]
        res_values <- sapply(amp_cols, function(col) calc_res(df[[col]]))
        incProgress(1/nrow(files))
        data.frame(Well = well_id, Channel = paste0("Ch", 1:length(res_values)),
                   Resolution = as.numeric(res_values), stringsAsFactors = FALSE)
      })
    })
    bind_rows(all_data)
  })
  
  output$well_selector_ui <- renderUI({
    req(raw_plate_results())
    wells <- sort(unique(raw_plate_results()$Well))
    selectizeInput("included_wells", "Included Wells:", choices = wells, selected = wells, 
                   multiple = TRUE, options = list(plugins = list('remove_button')))
  })
  
  render_heatmap <- function(ch_num) {
    renderPlot({
      validate(need(raw_plate_results(), "Process data in Tab 3 first."))
      ch_label <- paste0("Ch", ch_num)
      plot_df <- plate_template %>% left_join(raw_plate_results() %>% filter(Channel == ch_label), by = "Well")
      ggplot(plot_df, aes(x = Col, y = Row)) +
        geom_tile(aes(fill = Resolution), color = "white") +
        scale_fill_gradient2(low = "#d7191c", mid = "#ffffbf", high = "#1a9641", midpoint = 1.5, na.value = "grey90") +
        geom_text(aes(label = round(Resolution, 1)), size = 3, na.rm = TRUE) +
        theme_minimal() + labs(title = ch_label, x = NULL, y = NULL)
    })
  }
  
  output$heat1 <- render_heatmap(1); output$heat2 <- render_heatmap(2); output$heat3 <- render_heatmap(3)
  output$heat4 <- render_heatmap(4); output$heat5 <- render_heatmap(5); output$heat6 <- render_heatmap(6)
  
  output$batch_summary_table <- renderTable({
    validate(need(raw_plate_results(), "No data."), need(input$included_wells, "Select wells."))
    raw_plate_results() %>%
      filter(Well %in% input$included_wells) %>%
      group_by(Channel) %>%
      summarise(Count = n(), Avg = mean(Resolution, na.rm = T), SD = sd(Resolution, na.rm = T), 
                Min = min(Resolution, na.rm = T), Max = max(Resolution, na.rm = T))
  })
}

shinyApp(ui, server)