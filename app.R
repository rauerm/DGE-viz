library(shiny)
source('helpers/helpers.R')

library(plotly)
library(data.table)
library(DT)
library(ggplot2)
library(dplyr)

setDTthreads(1)

tab.colnames = NULL
gene_id = NULL
walkthrough_text = paste(readLines('template/walkthrough.html'),collapse ='\n')

ui <- fluidPage(
  titlePanel("Investigate your RNA-seq DGE data"),
  sidebarLayout(
    sidebarPanel(
      fileInput('inputFile','DGE table'),
      selectInput('inputFormat', label = 'Table format', choices = c('DESeq2','edgeR'), selected = 'DESeq2', multiple = FALSE),
      tabsetPanel(
        tabPanel("Parameter",
                 sliderInput('padj.thrs', 'Threshold for padj', value = 0.05, min = 0, max = .1, step = 0.01),
                 sliderInput('logfc.thrs','Threshold for log2 fold-change', value =c(-1,1),min=-8,max=8,step=1/4),
                 sliderInput('expr.thrs','Thresholds for expression', value=c(-Inf, Inf),min=0, max=15,step=1/10,round=TRUE),
                 actionButton('applySliders', "Apply")
        ),
        tabPanel("Gene count (selected)",
                 tableOutput('statsOut'))
      ),
      verbatimTextOutput('errorOut', placeholder = TRUE)
    ),
    mainPanel(
      selectizeInput(
        inputId = "genes", 
        label = 'Marked genes',
        # placeholder is enabled when 1st choice is an empty string 
        choices = c("Set of genes" = "", gene_id),
        multiple = TRUE
      ),
      tabsetPanel(
        tabPanel('Plots',
                 plotlyOutput(outputId = "ma"),
                 plotlyOutput(outputId = "volcano")),
                 # plotOutput(outputId = "ma"),
                 # plotOutput(outputId = "volcano")),
        
        tabPanel('Table: selected data', DT::dataTableOutput('outtab')),
        tabPanel('Help', HTML(walkthrough_text)),
        tabPanel("Table: preview input", tableOutput('preview')),
        tabPanel("Sessioninfo", verbatimTextOutput("sessionInfo"))
      )))
)

server <- function(input, output, session, ...) {

  applied_params <- reactiveVal(list(
    padj = 0.05,
    logfc = c(-1, 1),
    expr = c(-Inf, Inf)
  ))

  selected_gene_ids <- reactiveVal(character(0))
  
  data_raw = eventReactive(input$inputFile, {
    print(">>> Loading table")
    tab = fread(input$inputFile$datapath)
    return(tab)
  })
  
  data_parsed = reactive({
    req(input$inputFile)
    req(input$inputFormat)
    tab = data_raw()
    print(">>> Parsing table")
    colnames(tab)[1] = 'feature_id'
    if(any(c('external_gene_name', 'symbol', 'gene_name') %in% colnames(tab))){
      colnames(tab)[colnames(tab) %in% c('external_gene_name', 'gene_name')] = 'symbol'
    } else {
      tab$symbol = tab$feature_id
    }
    cat(">>> Table format:", input$inputFormat, '\n')
    if(!any(c('DESeq2','edgeR') %in% input$inputFormat)) return(NULL)
    
    if(input$inputFormat == 'DESeq2'){
      tab.out = data.frame(gene_id = tab$feature_id,
                           baseMean = tab$baseMean, log2FoldChange = tab$log2FoldChange, 
                           pvalue = tab$pvalue, padj = tab$padj,
                           symbol = tab$symbol)
    }
    
    if(input$inputFormat == 'edgeR'){
      tab.out = data.frame(gene_id = tab$feature_id,
                           baseMean = 2**tab$logCPM, log2FoldChange = tab$logFC, 
                           pvalue = tab$PValue, padj = tab$FDR,
                           symbol = tab$symbol)
    }
    
    print('>>> Updating sliders')

    max_expr <- max(log2(tab.out$baseMean), na.rm = TRUE)
    if (!is.finite(max_expr)) max_expr <- 0
    updateSliderInput(session, inputId = 'expr.thrs',
              max = ceiling(max_expr),
              value = c(0, ceiling(max_expr)))
    
    lfc.max = ceiling(max(abs(tab.out$log2FoldChange), na.rm = TRUE))
    cat ('>>> lfc slider max:',lfc.max,'\n')
    updateSliderInput(session, inputId = 'logfc.thrs',
                      min = -lfc.max,
                      max = lfc.max)
    
    updateSelectInput(session, inputId = 'genes', choices = setNames(tab.out$gene_id, nm = tab.out$symbol))
    print('>>> Parsing done')

    tab.out$log2_baseMean <- log2(tab.out$baseMean)
    tab.out$neglog10_pvalue <- -log10(tab.out$pvalue)

    applied_params(list(
      padj = input$padj.thrs,
      logfc = input$logfc.thrs,
      expr = input$expr.thrs
    ))
    selected_gene_ids(character(0))
    
    return(tab.out)
  })

  observeEvent(input$applySliders, {
    req(data_parsed())
    applied_params(list(
      padj = input$padj.thrs,
      logfc = input$logfc.thrs,
      expr = input$expr.thrs
    ))
  })

  observeEvent(input$genes, {
    gene_ids <- input$genes
    if (is.null(gene_ids) || length(gene_ids) == 0 || all(gene_ids == "")) {
      selected_gene_ids(character(0))
      return()
    }
    selected_gene_ids(unique(gene_ids[gene_ids != ""]))
  }, ignoreInit = TRUE)

  observeEvent(event_data("plotly_selected", source = "ma"), {
    d <- event_data("plotly_selected", source = "ma")
    if (is.null(d) || is.null(d$key)) return()
    selected_gene_ids(unique(as.character(d$key)))
  })
  observeEvent(event_data("plotly_selected", source = "volcano"), {
    d <- event_data("plotly_selected", source = "volcano")
    if (is.null(d) || is.null(d$key)) return()
    selected_gene_ids(unique(as.character(d$key)))
  })
  observeEvent(event_data("plotly_click", source = "ma"), {
    d <- event_data("plotly_click", source = "ma")
    if (is.null(d) || is.null(d$key)) return()
    selected_gene_ids(unique(as.character(d$key)))
  })
  observeEvent(event_data("plotly_click", source = "volcano"), {
    d <- event_data("plotly_click", source = "volcano")
    if (is.null(d) || is.null(d$key)) return()
    selected_gene_ids(unique(as.character(d$key)))
  })

  observeEvent(event_data("plotly_doubleclick"), {
    selected_gene_ids(character(0))
    updateSelectizeInput(session, inputId = "genes", selected = character(0))
  })
  
  data_sliders = reactive({
    tab <- data_parsed()
    req(tab)
    params <- applied_params()
    print(">>> Applying slider selection")
    tab0 <- tab %>% mutate(marked = padj < params$padj &
                             (log2FoldChange < params$logfc[1] | log2FoldChange > params$logfc[2]) &
                             (params$expr[1] <= log2_baseMean & log2_baseMean <= params$expr[2]))
    
    tab0 <- tab0 %>% mutate(marked = ifelse(is.na(marked), FALSE, marked))
    return(tab0)
  })
  
  data_select <- reactive({
    tab0 <- data_sliders()
    req(tab0)
    sel <- selected_gene_ids()
    if (length(sel) == 0) return(tab0)
    tab0 %>% mutate(selected = gene_id %in% sel | symbol %in% sel)
  }) %>% debounce(200)
  
  output$ma <- renderPlotly({
    tab0 <- data_select()
    req(tab0)

    params <- applied_params()
    expr.thrs <- params$expr
    lfc.thrs <- params$logfc

    tab_plot <- tab0 %>% filter(is.finite(log2_baseMean), is.finite(log2FoldChange))
    req(nrow(tab_plot) > 0)

    tab_plot$point_color <- ifelse(tab_plot$marked, "blue", "grey")
    tab_plot$point_size <- 5
    if ("selected" %in% colnames(tab_plot)) {
      tab_plot$point_size <- ifelse(tab_plot$selected, 9, 5)
    }

    height <- session$clientData$output_ma_height
    width <- session$clientData$output_ma_width

    p <- plot_ly(
      data = tab_plot,
      x = ~log2_baseMean,
      y = ~log2FoldChange,
      type = "scattergl",
      mode = "markers",
      source = "ma",
      key = ~gene_id,
      text = ~paste0(symbol, " (", gene_id, ")"),
      hoverinfo = "text+x+y",
      marker = list(color = ~point_color, size = ~point_size, opacity = 0.7)
    ) %>%
      layout(
        xaxis = list(title = "log2(baseMean)"),
        yaxis = list(title = "log2FoldChange"),
        dragmode = "select",
        height = height,
        width = width
      )

    p <- p %>%
      event_register("plotly_doubleclick") %>%
      event_register("plotly_deselect")

    y_min <- min(tab_plot$log2FoldChange, na.rm = TRUE)
    y_max <- max(tab_plot$log2FoldChange, na.rm = TRUE)
    x_min <- min(tab_plot$log2_baseMean, na.rm = TRUE)
    x_max <- max(tab_plot$log2_baseMean, na.rm = TRUE)

    p <- p %>% add_segments(
      x = expr.thrs[1], xend = expr.thrs[1], y = y_min, yend = y_max,
      line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
    )
    p <- p %>% add_segments(
      x = expr.thrs[2], xend = expr.thrs[2], y = y_min, yend = y_max,
      line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
    )
    p <- p %>% add_segments(
      x = x_min, xend = x_max, y = lfc.thrs[1], yend = lfc.thrs[1],
      line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
    )
    p <- p %>% add_segments(
      x = x_min, xend = x_max, y = lfc.thrs[2], yend = lfc.thrs[2],
      line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
    )

    p
  })
  
  output$volcano <- renderPlotly({
    tab0 <- data_select()
    req(tab0)

    params <- applied_params()
    lfc.thrs <- params$logfc

    tab_plot <- tab0 %>% filter(is.finite(log2FoldChange), is.finite(neglog10_pvalue))
    req(nrow(tab_plot) > 0)

    sig_pvalues <- tab_plot$pvalue[tab_plot$padj < params$padj]
    if (length(sig_pvalues) == 0 || all(is.na(sig_pvalues))) {
      pval.cutoff <- NA_real_
    } else {
      pval.cutoff <- -log10(max(sig_pvalues, na.rm = TRUE))
    }

    tab_plot$point_color <- ifelse(tab_plot$marked, "blue", "grey")
    tab_plot$point_size <- 5
    if ("selected" %in% colnames(tab_plot)) {
      tab_plot$point_size <- ifelse(tab_plot$selected, 9, 5)
    }

    height <- session$clientData$output_volcano_height
    width <- session$clientData$output_volcano_width

    p <- plot_ly(
      data = tab_plot,
      x = ~log2FoldChange,
      y = ~neglog10_pvalue,
      type = "scattergl",
      mode = "markers",
      source = "volcano",
      key = ~gene_id,
      text = ~paste0(symbol, " (", gene_id, ")"),
      hoverinfo = "text+x+y",
      marker = list(color = ~point_color, size = ~point_size, opacity = 0.7)
    ) %>%
      layout(
        xaxis = list(title = "log2FoldChange"),
        yaxis = list(title = "-log10(pvalue)"),
        dragmode = "select",
        height = height,
        width = width
      )

    p <- p %>%
      event_register("plotly_doubleclick") %>%
      event_register("plotly_deselect")

    y_max <- max(tab_plot$neglog10_pvalue, na.rm = TRUE)
    x_min <- min(tab_plot$log2FoldChange, na.rm = TRUE)
    x_max <- max(tab_plot$log2FoldChange, na.rm = TRUE)

    p <- p %>% add_segments(
      x = lfc.thrs[1], xend = lfc.thrs[1], y = 0, yend = y_max,
      line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
    )
    p <- p %>% add_segments(
      x = lfc.thrs[2], xend = lfc.thrs[2], y = 0, yend = y_max,
      line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
    )
    if (!is.na(pval.cutoff)) {
      p <- p %>% add_segments(
        x = x_min, xend = x_max, y = pval.cutoff, yend = pval.cutoff,
        line = list(color = "darkgrey", dash = "dash"), showlegend = FALSE, inherit = FALSE
      )
    }

    p
  })
  
  output$outtab <- DT::renderDT({
    tab <- data_sliders()
    req(tab)
    sel <- selected_gene_ids()
    if (length(sel) == 0) {
      print(">>> outtab: Slider select")
      tab0 <- tab %>% filter(marked) %>% select(-marked)
    } else {
      print(">>> outtab: Key select")
      tab0 <- tab %>% filter(gene_id %in% sel)
    }
    # Katarzyna bug report:
    #  'Error in FUN: 'options' must be a fully named list, or have no names (NULL)'
    # after I select a couple of genes on the MA plot and then go to tab 
    # "Table-selected data"
    # Packages: DT_0.14, data.table_1.13.0
    
    dt.tab = DT::datatable(
      tab0,
      rownames = FALSE,
      extensions = 'Buttons',
      options = list(
        dom = 'Bfrtip',
        buttons = list(
          'copy',
          list(
            extend = 'collection',
            buttons = c('csv', 'excel', 'pdf'),
            text = 'Download'
          )
        )
      )
    )
    dt.tab = formatRound(dt.tab, as.vector(which(sapply(data_parsed(), is.numeric))), digits = 4)
    dt.tab
  }, server = TRUE)
  
  
  output$preview <- renderTable({
    req(input$inputFile)
    y = data_raw()[1:5,] %>% as.data.frame
    y = y[,setdiff(colnames(y),'id')]
    y.num = sapply(y, is.numeric)
    y[y.num] = sapply(y[y.num], round, 4)
    return(y)
  })
  
  output$statsOut <- renderTable({
    tab0 = data_sliders()
    tab1 = tab0 %>% filter(marked)
    data.frame(group = c('up','down','total'), 
               count = c(sum(tab1$log2FoldChange > 0),
                         sum(tab1$log2FoldChange < 0),
                         nrow(tab1))) 
  }, colnames = FALSE)
  
  output$sessionInfo <- renderText({
    paste(capture.output(sessionInfo()),collapse = "\n")
    })
}

shinyApp(ui, server)
