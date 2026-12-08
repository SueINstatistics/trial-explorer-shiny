# Trial Explorer -- CDISC pilot study (xanomeline in mild-moderate Alzheimer's)
# shiny + bslib + plotly
# data: ADaM from phuse-scripts / cdiscpilot01, see R/prep_data.R

library(shiny)
library(bslib)
library(dplyr)
library(plotly)
library(survival)
library(DT)

source("R/helpers.R")

if (!file.exists("data/adam.rds")) source("scripts/prep_data.R")
adam <- readRDS("data/adam.rds")
ADSL <- adam$adsl; ADAE <- adam$adae; ADTTE <- adam$adtte
ADAS <- adam$adas   # precomputed in scripts/prep_data.R (MI is too slow to run in the browser)
ARMS <- levels(ADSL$TRT01A)

thm <- bs_theme(version = 5, bg = "#FBFAF7", fg = "#1F2430", primary = "#C03A51",
                base_font = font_google("Inter", local = FALSE), heading_font = font_google("Inter", local = FALSE),
                "border-radius" = "0.6rem")
# font_google needs internet. if offline just comment the font lines out ^

plotly_clean <- function(p) {
  p %>% layout(paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
               font = list(family = "Inter, sans-serif", size = 12),
               legend = list(orientation = "h", y = 1.08)) %>%
    config(displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d"))
}

ui <- page_navbar(
  title = "Trial Explorer",
  fillable = FALSE,   # let plots keep their own heights, the fill layout squashed the heatmap
  theme = thm,
  sidebar = sidebar(
    width = 270,
    h6("Population filters"),
    checkboxGroupInput("arms", "Treatment arms", ARMS, selected = ARMS),
    checkboxGroupInput("sex", "Sex", c("F", "M"), selected = c("F", "M"), inline = TRUE),
    checkboxGroupInput("agegr", "Age group", levels(ADSL$AGEGR1), selected = levels(ADSL$AGEGR1), inline = TRUE),
    selectInput("race", "Race", c("All", sort(unique(ADSL$RACE))), "All"),
    hr(),
    helpText("Safety population, treatment-emergent AEs. Source: CDISC SDTM/ADaM pilot (cdiscpilot01).")
  ),

  nav_panel("Overview",
    layout_columns(
      fill = FALSE,
      value_box("Subjects", textOutput("vb_n"), theme = "light"),
      value_box("Completed wk 24", textOutput("vb_comp"), theme = "light"),
      value_box("Any TEAE", textOutput("vb_ae"), theme = "light"),
      value_box("Serious AE events", textOutput("vb_sae"), theme = "light")
    ),
    layout_columns(
      col_widths = c(7, 5),
      card(card_header("Demographics & baseline",
                       downloadButton("dl_demog", "CSV", class = "btn-sm float-end")),
           DTOutput("demog"), full_screen = TRUE),
      card(card_header("Age at baseline"), plotlyOutput("age_plot"), full_screen = TRUE)
    ),
    card(card_header("Disposition"), plotlyOutput("dispo", height = "280px"), full_screen = TRUE)
  ),

  nav_panel("Adverse events",
    layout_columns(
      fill = FALSE, col_widths = c(3, 3, 3, 3),
      selectInput("ae_trt", "Compare vs placebo", ARMS[-1], selected = "Xanomeline High Dose"),
      sliderInput("ae_top", "Top N preferred terms", 5, 30, 15, step = 1),
      tagList(
        selectInput("ae_sev", "Severity", c("All", sev_levels), "All"),
        radioButtons("ae_sev_mode", NULL, inline = TRUE,
                     c("Worst per subject" = "worst", "Any event" = "any"))
      ),
      tagList(
        checkboxInput("ae_fdr", "Volcano: FDR-adjusted p (BH)", FALSE),
        downloadButton("dl_ae", "AE table (CSV)", class = "btn-sm")
      )
    ),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Butterfly: % subjects with AE"), plotlyOutput("butterfly", height = "560px"), full_screen = TRUE),
      card(card_header("Volcano: risk difference vs placebo"), plotlyOutput("volcano", height = "560px"), full_screen = TRUE)
    ),
    card(card_header("System organ class x arm (% subjects)"), plotlyOutput("soc_heat", height = "720px"), full_screen = TRUE)
  ),

  nav_panel("Time to event",
    layout_columns(
      col_widths = c(8, 4),
      card(card_header("Time to first dermatologic event (KM)"),
           checkboxInput("km_ci", "Show 95% CI", TRUE),
           plotlyOutput("km", height = "480px"),
           p(class = "small fw-semibold mb-1 mt-2", "Number at risk"),
           tableOutput("km_risk"), full_screen = TRUE),
      card(card_header("Summary"), tableOutput("km_tab"),
           p(class = "text-muted small", "HR from Cox model vs placebo, unadjusted. Median = NA when < 50% had an event."),
           textOutput("km_logrank"))
    )
  ),

  nav_panel("Missing data",
    p(class = "text-muted small mt-2",
      "ADAS-Cog (11) change from baseline at week 24, efficacy population. The CSR used LOCF, but a lot of ",
      "xanomeline pts dropped out early (mostly skin AEs), so this page checks if the conclusion depends on that choice. ",
      "Results are precomputed on the full population, the sidebar filters dont apply here."),
    layout_columns(
      col_widths = c(5, 7),
      card(card_header("Who is still observed"), plotlyOutput("md_obs", height = "340px"), full_screen = TRUE),
      card(card_header("Mean change by dropout pattern"), plotlyOutput("md_traj", height = "340px"), full_screen = TRUE)
    ),
    layout_columns(
      col_widths = c(7, 5),
      card(card_header("Week 24 difference vs placebo, by method"),
           plotlyOutput("md_forest", height = "420px"), full_screen = TRUE),
      card(card_header("What the methods assume"),
           tags$ul(class = "small",
             tags$li(tags$b("LOCF:"), " carry the last score forward. treats a dropout as if they froze, which in a progressive disease flatters whoever drops out most."),
             tags$li(tags$b("MMRM / MI MAR:"), " dropouts would have kept following the trajectory of similar pts still on their arm."),
             tags$li(tags$b("J2R (jump to reference):"), " after dropout they look like placebo pts straight away."),
             tags$li(tags$b("CR (copy reference):"), " their whole profile is modelled as placebo, so the earlier benefit is undone too."),
             tags$li(tags$b("CIR (copy increments):"), " they keep the gap they had at their last visit, then progress like placebo.")
           ),
           p(class = "small text-muted", "MI = 100 imputations, approx bayesian draws from the MMRM, pooled with Rubin's rules. ",
             "Reference-based Rubin variance is known to be a bit conservative. ",
             "Hand-rolled (nlme) since rbmi doesnt run in webR, see scripts/missing_data.R."),
           p(class = "small text-muted mb-0", "Refs: ",
             tags$a("ICH E9(R1)", href = "https://database.ich.org/sites/default/files/E9-R1_Step4_Guideline_2019_1203.pdf", target = "_blank"), " · ",
             tags$a("EMA 2010", href = "https://www.ema.europa.eu/en/missing-data-confirmatory-clinical-trials-scientific-guideline", target = "_blank"), " · ",
             tags$a("Carpenter et al. 2013", href = "https://doi.org/10.1080/10543406.2013.834911", target = "_blank"), " · ",
             tags$a("Cro et al. 2020", href = "https://doi.org/10.1002/sim.8569", target = "_blank"), " · ",
             tags$a("Bartlett 2023", href = "https://doi.org/10.1080/19466315.2021.1983455", target = "_blank")))
    ),
    card(card_header("Tipping point (delta adjustment on MI MAR)"),
         layout_columns(
           col_widths = c(3, 9),
           tagList(
             selectInput("md_arm", "Active arm", ARMS[-1], selected = "Xanomeline High Dose"),
             p(class = "small text-muted", "Imputed week 24 values get shifted by delta. Higher ADAS-Cog = worse, ",
               "so a negative delta on the drug arm means dropouts did better than MAR predicts.")
           ),
           tagList(plotlyOutput("md_tip", height = "380px"),
                   div(class = "alert alert-light small mt-2 mb-0", textOutput("md_tip_txt")))
         ), full_screen = TRUE)
  ),

  nav_spacer(),
  nav_item(tags$a("Data source", href = "https://github.com/phuse-org/phuse-scripts", target = "_blank"))
)


server <- function(input, output, session) {

  adsl_f <- reactive({
    d <- ADSL %>% filter(TRT01A %in% input$arms, SEX %in% input$sex, AGEGR1 %in% input$agegr)
    if (input$race != "All") d <- d %>% filter(RACE == input$race)
    validate(need(nrow(d) > 0, "No subjects match the filters"))
    d %>% mutate(TRT01A = droplevels(TRT01A))
  })
  adae_f <- reactive({
    d <- ADAE %>% filter(USUBJID %in% adsl_f()$USUBJID)
    filter_severity(d, input$ae_sev, input$ae_sev_mode)
  })

  ## value boxes
  output$vb_n <- renderText(nrow(adsl_f()))
  output$vb_comp <- renderText(sprintf("%.0f%%", 100 * mean(adsl_f()$COMP24FL == "Y")))
  output$vb_ae <- renderText({
    n <- n_distinct(adae_f()$USUBJID)
    sprintf("%d (%.0f%%)", n, 100 * n / nrow(adsl_f()))
  })
  output$vb_sae <- renderText(sum(adae_f()$AESER == "Y"))

  ## overview
  output$demog <- renderDT({
    datatable(demog_table(adsl_f()), rownames = FALSE, options = list(dom = "t", pageLength = 50, ordering = FALSE),
              class = "compact stripe")
  })

  output$dl_demog <- downloadHandler(
    filename = function() "demographics.csv",
    content = function(f) write.csv(demog_table(adsl_f()), f, row.names = FALSE)
  )

  output$age_plot <- renderPlotly({
    d <- adsl_f()
    p <- plot_ly()
    for (a in levels(d$TRT01A)) {
      x <- d$AGE[d$TRT01A == a]
      p <- p %>% add_trace(type = "violin", y = x, x = short_arm[a], name = a, box = list(visible = TRUE),
                           meanline = list(visible = TRUE), points = "all", jitter = 0.35, pointpos = 0,
                           marker = list(size = 4, opacity = 0.5, color = arm_cols[a]), line = list(color = arm_cols[a]),
                           fillcolor = adjustcolor(arm_cols[a], 0.35), hoverinfo = "y")
    }
    p %>% layout(showlegend = FALSE, yaxis = list(title = "Age (years)"),
                 xaxis = list(title = "", categoryorder = "array", categoryarray = unname(short_arm))) %>% plotly_clean()
  })

  output$dispo <- renderPlotly({
    d <- adsl_f() %>% count(TRT01A, DCDECOD) %>% group_by(TRT01A) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
    # completed first, then by overall freq
    lv <- d %>% group_by(DCDECOD) %>% summarise(n = sum(n)) %>% arrange(DCDECOD != "Completed", desc(n)) %>% pull(DCDECOD)
    d$DCDECOD <- factor(d$DCDECOD, levels = lv)
    pal <- c("#2A9D8F", colorRampPalette(c("#E9C46A", "#E76F51", "#6D597A", "#B5B5B5"))(length(lv) - 1))
    plot_ly(d, y = ~TRT01A, x = ~pct, color = ~DCDECOD, colors = pal, type = "bar", orientation = "h",
            text = ~paste0(DCDECOD, ": ", n, " (", round(pct), "%)"), hoverinfo = "text", textposition = "none") %>%
      layout(barmode = "stack", xaxis = list(title = "% of subjects", ticksuffix = "%"), yaxis = list(title = "")) %>%
      plotly_clean() %>%
      layout(legend = list(orientation = "v", x = 1.02, y = 1, font = list(size = 11)))  # top legend overlapped the bars
  })

  ## AEs
  ae_cmp <- reactive({
    validate(need(all(c("Placebo", input$ae_trt) %in% adsl_f()$TRT01A), "Need placebo + the compared arm in the filter"))
    ae_compare(adae_f(), adsl_f(), input$ae_trt)
  })

  output$dl_ae <- downloadHandler(
    filename = function() paste0("ae_", gsub(" ", "_", tolower(input$ae_trt)), "_vs_placebo.csv"),
    content = function(f) {
      d <- ae_cmp() %>% arrange(pval) %>%
        transmute(SOC = AEBODSYS, PT = AEDECOD, n_trt = a, pct_trt = round(100 * p_trt, 1),
                  n_pbo = b, pct_pbo = round(100 * p_ref, 1), risk_diff_pts = round(100 * rd, 1),
                  fisher_p = signif(pval, 3), bh_q = signif(qval, 3))
      write.csv(d, f, row.names = FALSE)
    }
  )

  output$butterfly <- renderPlotly({
    d <- ae_cmp() %>% arrange(desc(p_trt + p_ref)) %>% head(input$ae_top)
    tk <- butterfly_ticks(100 * max(c(d$p_trt, d$p_ref), 0))
    d$AEDECOD <- factor(d$AEDECOD, levels = rev(d$AEDECOD))
    plot_ly(d, y = ~AEDECOD) %>%
      add_bars(x = ~-100 * p_ref, name = "Placebo", marker = list(color = arm_cols["Placebo"]),
               text = ~sprintf("Placebo: %d (%.1f%%)", b, 100 * p_ref), hoverinfo = "text", textposition = "none") %>%
      add_bars(x = ~100 * p_trt, name = input$ae_trt, marker = list(color = arm_cols[input$ae_trt]),
               text = ~sprintf("%s: %d (%.1f%%)", short_arm[input$ae_trt], a, 100 * p_trt), hoverinfo = "text",
               textposition = "none") %>%
      layout(barmode = "relative", bargap = 0.25,
             xaxis = list(title = "% subjects", tickvals = tk$tickvals, ticktext = tk$ticktext, range = tk$range,
                          zeroline = TRUE, zerolinecolor = "#555"),
             yaxis = list(title = "")) %>%
      plotly_clean()
  })

  output$volcano <- renderPlotly({
    d <- ae_cmp() %>% filter(n_tot >= 2)
    d$p_use <- if (isTRUE(input$ae_fdr)) d$qval else d$pval
    d$lp <- -log10(d$p_use)
    d$sig <- d$p_use < 0.05
    plot_ly(d, x = ~100 * rd, y = ~lp, type = "scatter", mode = "markers",
            color = ~AEBODSYS, colors = colorRampPalette(c("#2A9D8F", "#E9C46A", "#F4A261", "#C03A51", "#6D597A", "#457B9D"))(n_distinct(d$AEBODSYS)),
            size = ~n_tot, sizes = c(12, 70),
            marker = list(opacity = 0.8),
            text = ~sprintf("<b>%s</b><br>%s<br>%s: %.1f%% | PBO: %.1f%%<br>RD = %.1f pts, p = %.3g, q (BH) = %.3g",
                            AEDECOD, AEBODSYS, short_arm[input$ae_trt], 100 * p_trt, 100 * p_ref, 100 * rd, pval, qval),
            hoverinfo = "text") %>%
      add_annotations(data = d %>% filter(sig) %>% arrange(pval) %>% head(8),
                      x = ~100 * rd, y = ~lp, text = ~AEDECOD, showarrow = TRUE, arrowsize = 0.5, ax = 25, ay = -25,
                      font = list(size = 11)) %>%
      layout(xaxis = list(title = "Risk difference vs placebo (% points)", zeroline = TRUE),
             yaxis = list(title = if (isTRUE(input$ae_fdr)) "-log10(BH q)" else "-log10(Fisher p)"),
             shapes = list(list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = -log10(0.05), y1 = -log10(0.05),
                                line = list(dash = "dot", color = "#999"))),
             showlegend = FALSE) %>%
      plotly_clean()
  })

  output$soc_heat <- renderPlotly({
    N <- table(adsl_f()$TRT01A)
    d <- adae_f() %>% distinct(USUBJID, TRTA, AEBODSYS) %>% count(AEBODSYS, TRTA) %>%
      mutate(pct = 100 * n / as.numeric(N[as.character(TRTA)]))
    ord <- d %>% group_by(AEBODSYS) %>% summarise(t = sum(n)) %>% arrange(t) %>% pull(AEBODSYS)
    m <- tidyr::pivot_wider(d %>% select(-n), names_from = TRTA, values_from = pct, values_fill = 0)
    m <- m[match(ord, m$AEBODSYS), ]
    z <- as.matrix(m[, intersect(levels(adsl_f()$TRT01A), names(m))])
    plot_ly(x = short_arm[colnames(z)], y = m$AEBODSYS, z = z, type = "heatmap",
            colors = colorRamp(c("#FBFAF7", "#F2A65A", "#C03A51", "#5B1A2B")),
            text = round(z, 1), texttemplate = "%{text}%", hovertemplate = "%{y}<br>%{x}: %{z:.1f}%<extra></extra>") %>%
      layout(xaxis = list(title = "", side = "top"), yaxis = list(title = "", dtick = 1, tickfont = list(size = 11)),
             margin = list(l = 10)) %>%
      plotly_clean()
  })

  ## TTE
  tte_f <- reactive({
    ADTTE %>% filter(USUBJID %in% adsl_f()$USUBJID) %>% mutate(TRTA = droplevels(TRTA))
  })

  output$km <- renderPlotly({
    d <- tte_f()
    fit <- survfit(Surv(AVAL, 1 - CNSR) ~ TRTA, data = d)
    kd <- km_long(fit)
    p <- plot_ly()
    for (a in unique(kd$arm)) {
      k <- kd[kd$arm == a, ]
      if (input$km_ci) {
        p <- p %>% add_ribbons(x = k$time, ymin = k$lo, ymax = k$hi, line = list(shape = "hv", width = 0),
                               fillcolor = adjustcolor(arm_cols[a], 0.15), showlegend = FALSE, hoverinfo = "none")
      }
      p <- p %>% add_lines(x = k$time, y = k$surv, name = a, line = list(shape = "hv", color = arm_cols[a], width = 3),
                           text = sprintf("%s<br>Day %d: %.1f%%<br>at risk: %s", a, k$time, 100 * k$surv, k$nrisk),
                           hoverinfo = "text")
      cz <- k[k$ncens > 0, ]
      p <- p %>% add_markers(x = cz$time, y = cz$surv, marker = list(symbol = "line-ns-open", size = 8, color = arm_cols[a]),
                             showlegend = FALSE, hoverinfo = "none")
    }
    p %>% layout(xaxis = list(title = "Days since first dose"), yaxis = list(title = "Event-free probability", range = c(0, 1.02),
                 tickformat = ".0%")) %>% plotly_clean()
  })

  output$km_tab <- renderTable({
    d <- tte_f()
    fit <- survfit(Surv(AVAL, 1 - CNSR) ~ TRTA, data = d)
    tb <- summary(fit)$table
    if (is.null(dim(tb))) tb <- t(tb)
    out <- data.frame(Arm = short_arm[sub("TRTA=", "", rownames(tb))], N = tb[, "n.max"], Events = tb[, "events"],
                      `Median (d)` = tb[, "median"], check.names = FALSE)
    out$`HR vs PBO` <- unname(cox_hr_vs_placebo(d)[sub("TRTA=", "", rownames(tb))])
    out
  }, striped = TRUE, digits = 0)

  output$km_risk <- renderTable({
    fit <- survfit(Surv(AVAL, 1 - CNSR) ~ TRTA, data = tte_f())
    rt <- risk_table(fit, seq(0, 200, 25))
    rt$arm <- short_arm[rt$arm]
    names(rt)[1] <- "Day"
    rt
  }, striped = TRUE, digits = 0, spacing = "xs")

  output$km_logrank <- renderText({
    d <- tte_f()
    if (nlevels(d$TRTA) < 2) return("")
    lr <- survdiff(Surv(AVAL, 1 - CNSR) ~ TRTA, data = d)
    p <- pchisq(lr$chisq, df = length(lr$n) - 1, lower.tail = FALSE)
    if (p < 1e-4) "Log-rank p < 0.0001" else sprintf("Log-rank p = %.2g", p)
  })

  ## missing data (all precomputed, just plotting here)
  output$md_obs <- renderPlotly({
    no <- ADAS$n_obs; nr <- ADAS$n_rand
    p <- plot_ly()
    for (a in names(nr)) {
      pct <- 100 * no[, a] / nr[[a]]
      p <- p %>% add_bars(x = rownames(no), y = pct, name = short_arm[[a]], marker = list(color = arm_cols[a]),
                          text = sprintf("%s, %s: %d/%d (%.0f%%)", short_arm[[a]], rownames(no), no[, a], nr[[a]], pct),
                          hoverinfo = "text", textposition = "none")
    }
    p %>% layout(barmode = "group", yaxis = list(title = "% with an observed score", range = c(0, 105)),
                 xaxis = list(title = "", categoryorder = "array", categoryarray = rownames(no))) %>% plotly_clean()
  })

  output$md_traj <- renderPlotly({
    tr <- ADAS$traj
    pat_dash <- c("Wk 8 only" = "dot", "Through wk 16" = "dash", "Completed wk 24" = "solid")
    plots <- lapply(levels(tr$TRTP), function(a) {
      x <- tr[tr$TRTP == a, ]
      p <- plot_ly()
      for (pt in levels(tr$pattern)) {
        y <- x[x$pattern == pt, ]
        if (!nrow(y)) next
        p <- p %>% add_trace(type = "scatter", mode = "lines+markers", marker = list(color = arm_cols[a], size = 7),
                             x = sub("Week ", "Wk ", as.character(y$AVISIT)), y = y$mean, name = pt, legendgroup = pt,
                             showlegend = a == levels(tr$TRTP)[1],
                             line = list(color = arm_cols[a], dash = pat_dash[[pt]], width = 2.5),
                             text = sprintf("%s, %s<br>%s: mean %.1f (n=%d)", short_arm[[a]], pt, y$AVISIT, y$mean, y$n),
                             hoverinfo = "text")
      }
      p %>% layout(xaxis = list(categoryorder = "array", categoryarray = c("Wk 8", "Wk 16", "Wk 24")))
    })
    # panel labels by hand, subplot() doesnt do facet titles
    labs <- lapply(seq_along(levels(tr$TRTP)), function(i)
      list(text = short_arm[[levels(tr$TRTP)[i]]], x = (2 * i - 1) / 6, y = 1.02, xref = "paper", yref = "paper",
           showarrow = FALSE, font = list(size = 12), xanchor = "center", yanchor = "bottom"))
    subplot(plots, nrows = 1, shareY = TRUE, margin = 0.03) %>%
      layout(yaxis = list(title = "Mean change (higher = worse)"), annotations = labs) %>%
      plotly_clean() %>% layout(legend = list(orientation = "h", y = -0.15))
  })

  output$md_forest <- renderPlotly({
    e <- ADAS$est
    lv <- rev(unique(e$method))
    p <- plot_ly()
    for (a in ARMS[-1]) {
      x <- e[e$arm == a, ]
      off <- ifelse(a == ARMS[2], 0.15, -0.15)
      p <- p %>% add_markers(x = x$est, y = match(x$method, lv) + off, name = short_arm[[a]],
                             marker = list(color = arm_cols[a], size = 9),
                             error_x = list(type = "data", symmetric = FALSE, array = x$hi - x$est,
                                            arrayminus = x$est - x$lo, color = arm_cols[a]),
                             text = sprintf("%s, %s<br>%.2f (%.2f to %.2f), p = %.3f", x$method, short_arm[[a]],
                                            x$est, x$lo, x$hi, x$p), hoverinfo = "text")
    }
    p %>% layout(shapes = list(list(type = "line", x0 = 0, x1 = 0, y0 = 0.5, y1 = length(lv) + 0.5,
                                    line = list(color = "#999", dash = "dot"))),
                 yaxis = list(title = "", tickvals = seq_along(lv), ticktext = lv),
                 xaxis = list(title = "Difference vs placebo (negative = drug better)")) %>% plotly_clean()
  })

  output$md_tip <- renderPlotly({
    tg <- ADAS$tipping[ADAS$tipping$arm == input$md_arm, ]
    dA <- sort(unique(tg$dA)); dP <- sort(unique(tg$dP))
    z <- outer(dP, dA, Vectorize(function(p, a) tg$p[tg$dP == p & tg$dA == a]))
    est <- outer(dP, dA, Vectorize(function(p, a) tg$est[tg$dP == p & tg$dA == a]))
    # log p so the 0.05 edge stands out, cap at 1e-4
    plot_ly(x = dA, y = dP, z = -log10(pmax(z, 1e-4)), type = "heatmap",
            colorscale = list(c(0, "#F4F1EA"), c(0.325, "#F4F1EA"), c(0.326, "#F2A65A"), c(1, "#C03A51")),
            zmin = 0, zmax = 4,
            text = matrix(sprintf("delta drug %+g, delta pbo %+g<br>diff %.2f, p = %.3f", rep(dA, each = length(dP)),
                                  rep(dP, length(dA)), est, z), nrow = length(dP)), hoverinfo = "text",
            colorbar = list(title = "-log10 p", tickvals = c(0, 1.3, 2, 3, 4), ticktext = c("1", "0.05", "0.01", "0.001", "<1e-4"))) %>%
      layout(xaxis = list(title = "Delta on drug-arm dropouts", dtick = 1),
             yaxis = list(title = "Delta on placebo dropouts", dtick = 2)) %>% plotly_clean()
  })

  output$md_tip_txt <- renderText(ADAS$tip_txt[[input$md_arm]])
}

shinyApp(ui, server)
