# From the project root:
# shiny::runApp("figure/Figure_2/scripts/edit_Physaria_structure_pies.R", launch.browser = TRUE)
library(shiny)

map_name <- "plot_P_globosa_water_overlay_scatterpie_K02_K08.R"
map_path <- file.path("figure", "Figure_2", "scripts", map_name)
if (!file.exists(map_path)) map_path <- map_name
map_path <- normalizePath(map_path, mustWork = TRUE)
map_env <- new.env(parent = globalenv())
# Shiny can source this file from either the project root or figure/Figure_2/scripts.
map_env$commandArgs <- function(...) paste0("--file=", map_path)
old_options <- options(physaria.structure_pie_editor = TRUE)
tryCatch(sys.source(map_path, envir = map_env), finally = options(old_options))
ancestry_k2 <- with(map_env, read_top1_structure_population(repo_root, 2L, wen_lookup))
preview_dpi <- 100
preview_width <- map_env$figure_width * preview_dpi
preview_height <- map_env$figure_height * preview_dpi

ui <- fluidPage(
  titlePanel("Edit STRUCTURE K = 2 pie positions"),
  sidebarLayout(
    sidebarPanel(
      helpText("Drag a pie by its center. The label and connecting line follow."),
      actionButton("save", "Save positions", class = "btn-primary"),
      actionButton("reset", "Restore saved positions"),
      helpText("Saved positions apply to the K = 2–13 maps when you run the plotting scripts."),
      textOutput("status", container = function(...) tags$p(role = "status", ...))
    ),
    mainPanel(tags$div(
      style = "overflow: auto;",
      plotOutput("map", width = paste0(preview_width, "px"), height = paste0(preview_height, "px"))
    ))
  ),
  tags$head(tags$style(HTML("#map { touch-action: none; cursor: grab; } #map:active { cursor: grabbing; }"))),
  tags$script(HTML("
    (() => {
      let drag = null;
      function position(map, event) {
        const rect = map.getBoundingClientRect();
        return { x: (event.clientX - rect.left) / rect.width,
                 y: (event.clientY - rect.top) / rect.height };
      }
      document.addEventListener('pointerdown', event => {
        const map = event.target.closest('#map');
        if (!map || event.button !== 0 || !event.isPrimary) return;
        drag = { map, pointer: event.pointerId, start: position(map, event) };
        map.setPointerCapture(event.pointerId);
        event.preventDefault();
      });
      document.addEventListener('pointerup', event => {
        if (!drag || drag.pointer !== event.pointerId) return;
        const end = position(drag.map, event);
        Shiny.setInputValue('pie_drag', { start: drag.start, end }, { priority: 'event' });
        drag = null;
      });
      document.addEventListener('pointercancel', () => { drag = null; });
    })();
  "))
)

write_pie_offsets <- function(offsets, path) {
  temporary <- tempfile(tmpdir = dirname(path), fileext = ".csv")
  on.exit(unlink(temporary))
  readr::write_csv(offsets, temporary)
  if (!file.rename(temporary, path)) stop("Could not save the positions to ", path)
}

server <- function(input, output, session) {
  initial <- map_env$read_pie_offsets()
  saved <- reactiveVal(initial)
  offsets <- reactiveVal(initial)
  status <- reactiveVal("Drag a pie, then click Save positions.")
  geometry <- reactiveVal(NULL)
  output$status <- renderText(status())

  output$map <- renderPlot({
    plot <- map_env$build_structure_map(2L, offsets(), ancestry_k2)
    panel <- ggplot2::ggplot_build(plot)$layout$panel_params[[1L]]
    grid::grid.newpage()
    grid::grid.draw(ggplot2::ggplotGrob(plot))
    grid::grid.force()
    viewport <- grep("^panel\\.[0-9]", grid::grid.ls(print = FALSE)$name, value = TRUE)[1L]
    stopifnot(!is.na(viewport))
    grid::seekViewport(viewport)
    lower <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
    upper <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
    size <- grDevices::dev.size("in")
    geometry(list(left = lower$x / size[1L], right = upper$x / size[1L],
                  bottom = 1 - lower$y / size[2L], top = 1 - upper$y / size[2L],
                  x = panel$x_range, y = panel$y_range))
    grid::upViewport(0)
  }, width = preview_width, height = preview_height, res = preview_dpi)

  observeEvent(input$pie_drag, {
    bounds <- req(geometry())
    to_map <- function(point) {
      c(bounds$x[1L] + (point$x - bounds$left) / (bounds$right - bounds$left) * diff(bounds$x),
        bounds$y[2L] - (point$y - bounds$top) / (bounds$bottom - bounds$top) * diff(bounds$y))
    }
    start <- to_map(input$pie_drag$start)
    end <- to_map(input$pie_drag$end)
    req(length(start) == 2L, length(end) == 2L, all(is.finite(c(start, end))))

    current <- offsets()
    sites <- map_env$structure_map_points(2L, current, ancestry_k2)
    distance <- sqrt((sites$X_offset - start[1L])^2 + (sites$Y_offset - start[2L])^2)
    radius <- sites$pie_radius
    nearest <- which.min(distance / radius)
    if (distance[nearest] > radius[nearest]) return()
    center <- c(sites$X_offset[nearest], sites$Y_offset[nearest]) + end - start
    if (center[1L] < bounds$x[1L] || center[1L] > bounds$x[2L] ||
        center[2L] < bounds$y[1L] || center[2L] > bounds$y[2L]) {
      status("Keep the pie center inside the map.")
      return()
    }
    i <- match(sites$population_code[nearest], current$population_code)
    current$dx[i] <- center[1L] - sites$X[nearest]
    current$dy[i] <- center[2L] - sites$Y[nearest]
    offsets(current)
    status(paste("Moved", sites$point_id[nearest], "(unsaved)."))
  })

  observeEvent(input$reset, {
    tryCatch({
      saved(map_env$read_pie_offsets())
      offsets(saved())
      status("Restored saved positions.")
    }, error = function(e) status(conditionMessage(e)))
  })

  observeEvent(input$save, {
    tryCatch({
      if (!identical(map_env$read_pie_offsets(), saved())) {
        stop("Positions changed on disk. Restore saved positions before editing again.")
      }
      write_pie_offsets(offsets(), map_env$offset_file)
      saved(map_env$read_pie_offsets())
      offsets(saved())
      status(paste("Saved to", basename(map_env$offset_file)))
    }, error = function(e) status(conditionMessage(e)))
  })
}

shinyApp(ui, server)
