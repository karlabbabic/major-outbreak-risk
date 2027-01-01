# Shared presentation settings 
library(ggplot2)

PMO_COLOURS <- c(Analytic = "#EC4D53", ML = "#538F40", TM = "#45499D")
FIGURE_STYLE <- list(
  font_family = "Arial",
  axis_title_pt = 10,
  axis_text_pt = 8,
  title_pt = 11,
  annotation_pt = 8,
  tag_position = "topleft",
  tag_face = "bold",
  tag_left_pt = 8,
  inline_titles = TRUE,
  header_space_fraction = 0.4,
  reserve_blank_titles = TRUE,
  title_tag_gap_pt = 4,
  header_bottom_pt = 3,
  wide_width_mm = 160,
  stacked_panel_height_mm = 60,
  export_dpi = 600
)

register_figure_font <- function(font_family = FIGURE_STYLE$font_family) {
  if (.Platform$OS.type == "windows" && identical(font_family, "Arial")) {
    grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
  }
  invisible(font_family)
}
register_figure_font()

theme_figure <- function(font_family = FIGURE_STYLE$font_family) {
  base <- theme_minimal(base_size = FIGURE_STYLE$axis_title_pt,
                        base_family = font_family)
  title_margin <- calc_element("plot.title", base)$margin
  title_margin[3] <- grid::unit(FIGURE_STYLE$header_bottom_pt, "pt")
  result <- base +
    theme(
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = FIGURE_STYLE$axis_title_pt),
      axis.text = element_text(size = FIGURE_STYLE$axis_text_pt),
      legend.text = element_text(size = FIGURE_STYLE$axis_text_pt),
      legend.title = element_text(size = FIGURE_STYLE$axis_text_pt),
      plot.title = element_text(size = FIGURE_STYLE$title_pt, face = "plain",
                                margin = title_margin),
      plot.tag = element_text(size = FIGURE_STYLE$title_pt,
                              face = FIGURE_STYLE$tag_face,
                              margin = margin(l = FIGURE_STYLE$tag_left_pt, 
                                              unit = "pt")),
      plot.tag.position = FIGURE_STYLE$tag_position,
      legend.position = "none"
    )
  result
}
theme_figure_legend <- function() {
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.justification = "center",
        legend.key.width = grid::unit(4, "mm"),
        legend.key.height = grid::unit(3.5, "mm"),
        legend.spacing.x = grid::unit(1, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(2, "mm"))
}

element_inline_title <- S7::new_class(
  "element_inline_title", parent = ggplot2::element_text, package = NULL,
  properties = list(tag_style = S7::class_any, tag_label = S7::class_character,
                    space_fraction = S7::class_numeric, gap_pt = S7::class_numeric)
)
element_grob.element_inline_title <- function(element, label = "", ...) {
  props <- S7::props(element)
  tag_grob <- ggplot2::element_grob(props$tag_style, label = props$tag_label)
  tag_height <- grid::convertHeight(grid::grobHeight(tag_grob), "pt", valueOnly = TRUE)
  fields <- intersect(names(props), names(formals(ggplot2::element_text)))
  regular <- do.call(ggplot2::element_text, props[fields])
  title_margin <- regular$margin
  title_margin[1] <- grid::unit(-tag_height, "pt")
  title_margin[4] <- grid::unit(props$gap_pt, "pt")
  title_margin[3] <- title_margin[3] +
    grid::unit(tag_height * props$space_fraction, "pt")
  regular$margin <- title_margin
  regular$vjust <- props$tag_style$vjust
  ggplot2::element_grob(regular, label = label, ...)
}
registerS3method("element_grob", "element_inline_title", element_grob.element_inline_title,
                 envir = asNamespace("ggplot2"))

inline_figure_title <- function(plot) {
  tag <- plot$labels$tag
  title <- plot$labels$title
  if (!is.character(tag) || length(tag) != 1L || !nzchar(tag)) return(plot)
  # Untitled panels reserve the same title row as titled panels.
  if ((is.null(title) || identical(title, "")) && isTRUE(FIGURE_STYLE$reserve_blank_titles)) {
    plot <- plot + labs(title = " ")
    title <- " "
  }
  if (!FIGURE_STYLE$inline_titles || FIGURE_STYLE$tag_position != "topleft" ||
      !is.character(title) || length(title) != 1L || !nzchar(title)) return(plot)
  props <- S7::props(calc_element("plot.title", plot$theme))
  fields <- intersect(names(props), names(formals(ggplot2::element_text)))
  title_style <- do.call(element_inline_title, c(props[fields], list(
    tag_style = calc_element("plot.tag", plot$theme), tag_label = tag,
    space_fraction = FIGURE_STYLE$header_space_fraction,
    gap_pt = FIGURE_STYLE$title_tag_gap_pt)))
  plot + theme(plot.title.position = "plot", plot.title = title_style)
}

save_figure <- function(plot, filename, width, height, units = "mm",
                        font_family = FIGURE_STYLE$font_family,
                        dpi = FIGURE_STYLE$export_dpi) {
  register_figure_font(font_family)
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  extension <- tolower(tools::file_ext(filename))
  if (extension == "pdf") {
    ggsave(filename, plot = plot, width = width, height = height, units = units,
           device = grDevices::cairo_pdf, family = font_family, bg = "white")
  } else if (extension %in% c("tif", "tiff")) {
    ggsave(filename, plot = plot, width = width, height = height, units = units,
           device = grDevices::tiff, type = "cairo", compression = "lzw",
           dpi = dpi, bg = "white", family = font_family)
  } else {
    stop("Use a .pdf, .tif or .tiff filename.")
  }
  invisible(filename)
}
