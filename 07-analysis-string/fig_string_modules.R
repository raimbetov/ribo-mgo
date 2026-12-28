#!/usr/bin/env Rscript
# Manuscript figure: connectivity of the STRING modules (ggplot2).
#
#   Rscript 07-analysis-string/fig_string_modules.R
#
# Input:   string_modules.csv, written by string_network.py
# Outputs: fig_string_modules.png, fig_string_modules.pdf
#
# Replaces the force-directed network in the main text. The ribosomal module is
# not the densest one: the proteasome module is proportionally denser, but small.
# What singles the ribosomal module out is connectivity per protein and its share
# of the network, so this plots those directly.
#
# Made in Claude Science (October 2026) as part of figures_ggplot.R; split out in
# December 2026 so that everything about STRING sits in this folder.

library(ggplot2); library(ggrepel); library(scales)

# Work from this script's own folder, wherever it is called from.
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(self) == 1) setwd(dirname(normalizePath(self)))

# Name the font by file: R's generic "sans" can resolve to an unrelated font
# (KaTeX, December 2026), which prints most letters as empty boxes.
FONT <- ""
NOTO <- "/usr/share/fonts/truetype/noto/NotoSans-"
if (file.exists(paste0(NOTO, "Regular.ttf"))) {
  FONT <- "FigureSans"
  systemfonts::register_font(FONT,
    plain = paste0(NOTO, "Regular.ttf"), bold = paste0(NOTO, "Bold.ttf"),
    italic = paste0(NOTO, "Italic.ttf"), bolditalic = paste0(NOTO, "BoldItalic.ttf"))
}

mod <- read.csv("string_modules.csv", stringsAsFactors = FALSE)
mod$is_ribo <- tolower(as.character(mod$is_ribo)) %in% c("true", "1")
mod$col <- ifelse(mod$is_ribo, "#eb6834", "#9b9a94")

COUNT <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine",
           "ten", "eleven", "twelve")
rib  <- mod[mod$is_ribo, ]
prot <- mod[mod$label == "proteasome complex", ]
# The title and subtitle claim these; stop if new data no longer support them.
stopifnot(nrow(rib) == 1, nrow(prot) == 1, prot$density > rib$density,
          rib$mean_internal_degree > 2 * max(mod$mean_internal_degree[!mod$is_ribo]))

pC <- ggplot(mod, aes(n, mean_internal_degree)) +
  geom_point(aes(size = internal_edges), colour = mod$col, alpha = .95) +
  geom_text_repel(aes(label = label, fontface = ifelse(is_ribo, "bold", "plain")),
                  size = 2.8, family = FONT, colour = ifelse(mod$is_ribo, "#0b0b0b", "#6b6a66"),
                  seed = 4, box.padding = .5, min.segment.length = .25,
                  segment.colour = "#cfcec6",
                  bg.colour = "#fcfcfb", bg.r = 0.14) +
  scale_size_continuous(range = c(2.2, 9), name = "interactions\nwithin module",
                        breaks = c(200, 1000, 2500),
                        labels = c("200", "1,000", "2,500")) +
  scale_x_continuous(limits = c(0, 215), breaks = seq(0, 200, 50),
                     expand = expansion(mult = c(.02, .02))) +
  scale_y_continuous(limits = c(0, 56), breaks = seq(0, 50, 10),
                     expand = expansion(mult = c(.02, .06))) +
  labs(x = "proteins in module",
       y = "mean interactions per protein,\nwithin its own module",
       title = "The ribosomal module is the only one that is both large and densely wired",
       subtitle = paste0("The ", comma(mod$n_proteins[1]), " glycated proteins partition into ", mod$n_modules[1],
                         " STRING modules (Louvain, Q = ", sprintf("%.2f", mod$modularity[1]), "); the ", COUNT[nrow(mod)], " with 15 or more are shown.\n",
                         "The proteasome module is proportionally denser but holds ", prot$n, " proteins; the ribosomal module holds ", rib$n,
                         " averaging ", round(rib$mean_internal_degree), "\n",
                         "high-confidence partners each, and accounts for ", round(100 * rib$internal_edges / mod$total_edges[1]),
                         "% of all interactions in the network.")) +
  theme_minimal(base_size = 9, base_family = FONT) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#eeede7", linewidth = .35),
        axis.line = element_line(colour = "#b9b8ae", linewidth = .4),
        axis.ticks = element_blank(), plot.title.position = "plot",
        plot.title = element_text(size = 10.6, colour = "#0b0b0b", margin = margin(b = 2)),
        plot.subtitle = element_text(size = 8.1, colour = "#6b6a66",
                                     margin = margin(b = 10), lineheight = 1.3),
        legend.position = "inside", legend.position.inside = c(.88, .60),
        legend.background = element_blank(), legend.key.height = unit(13, "pt"),
        legend.text = element_text(size = 7.6), legend.title = element_text(size = 7.8),
        plot.margin = margin(6, 8, 4, 6))
ggsave("fig_string_modules.png", pC, width = 8.0, height = 5.0, dpi = 300, bg = "#fcfcfb")
ggsave("fig_string_modules.pdf", pC, width = 8.0, height = 5.0, device = cairo_pdf, bg = "#fcfcfb")
cat("wrote fig_string_modules.png and .pdf\n")
