#!/usr/bin/env Rscript
# Manuscript figure: GO enrichment of the MGO-glycated proteins (ggplot2).
#
#   Rscript 06-analysis-go/fig_go.R
#
# Input:   go_top.csv, written by go_enrichment.py (top 22 g:Profiler terms of
#          10-500 genes)
# Outputs: fig_go.png, fig_go.pdf
#
# Made in Claude Science (October 2026) as part of figures_ggplot.R; split out
# in December 2026 so that everything about GO sits in this folder.

library(ggplot2); library(scales)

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

SRCPAL <- c("biological process" = "#2a78d6", "cellular component" = "#eb6834",
            "molecular function" = "#1baf7a", "Reactome pathway"   = "#a9a7a0")

go <- read.csv("go_top.csv", stringsAsFactors = FALSE)
go$translation <- tolower(as.character(go$translation)) %in% c("true", "1")
go <- go[order(go$neglog10p), ]
go$plain  <- factor(go$term, levels = go$term)
go$source <- factor(go$source, levels = names(SRCPAL))
ycol  <- ifelse(go$translation, "#0b0b0b", "#75746f")
yface <- ifelse(go$translation, "bold", "plain")

pB <- ggplot(go, aes(neglog10p, plain)) +
  geom_segment(aes(x = 0, xend = neglog10p, yend = plain),
               colour = "#e8e7e0", linewidth = .35) +
  geom_point(aes(colour = source, size = found)) +
  geom_label(aes(label = paste0(found, "/", term_size)), hjust = -0.16,
             size = 2.4, family = FONT, colour = "#8a8984", fill = "#fcfcfb",
             label.size = 0, label.padding = unit(0.9, "pt")) +
  scale_colour_manual(values = SRCPAL, name = NULL) +
  scale_size_continuous(range = c(1.9, 6.2), name = "proteins\nin term",
                        breaks = c(40, 60, 90)) +
  scale_x_continuous(limits = c(0, max(go$neglog10p) * 1.30),
                     breaks = c(0, 10, 20, 30), expand = expansion(mult = c(0, 0))) +
  labs(x = expression(-log[10]~"corrected "*italic(p)), y = NULL,
       title = "Translation dominates the glycated proteome",
       subtitle = paste0("Top 22 enriched terms for ", comma(go$n_proteins[1]), " proteins carrying an MGO adduct, pooled from five published datasets\n",
                         "(g:Profiler, g:SCS correction), restricted to terms of 10\u2013500 genes. Translation- and ribosome-related terms\n",
                         "are bold; numbers are proteins found / term size.")) +
  theme_minimal(base_size = 9, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#eeede7", linewidth = .35),
        axis.text.y = element_text(size = 8.1, colour = ycol, face = yface),
        axis.line.x = element_line(colour = "#b9b8ae", linewidth = .4),
        axis.ticks = element_blank(), plot.title.position = "plot",
        plot.title = element_text(size = 10.8, colour = "#0b0b0b", margin = margin(b = 2)),
        plot.subtitle = element_text(size = 8.1, colour = "#6b6a66",
                                     margin = margin(b = 10), lineheight = 1.3),
        legend.position = "right", legend.box = "vertical",
        legend.key.height = unit(11, "pt"),
        legend.text = element_text(size = 7.7), legend.title = element_text(size = 7.9),
        plot.margin = margin(6, 8, 4, 6))
ggsave("fig_go.png", pB, width = 9.0, height = 5.8, dpi = 300, bg = "#fcfcfb")
ggsave("fig_go.pdf", pB, width = 9.0, height = 5.8, device = cairo_pdf, bg = "#fcfcfb")
cat("wrote fig_go.png and fig_go.pdf\n")
