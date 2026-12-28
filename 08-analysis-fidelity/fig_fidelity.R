#!/usr/bin/env Rscript
# Manuscript figures: translation fidelity and Renilla output (ggplot2).
#
#   Rscript 08-analysis-fidelity/fig_fidelity.R
#
# Inputs:  wells.csv, effects.csv, rluc.csv, written by fidelity_analysis.py
# Outputs: fig_fidelity.png/.pdf, fig_rluc.png/.pdf
#
# Every number printed on a figure comes from those tables; none is typed here.
# Based on figures_ggplot.R (Claude Science, October 2026), palette option A.

library(ggplot2); library(scales)

# Work from this script's own folder, wherever it is called from.
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(self) == 1) setwd(dirname(normalizePath(self)))

# Roboto, as in the BioRender figure. Stop if it is missing, because R would
# substitute another font silently. Both formats are drawn with Cairo, which
# finds fonts by their real name; ggsave's default PNG device picks an unrelated
# font (KaTeX) on this machine and prints most letters as empty boxes.
FONT <- "Roboto"
stopifnot(any(grepl("Roboto-Regular", system2("fc-match", c("-f", "%{file}", FONT), stdout = TRUE))))

BLUE <- "#4878b8"; ORANGE <- "#eb6834"; BG <- "#fcfcfb"
INK <- "#0b0b0b"; MUTED <- "#6b6a66"

base <- theme_minimal(base_size = 9, base_family = FONT) +
  theme(panel.grid.minor = element_blank(),
        axis.line.x = element_line(colour = "#b9b8ae", linewidth = .4),
        axis.ticks = element_blank(), plot.title.position = "plot",
        plot.title = element_text(size = 10.6, colour = INK, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 8.1, colour = MUTED,
                                     margin = margin(b = 9), lineheight = 1.3),
        legend.position = "none", plot.margin = margin(6, 10, 4, 6))

save_both <- function(stem, p, w, h) {
  ggsave(paste0(stem, ".png"), p, width = w, height = h, dpi = 300, bg = BG,
         device = grDevices::png, type = "cairo")
  ggsave(paste0(stem, ".pdf"), p, width = w, height = h, device = cairo_pdf, bg = BG)
  cat("wrote", stem, "(.png, .pdf)\n")
}

# ---- Misreading, relative to the wild-type reporter -------------------------
LABEL <- c("near-cognate (CGC)"   = "near-cognate\nHis245>Arg (CGC)",
           "non-cognate (AGA)"    = "non-cognate\nHis245>Arg (AGA)",
           "read-through (D357X)" = "read-through\nAsp357>Stop")
TRT <- c("untreated", "koningic acid")

pts <- subset(read.csv("wells.csv"), construct != "wild-type")
eff <- read.csv("effects.csv")
pts$reporter  <- factor(LABEL[pts$construct], levels = LABEL)
eff$reporter  <- factor(LABEL[eff$construct], levels = LABEL)
pts$treatment <- factor(pts$treatment, levels = TRT)
means <- aggregate(rel_misreading ~ reporter + treatment, pts, mean)
means$x <- as.numeric(means$treatment)

eff$y   <- tapply(pts$rel_misreading, pts$reporter, max)[as.character(eff$reporter)] * 1.21
eff$lab <- sprintf("%.2f\u00d7  [%.2f, %.2f]", eff$fold, eff$ci_lo, eff$ci_hi)
expo    <- floor(log10(eff$p))
eff$sub <- ifelse(eff$p < .001,
                  sprintf("italic(p) == %.1f %%*%% 10^%d", eff$p / 10^expo, expo),
                  sprintf("italic(p) == '%.2f'", eff$p))

p1 <- ggplot(pts, aes(treatment, rel_misreading, colour = treatment)) +
  geom_segment(data = means, aes(x = x - .26, xend = x + .26, yend = rel_misreading),
               linewidth = .75) +
  geom_point(position = position_jitter(width = .085, height = 0, seed = 1),
             size = 1.9, shape = 21, fill = "white", stroke = .8) +
  geom_label(data = eff, aes(x = 1.5, y = y, label = lab), inherit.aes = FALSE,
             family = FONT, fontface = "bold", size = 2.85, colour = INK, vjust = 0,
             fill = BG, linewidth = 0, label.padding = unit(1.1, "pt")) +
  geom_label(data = eff, aes(x = 1.5, y = y, label = sub), inherit.aes = FALSE,
             family = FONT, size = 2.5, colour = MUTED, vjust = 1.5, parse = TRUE,
             fill = BG, linewidth = 0, label.padding = unit(1.1, "pt")) +
  facet_wrap(~reporter, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = setNames(c(BLUE, ORANGE), TRT)) +
  scale_y_continuous(labels = label_percent(accuracy = .01),
                     expand = expansion(mult = c(.14, .24))) +
  scale_x_discrete(labels = c("untreated", "koningic\nacid")) +
  labs(x = NULL, y = "misreading, relative to\nwild-type reporter",
       title = "Koningic acid lowers near-cognate misreading",
       subtitle = paste0(
         "Points are replicate wells of one transfection per construct (n = 4); bars are means. Misreading is the mutant\n",
         "reporter's Fluc/Rluc divided by the wild-type reporter's in the same condition. Fold change [95% CI] and p from\n",
         "the construct \u00d7 treatment interaction. Vertical scales differ between panels and do not start at zero.")) +
  base +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#e8e7e0", linewidth = .35),
        strip.text = element_text(size = 8.6, colour = INK, hjust = 0,
                                  margin = margin(b = 5)))
save_both("fig_fidelity", p1, 7.6, 3.5)

# ---- Renilla output ---------------------------------------------------------
rl <- read.csv("rluc.csv")
rl$kind <- ifelse(rl$construct == "pooled", "pooled", "construct")
rl$construct <- sub("^pooled$", "pooled (4 constructs)", rl$construct)
rl$construct <- factor(rl$construct, levels = rev(rl$construct))
pool <- rl[rl$kind == "pooled", ]
pct  <- function(x) sub("-", "\u2212", sprintf("%+.0f%%", 100 * (x - 1)))

p2 <- ggplot(rl, aes(fold, construct, colour = kind)) +
  geom_vline(xintercept = 1, colour = INK, linewidth = .45, linetype = "22") +
  geom_segment(aes(x = ci_lo, xend = ci_hi, yend = construct), linewidth = 1) +
  geom_point(aes(shape = kind, size = kind)) +
  scale_colour_manual(values = c(construct = BLUE, pooled = ORANGE)) +
  scale_shape_manual(values = c(construct = 16, pooled = 18)) +
  scale_size_manual(values = c(construct = 2.4, pooled = 4.2)) +
  scale_x_continuous(limits = c(.8, 1.22), breaks = c(.8, .9, 1, 1.1, 1.2),
                     labels = c("\u221220%", "\u221210%", "no change", "+10%", "+20%")) +
  labs(x = "Renilla output, koningic acid vs untreated (95% CI)", y = NULL,
       title = "Reporter output changes little under koningic acid",
       subtitle = sprintf(paste0(
         "Renilla signal, n = 4 replicate wells per group; intervals from t-tests on log signal.\n",
         "Pooled over the four constructs, the change is %s [%s, %s]."),
         pct(pool$fold), pct(pool$ci_lo), pct(pool$ci_hi))) +
  base +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#eeede7", linewidth = .35),
        axis.text.y = element_text(size = 8.4, colour = "#3b3a37"))
save_both("fig_rluc", p2, 6.4, 3.0)
