# ==============================================================
# Shared blood DNA methylation signatures of comorbid disorders - five-disorder panel
# Step 59: manuscript figure of the spike-in validation (step 58)
#
# Reads the tables of step 58 and draws the figure in the style of the other manuscript figures
# (step 53): 170 mm wide, Arial, PDF and 600 dpi TIFF. No statistic is computed here except the
# theoretical curve, pnorm(shift - qnorm(0.95)), which is the detection rate expected under the normal
# approximation when the concordance is shifted by 'shift' null standard deviations.
#
#   a  detection rate against the shift of the concordance produced by the spike, for each of the 45
#      cohort pairings (grey) and pooled over pairings (coloured points), with the theoretical curve
#   b  detection limit obtained from the spike-in (concordance at which 80% of the replicates were
#      detected) against the detection limit of step 46 (normal approximation)
#
# Output: output/53_figures/Fig7.pdf, Fig7.tiff, source_data_Fig7a.csv, source_data_Fig7b.csv
#
# Environment: Windows + RStudio. A few seconds
# Location: <project root>/scripts/59_figure_spikein.R
# ==============================================================

PROJ_ROOT <- "C:/blood_methylation_project"
SCRIPT_NAME <- "59_figure_spikein"

IN_DIR  <- file.path(PROJ_ROOT, "output", "58_spikein")
OUT_DIR <- file.path(PROJ_ROOT, "output", "53_figures")
if (!dir.exists(OUT_DIR)) stop("Directory not found: ", OUT_DIR)

source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
log_start(SCRIPT_NAME, proj_root = PROJ_ROOT)
suppressPackageStartupMessages({ library(ggplot2); library(grid) })

FONT <- "Arial"
ALPHA <- 0.05; POWER_TARGET <- 0.80
OI <- c(blue = "#0072B2", verm = "#D55E00")
theme_ms <- function() {
  theme_classic(base_size = 7, base_family = FONT) +
    theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          axis.text = element_text(size = 6.5, colour = "black"),
          axis.title = element_text(size = 7), plot.title = element_text(size = 7.5, face = "plain"),
          plot.tag = element_text(size = 9, face = "bold"), legend.text = element_text(size = 6.5),
          legend.title = element_text(size = 6.5), legend.key.size = unit(3, "mm"),
          strip.background = element_blank(), strip.text = element_text(size = 6.5),
          plot.margin = margin(4, 6, 4, 4))
}
read_tab <- function(name) {
  f <- file.path(IN_DIR, name)
  if (!file.exists(f)) stop("File not found: ", f)
  read.csv(f, stringsAsFactors = FALSE)
}

say("=== 1. Tables of step 58 ===")
GR <- read_tab("spikein_by_pair_and_strength.csv")
PR <- read_tab("spikein_by_pair.csv")
PO <- read_tab("spikein_pooled.csv")
if (base::nrow(PR) != 45L || base::nrow(GR) != 45L * length(base::unique(GR$strength)))
  stop("Expected 45 pairs in the tables of step 58; found ", base::nrow(PR), " pairs and ", base::nrow(GR), " pair-by-strength rows")
if (base::anyNA(PR$rho_limit_empirical)) stop("An empirical detection limit is missing; panel b cannot be drawn for all pairs")
PA <- PO[PO$pairs == "all", , drop = FALSE]
GR$pair <- base::paste0(GR$fixed, "_", GR$permuted)
say("Pairs ", base::nrow(PR), "; strengths ", base::paste(base::sort(base::unique(GR$strength)), collapse = ", "),
    "; replicates per pair ", base::paste(base::unique(GR$n_rep), collapse = ", "))

say("")
say("=== 2. Figure ===")
xmax <- base::max(GR$shift_in_null_sd) + 0.15
curve <- data.frame(x = base::seq(-0.3, xmax, length.out = 300))
curve$y <- stats::pnorm(curve$x - stats::qnorm(1 - ALPHA))
pa <- ggplot() +
  geom_hline(yintercept = c(ALPHA, POWER_TARGET), colour = "grey55", linetype = "dashed", linewidth = 0.25) +
  geom_line(data = GR, aes(shift_in_null_sd, detection_rate, group = pair), colour = "grey75", linewidth = 0.2) +
  geom_point(data = GR, aes(shift_in_null_sd, detection_rate), colour = "grey50", size = 0.35) +
  geom_line(data = curve, aes(x, y), colour = "black", linewidth = 0.45) +
  geom_point(data = PA, aes(mean_shift_in_null_sd, detection_rate), colour = OI[["verm"]], size = 1.5) +
  annotate("text", x = xmax, y = ALPHA + 0.035, label = "5%", hjust = 1, size = 2.1, family = FONT, colour = "grey35") +
  annotate("text", x = -0.3, y = POWER_TARGET + 0.035, label = "80%", hjust = 0, size = 2.1, family = FONT, colour = "grey35") +
  scale_y_continuous(labels = function(v) base::paste0(100 * v, "%"), limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Shift of the concordance produced by the spike (null SD)", y = "Replicates detected (permutation P < 0.05)", tag = "a") +
  theme_ms()
PR$grp <- base::ifelse(PR$kind == "within", "Within-disease pairings", "Cross-disease pairings")
lim <- c(0, base::max(c(PR$rho_limit, PR$rho_limit_empirical)) * 1.06)
pb <- ggplot(PR, aes(rho_limit, rho_limit_empirical, colour = grp)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.25) +
  geom_point(size = 1, alpha = 0.9) +
  scale_colour_manual(values = c("Cross-disease pairings" = OI[["blue"]], "Within-disease pairings" = OI[["verm"]]), guide = "none") +
  annotate("text", x = lim[2] * 0.04, y = lim[2] * 0.97, label = "Cross-disease pairings", hjust = 0, size = 2.2, family = FONT, colour = OI[["blue"]]) +
  annotate("text", x = lim[2] * 0.04, y = lim[2] * 0.90, label = "Within-disease pairings", hjust = 0, size = 2.2, family = FONT, colour = OI[["verm"]]) +
  coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
  labs(x = "Detection limit, normal approximation (rho)", y = "Detection limit, spike-in (rho)", tag = "b") +
  theme_ms()

W_MM <- 170; H_MM <- 72
draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2, widths = unit(c(1.3, 1), "null"))))
  print(pa, vp = viewport(layout.pos.col = 1)); print(pb, vp = viewport(layout.pos.col = 2))
  popViewport()
}
grDevices::cairo_pdf(file.path(OUT_DIR, "Fig7.pdf"), width = W_MM / 25.4, height = H_MM / 25.4, family = FONT)
draw(); invisible(grDevices::dev.off())
grDevices::tiff(file.path(OUT_DIR, "Fig7.tiff"), width = W_MM / 25.4, height = H_MM / 25.4, units = "in",
                res = 600, compression = "lzw", type = "cairo", family = FONT)
draw(); invisible(grDevices::dev.off())
say("  Fig7  ", W_MM, " x ", H_MM, " mm, PDF and 600 dpi TIFF")

write.csv(GR[, c("id", "kind", "fixed", "permuted", "strength", "rho_target", "rho_mean", "shift_in_null_sd", "n_rep", "detection_rate", "expected_rate")],
          file.path(OUT_DIR, "source_data_Fig7a.csv"), row.names = FALSE)
write.csv(PR[, c("id", "kind", "fixed", "permuted", "rho_limit", "rho_limit_empirical", "limit_ratio", "type1_error", "power_at_limit")],
          file.path(OUT_DIR, "source_data_Fig7b.csv"), row.names = FALSE)
say("  Source data written: source_data_Fig7a.csv (", base::nrow(GR), " rows), source_data_Fig7b.csv (", base::nrow(PR), " rows)")
log_stop()
