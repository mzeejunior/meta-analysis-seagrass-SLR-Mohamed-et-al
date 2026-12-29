# ==================================================================
# Chapter 2: meta-analysis of pH and dissolved oxygen in seagrass
# One script for all figures and tables made in R
#
# INPUT (same folder as this script)
#   data.csv      extracted records, one row per record
#   data_pH.csv   paired comparisons for the pH effect sizes
#   data_DO.csv   paired comparisons for the DO effect sizes
#
# OUTPUT (folder "output")
#   Figure4, Figure5, Figure6, Figure7 (.png)
#   Chapter2_tables.xlsx     Tables 2, 3 and S2 to S14, one per sheet
#   software_versions.txt    R and package versions for the Methods
#
# Not made here: Figures 1 to 3 and Table S1
# ==================================================================

# ---- 1. SETTINGS -------------------------------------------------

# TRUE  = remove outliers (1.5 x IQR) before the range and H+ tests,
#         as in the original analysis
# FALSE = use all records. The sheet "Outlier check" shows both.
remove_outliers_for_tests <- TRUE

# TRUE = drop rows that are exact copies in data_pH.csv and data_DO.csv
remove_duplicate_rows <- TRUE

out_dir <- "output"

# ---- 2. PACKAGES -------------------------------------------------

pkgs <- c("dplyr", "ggplot2", "patchwork", "ggbeeswarm", "mgcv",
          "emmeans", "FSA", "meta", "openxlsx", "png")
missing_pkgs <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) install.packages(missing_pkgs)
invisible(lapply(pkgs, function(p)
  suppressPackageStartupMessages(library(p, character.only = TRUE))))

dir.create(out_dir, showWarnings = FALSE)

# ---- 3. DATA -----------------------------------------------------

raw <- read.csv("data.csv")

needed <- c("Treatment", "Variability", "Mean.pH", "pH.Range", "mean.DO.mg.l",
            "DO.range.mg.l", "min.DO", "Temperature.mean", "Salinity.mean",
            "percentage.H.elevation", "percentage.H.reduction")
absent <- setdiff(needed, names(raw))
if (length(absent) > 0) stop("Missing columns in data.csv: ", paste(absent, collapse = ", "))

to_number <- function(z) suppressWarnings(as.numeric(as.character(z)))
number_cols <- setdiff(needed, c("Treatment", "Variability"))

# Seasonal ranges are excluded, so all ranges below are diel
dat <- raw %>%
  dplyr::filter(!Variability %in% "seasonal") %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(number_cols), to_number),
                Treatment = factor(trimws(Treatment)))

cat("\nHabitats found (there should be three):\n"); print(table(dat$Treatment))

# ---- 4. HELPERS --------------------------------------------------

num   <- function(x, d = 2) ifelse(is.na(x), NA, formatC(x, format = "f", digits = d))
fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", num(p, 3)))
sig   <- function(p) ifelse(p < 0.05, "Significant", "Not significant")

drop_outliers <- function(d, v) {
  q <- quantile(d[[v]], c(0.25, 0.75), na.rm = TRUE)
  w <- 1.5 * (q[2] - q[1])
  d[!is.na(d[[v]]) & d[[v]] >= q[1] - w & d[[v]] <= q[2] + w, ]
}
for_test <- function(v) {
  if (remove_outliers_for_tests) drop_outliers(dat, v) else dat[!is.na(dat[[v]]), ]
}
kw   <- function(d, v) kruskal.test(d[[v]], d$Treatment)
dunn <- function(d, v) {
  r <- FSA::dunnTest(reformulate("Treatment", v), data = d, method = "bonferroni")$res
  data.frame(Comparison = r$Comparison, Z = num(r$Z), p.unadjusted = fmt_p(r$P.unadj),
             p.adjusted = fmt_p(r$P.adj), Interpretation = sig(r$P.adj))
}
kw_text <- function(d, v) {
  k <- kw(d, v)
  paste0("Kruskal-Wallis: chi-squared(", k$parameter, ") = ", num(k$statistic),
         ", n = ", nrow(d), ", p = ", fmt_p(k$p.value))
}
mean_sd <- function(x, d = 2) paste0(num(mean(x, na.rm = TRUE), d), " \u00B1 ",
                                     num(sd(x, na.rm = TRUE), d), " (", sum(!is.na(x)), ")")
outlier_text <- if (remove_outliers_for_tests)
  "Values beyond 1.5 x IQR were removed before testing." else "All records were used."

tables <- list()
add_table <- function(name, title, df, note = "")
  tables[[name]] <<- list(title = title, df = df, note = gsub("p (= )?<", "p < ", note))

# ---- 5. TABLE 2 AND DIFFERENCES IN MEANS -------------------------

t2 <- dat %>% dplyr::group_by(Treatment) %>%
  dplyr::summarise(`Mean pH` = mean_sd(Mean.pH), `pH range` = mean_sd(pH.Range),
                   `Mean DO (mg/L)` = mean_sd(mean.DO.mg.l),
                   `DO range (mg/L)` = mean_sd(DO.range.mg.l)) %>%
  dplyr::rename(Habitat = Treatment) %>% as.data.frame()
add_table("Table 2", "Table 2. Mean and range of pH and dissolved oxygen (DO) in each habitat", t2,
          "Values are mean \u00B1 standard deviation (SD), with the number of records in brackets. Range is maximum minus minimum. Outliers are included.")

d_ph   <- dat[!is.na(dat$Mean.pH), ]
kw_ph  <- kw(d_ph, "Mean.pH")
aov_do <- anova(aov(mean.DO.mg.l ~ Treatment, data = dat))
add_table("Mean pH test", "Mean pH among habitats: Dunn's test (Bonferroni)", dunn(d_ph, "Mean.pH"),
          paste0(kw_text(d_ph, "Mean.pH"), ". Mean DO, ANOVA: F(", aov_do$Df[1], ", ", aov_do$Df[2],
                 ") = ", num(aov_do$`F value`[1]), ", p = ", fmt_p(aov_do$`Pr(>F)`[1]), "."))

# ---- 6. ANCOVA (TABLES S2, S3, S4, S6) ---------------------------

lm_int <- lm(Mean.pH ~ mean.DO.mg.l * Treatment, data = dat)
lm_ph  <- lm(Mean.pH ~ mean.DO.mg.l + Treatment, data = dat)
p_int  <- anova(lm_ph, lm_int)$`Pr(>F)`[2]
a_ph   <- anova(lm_ph)
s_ph   <- summary(lm_ph)
ref    <- levels(dat$Treatment)[1]

nice <- function(x) {
  x <- sub("^Treatment(.+)$", paste0("\\1 (vs. ", ref, ")"), x)
  x <- sub("mean.DO.mg.l", "DO (mg/L)", x, fixed = TRUE)
  x <- sub("Temperature.mean", "Temperature", x, fixed = TRUE)
  x <- sub("Salinity.mean", "Salinity", x, fixed = TRUE)
  sub("(Intercept)", "Intercept", x, fixed = TRUE)
}
coef_table <- function(m, d = 3) {
  b <- summary(m)$coefficients
  data.frame(Predictor = nice(rownames(b)), Estimate = num(b[, 1], d), SE = num(b[, 2], d),
             t = num(b[, 3]), p = fmt_p(b[, 4]), row.names = NULL)
}
fstat <- s_ph$fstatistic
fit_note <- paste0("Residual SE = ", num(s_ph$sigma, 3), ", R\u00B2 = ", num(s_ph$r.squared, 3),
                   ", adjusted R\u00B2 = ", num(s_ph$adj.r.squared, 3), ", F(", fstat[2], ", ", fstat[3],
                   ") = ", num(fstat[1]), ", p ",
                   sub("^([0-9])", "= \\1", fmt_p(pf(fstat[1], fstat[2], fstat[3], lower.tail = FALSE))), ".")
add_table("Table S2", "Table S2. ANCOVA test results for mean pH", coef_table(lm_ph),
          paste0("Overall effect of habitat: F(", a_ph["Treatment", "Df"], ", ", a_ph["Residuals", "Df"], ") = ",
                 num(a_ph["Treatment", "F value"]), ", p = ", fmt_p(a_ph["Treatment", "Pr(>F)"]),
                 ". DO x habitat interaction: p = ", fmt_p(p_int), ". ", fit_note))

emm  <- emmeans(lm_ph, ~ Treatment)
emmd <- as.data.frame(emm)
add_table("Table S3", "Table S3. Estimated marginal means of pH by habitat",
          data.frame(Habitat = emmd$Treatment, Mean.pH = num(emmd$emmean), SE = num(emmd$SE, 3),
                     CI.95 = paste(num(emmd$lower.CL), "to", num(emmd$upper.CL))),
          "Means are adjusted to the average DO.")
pw_table <- function(m) {
  k <- as.data.frame(pairs(emmeans(m, ~ Treatment), adjust = "tukey"))
  data.frame(Contrast = k$contrast, Estimate = num(k$estimate, 3), SE = num(k$SE, 3), df = num(k$df, 1),
             t = num(k$t.ratio), p = fmt_p(k$p.value), Interpretation = sig(k$p.value))
}
add_table("Table S4", "Table S4. Pairwise comparisons of mean pH between habitats", pw_table(lm_ph),
          "p values are Tukey-adjusted.")
add_table("Table S6", "Table S6. Multiple regression of mean pH on DO and habitat", coef_table(lm_ph),
          paste("This is the same model as in Table S2, shown here as regression coefficients.", fit_note))

# ---- 7. H+ (TABLES 3 AND S5) AND RANGES (TABLE S11) --------------

h_up   <- for_test("percentage.H.elevation")
h_down <- for_test("percentage.H.reduction")
msd <- function(d, v) tapply(d[[v]], d$Treatment, function(x) paste0(num(mean(x), 1), " \u00B1 ", num(sd(x), 1), " (", length(x), ")"))
add_table("Table 3", "Table 3. Percentage change in H+ concentration by habitat",
          data.frame(Habitat = levels(dat$Treatment),
                     Elevation = as.vector(msd(h_up, "percentage.H.elevation")),
                     Reduction = as.vector(msd(h_down, "percentage.H.reduction"))),
          paste0("Values are mean \u00B1 SD (n). ", outlier_text, " Elevation: ", kw_text(h_up, "percentage.H.elevation"),
                 ". Reduction: ", kw_text(h_down, "percentage.H.reduction"), "."))
add_table("Table S5", "Table S5. Dunn's test for H+ reduction (Bonferroni)", dunn(h_down, "percentage.H.reduction"),
          paste0(kw_text(h_down, "percentage.H.reduction"), ". ", outlier_text))

r_ph <- for_test("pH.Range")
r_do <- for_test("DO.range.mg.l")
add_table("Table S11", "Table S11. Dunn's test for diel pH range (Bonferroni)", dunn(r_ph, "pH.Range"),
          paste0("pH range: ", kw_text(r_ph, "pH.Range"), ". DO range: ", kw_text(r_do, "DO.range.mg.l"), ". ", outlier_text))

# Same tests with and without outliers
vars_check <- c("pH.Range", "DO.range.mg.l", "percentage.H.elevation", "percentage.H.reduction")
sg_uv <- function(d, v) {
  r <- FSA::dunnTest(reformulate("Treatment", v), data = d, method = "bonferroni")$res
  i <- grepl("seagrass", r$Comparison) & grepl("unvegetated", r$Comparison)
  if (any(i)) r$P.adj[i][1] else NA
}
check <- do.call(rbind, lapply(vars_check, function(v) {
  a <- dat[!is.na(dat[[v]]), ]; b <- drop_outliers(dat, v)
  one <- function(d, lab) data.frame(Variable = v, Data = lab, n = nrow(d), chi.squared = num(kw(d, v)$statistic),
                                     p = fmt_p(kw(d, v)$p.value), p.seagrass.vs.unvegetated = fmt_p(sg_uv(d, v)))
  rbind(one(a, "All records"), one(b, "Outliers removed"))
}))
add_table("Outlier check", "Range and H+ tests with and without outliers", check,
          "For the author, not for the thesis. The last column is Dunn's test, Bonferroni-adjusted.")

# ---- 8. COHEN'S d BETWEEN HABITATS (TABLE S7) --------------------

cohen <- function(g1, g2) {
  a <- d_ph$Mean.pH[d_ph$Treatment == g1]; b <- d_ph$Mean.pH[d_ph$Treatment == g2]
  n1 <- length(a); n2 <- length(b)
  s  <- sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (n1 + n2 - 2))
  d  <- (mean(a) - mean(b)) / s
  se <- sqrt((n1 + n2) / (n1 * n2) + d^2 / (2 * (n1 + n2)))
  data.frame(Comparison = paste(g1, "vs", g2), Cohens.d = num(d),
             CI.95 = paste(num(d - 1.96 * se), "to", num(d + 1.96 * se)),
             CI.excludes.zero = ifelse(abs(d) > 1.96 * se, "Yes", "No"))
}
lv <- levels(dat$Treatment)
add_table("Table S7", "Table S7. Cohen's d for mean pH between habitats",
          do.call(rbind, combn(lv, 2, function(z) cohen(z[2], z[1]), simplify = FALSE)),
          "Calculated from all records in each habitat, not from paired comparisons within studies.")

# ---- 9. GAMs (TABLES S8, S9, S9b) AND OTHER MODELS (S12, S13) ----

gam_data <- dat %>%
  dplyr::select(Mean.pH, mean.DO.mg.l, Temperature.mean, Salinity.mean, Treatment) %>% na.omit()

gam_do  <- gam(mean.DO.mg.l ~ Treatment + s(Temperature.mean) + s(Salinity.mean), data = dat)
gam_ph  <- gam(Mean.pH ~ s(mean.DO.mg.l) + s(Temperature.mean) + s(Salinity.mean), data = gam_data)
gam_hab <- gam(Mean.pH ~ Treatment + s(mean.DO.mg.l) + s(Temperature.mean) + s(Salinity.mean), data = gam_data)

smooth_rows <- function(m) {
  s <- summary(m)$s.table
  data.frame(Predictor = nice(rownames(s)), edf = num(s[, "edf"]), Ref.df = num(s[, "Ref.df"]),
             F = num(s[, "F"]), p = fmt_p(s[, "p-value"]),
             Interpretation = ifelse(s[, "p-value"] >= 0.05, "Non-significant effect",
                              ifelse(s[, "edf"] < 1.05, "Significant linear effect", "Significant nonlinear effect")),
             row.names = NULL)
}
extra_row <- function(name, text, df = NA, f = NA, p = NA)
  data.frame(Predictor = name, edf = NA, Ref.df = df, F = f, p = p, Interpretation = text)
fit_row <- function(m) {
  s <- summary(m)
  extra_row("Model fit", paste0("Adjusted R\u00B2 = ", num(s$r.sq, 3), "; deviance explained = ", num(100 * s$dev.expl, 1),
                                "%; AIC = ", num(AIC(m), 1), "; n = ", s$n, "; residual df = ", num(s$residual.df, 1)))
}
habitat_rows <- function(m) {
  h <- anova(m)$pTerms.table
  k <- as.data.frame(pairs(emmeans(m, ~ Treatment), adjust = "tukey"))
  rbind(extra_row("Habitat (overall)", sig(h[1, "p-value"]), num(h[1, "df"], 0), num(h[1, "F"]), fmt_p(h[1, "p-value"])),
        extra_row(as.character(k$contrast), paste0("Difference = ", num(k$estimate), " \u00B1 ", num(k$SE), " SE"), p = fmt_p(k$p.value)))
}
gam_note <- function(m) {
  set.seed(1); k <- k.check(m)
  cc <- concurvity(m, full = TRUE)["estimate", ]; cc <- cc[names(cc) %in% rownames(k)]
  paste0("Smoothing parameters were selected using generalized cross-validation (GCV). k-index: ",
         paste0(nice(rownames(k)), " = ", num(k[, "k-index"]), ", p = ", num(k[, "p-value"]), collapse = "; "),
         ". Concurvity estimates: ", paste0(nice(names(cc)), " = ", num(cc), collapse = "; "), ".")
}
b_do <- summary(gam_do)$p.table
add_table("Table S8", "Table S8. GAM results for DO",
          rbind(smooth_rows(gam_do),
                extra_row(nice(rownames(b_do)), paste0("Estimate = ", num(b_do[, 1]), " \u00B1 ", num(b_do[, 2]),
                                                       " SE; t = ", num(b_do[, 3])), p = fmt_p(b_do[, 4])),
                fit_row(gam_do)),
          paste(gam_note(gam_do), "p values for habitat are not adjusted for multiple comparisons."))
add_table("Table S9", "Table S9. GAM results for mean pH", rbind(smooth_rows(gam_ph), fit_row(gam_ph)), gam_note(gam_ph))
add_table("Table S9b", "Table S9b. GAM results for mean pH, with habitat included",
          rbind(smooth_rows(gam_hab), habitat_rows(gam_hab), fit_row(gam_hab)),
          paste(gam_note(gam_hab), "p values for contrasts between habitats are Tukey-adjusted."))

m_lin  <- lm(Mean.pH ~ mean.DO.mg.l + Temperature.mean + Salinity.mean, data = gam_data)
m_linx <- lm(Mean.pH ~ mean.DO.mg.l * Temperature.mean + Salinity.mean, data = gam_data)
m_quad <- lm(Mean.pH ~ mean.DO.mg.l + I(mean.DO.mg.l^2) + Temperature.mean + I(Temperature.mean^2) + Salinity.mean, data = gam_data)
add_table("Table S12", "Table S12. Linear and quadratic models for mean pH",
          rbind(cbind(Model = "Linear (interaction)", coef_table(m_linx, 4)), cbind(Model = "Quadratic", coef_table(m_quad, 4))),
          "Gaussian errors with an identity link.")
rmse   <- function(m) sqrt(mean(residuals(m, type = "response")^2))
adj_r2 <- function(m) if (inherits(m, "gam")) summary(m)$r.sq else summary(m)$adj.r.squared
models <- list("Linear" = m_lin, "Linear (interaction)" = m_linx, "Quadratic" = m_quad, "GAM" = gam_ph, "GAM with habitat" = gam_hab)
add_table("Model comparison", "Comparison of models for mean pH",
          data.frame(Model = names(models), Adjusted.R2 = num(sapply(models, adj_r2), 3),
                     AIC = num(sapply(models, AIC), 1), RMSE = num(sapply(models, rmse), 3), row.names = NULL),
          paste0("All models were fitted to the same ", nrow(gam_data), " records."))

add_table("Table S13", "Table S13. Regression of mean pH on DO within each habitat (Figure 4A)",
          do.call(rbind, lapply(lv, function(g) {
            m <- lm(Mean.pH ~ mean.DO.mg.l, data = dat[dat$Treatment == g, ]); b <- summary(m)$coefficients
            data.frame(Habitat = g, n = nobs(m), Slope = num(b[2, 1], 3), SE = num(b[2, 2], 3), t = num(b[2, 3]),
                       p = fmt_p(b[2, 4]), R2 = num(summary(m)$r.squared, 3), Interpretation = sig(b[2, 4]))
          })), paste0("Slopes did not differ among habitats if the interaction is not significant (here p = ", fmt_p(p_int), ")."))

# ---- 10. MINIMUM DO CLASSES (TABLE S10) --------------------------

cls <- cut(dat$min.DO, c(-Inf, 2, 4, Inf), labels = c("<2 mg/L", "2-4 mg/L", ">4 mg/L"), right = FALSE)
cls[!is.na(dat$min.DO) & dat$min.DO == 4] <- "2-4 mg/L"
tab <- table(cls, dat$Treatment)
s10 <- data.frame(Minimum.DO = rownames(tab), as.data.frame.matrix(tab), check.names = FALSE, row.names = NULL)
total <- colSums(tab)
s10 <- rbind(s10, data.frame(Minimum.DO = "Total", t(total), check.names = FALSE),
             data.frame(Minimum.DO = "Percent below 2 mg/L", t(round(100 * tab[1, ] / total, 1)), check.names = FALSE),
             data.frame(Minimum.DO = "Missing", t(tapply(is.na(dat$min.DO), dat$Treatment, sum)), check.names = FALSE))
add_table("Table S10", "Table S10. Minimum DO values by class and habitat", s10)

# ---- 11. META-ANALYSIS (TABLE S14, FIGURE 5) ---------------------

run_meta <- function(file) {
  d <- read.csv(file)
  names(d)[1] <- sub("^.*ID$", "ID", names(d)[1])
  cols <- c("ID", "sg_n", "sg_mean", "sg_sd", "nsg_n", "nsg_mean", "nsg_sd")
  d <- d[!is.na(d$sg_n), cols]
  dup <- duplicated(d)
  if (any(dup)) cat("\n", file, ": repeated rows for ", paste(d$ID[dup], collapse = ", "),
                    if (remove_duplicate_rows) " (removed)" else " (kept)", "\n", sep = "")
  if (remove_duplicate_rows) d <- d[!dup, ]
  metacont(data = d, sg_n, sg_mean, sg_sd, nsg_n, nsg_mean, nsg_sd, studlab = ID,
           sm = "SMD", method.smd = "Cohen", method.tau = "REML", random = TRUE, fixed = FALSE)
}
meta_ph <- run_meta("data_pH.csv")
meta_do <- run_meta("data_DO.csv")
cat("\n---- Meta-analysis: pH ----\n"); print(summary(meta_ph))
cat("\n---- Meta-analysis: DO ----\n"); print(summary(meta_do))

pooled <- function(m, v) data.frame(Variable = v, Comparisons = m$k, SMD = num(m$TE.random),
                                    CI.95 = paste(num(m$lower.random), "to", num(m$upper.random)),
                                    p = fmt_p(m$pval.random), tau2 = num(m$tau^2), I2 = paste0(num(100 * m$I2, 0), "%"))
add_table("Pooled effects", "Pooled effect of seagrass on mean pH and DO", rbind(pooled(meta_ph, "pH"), pooled(meta_do, "DO")),
          "Standardized mean difference (Cohen's d), random-effects model, between-comparison variance estimated by REML.")
study_rows <- function(m, v) data.frame(Variable = v, Study = m$studlab, n.seagrass = m$n.e, Mean.seagrass = num(m$mean.e),
  SD.seagrass = num(m$sd.e), n.control = m$n.c, Mean.control = num(m$mean.c), SD.control = num(m$sd.c),
  SMD = num(m$TE), SE = num(m$seTE))
add_table("Table S14", "Table S14. Effect sizes and sample sizes used in the meta-analysis",
          rbind(study_rows(meta_ph, "pH"), study_rows(meta_do, "DO")), "SMD = standardized mean difference (Cohen's d).")

# Figure 5: both forest plots in one file, without the text on methods.
# Each plot is drawn on its own, white margins are cut, then they are stacked.
forest_image <- function(m, digits, dpi = 300) {
  f <- tempfile(fileext = ".png")
  png(f, width = 14, height = 4 + 0.3 * m$k, units = "in", res = dpi)
  meta::forest(m, label.e = "Seagrass", label.c = "Non-seagrass", col.square = "red", col.diamond = "black",
               digits.mean = digits, digits.sd = digits, details = FALSE)
  dev.off()
  img  <- png::readPNG(f)[, , 1:3]
  ink  <- (img[, , 1] + img[, , 2] + img[, , 3]) / 3 < 0.98
  rows <- range(which(rowSums(ink) > 0)); cols <- range(which(colSums(ink) > 0))
  img[rows[1]:rows[2], cols[1]:cols[2], ]
}
stack_images <- function(imgs, tags, file, dpi = 300) {
  gap <- 0.45                                          # inches kept for each panel label
  w <- sapply(imgs, ncol) / dpi; h <- sapply(imgs, nrow) / dpi
  W <- max(w) + 0.4; H <- sum(h) + length(imgs) * gap + 0.2
  png(file, width = W, height = H, units = "in", res = dpi)
  grid::grid.newpage()
  top <- H - 0.05
  for (i in seq_along(imgs)) {
    grid::grid.text(tags[i], x = grid::unit(0.2, "in"), y = grid::unit(top - 0.08, "in"),
                    just = c("left", "top"), gp = grid::gpar(fontsize = 14))
    grid::grid.raster(imgs[[i]], x = grid::unit(0.2, "in"), y = grid::unit(top - gap, "in"),
                      width = grid::unit(w[i], "in"), height = grid::unit(h[i], "in"), just = c("left", "top"))
    top <- top - gap - h[i]
  }
  invisible(dev.off())
}
stack_images(list(forest_image(meta_ph, 2), forest_image(meta_do, 1)), c("(A) pH", "(B) DO"),
             file.path(out_dir, "Figure5_effect_sizes.png"))

# ---- 12. FIGURE 4 ------------------------------------------------

base_theme <- theme_classic() +
  theme(plot.title = element_text(size = 13, hjust = 0), axis.title = element_text(size = 12, colour = "black"),
        axis.text = element_text(size = 10, colour = "black"), legend.text = element_text(size = 10))

lab_4a <- paste0("Common slope = ", num(coef(lm_ph)["mean.DO.mg.l"], 3), "\nR\u00B2 = ", num(s_ph$r.squared, 3),
                 "\np ", sub("^<", "< ", sub("^([0-9])", "= \\1", fmt_p(s_ph$coefficients["mean.DO.mg.l", 4]))))
d4 <- dat[!is.na(dat$Mean.pH) & !is.na(dat$mean.DO.mg.l), ]
fig4a <- ggplot(d4, aes(mean.DO.mg.l, Mean.pH, colour = Treatment, shape = Treatment)) +
  geom_point(size = 2) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
  annotate("text", x = min(d4$mean.DO.mg.l), y = max(d4$Mean.pH), label = lab_4a, hjust = 0, vjust = 1, size = 3.5) +
  labs(title = "(A)", x = "DO (mg/L)", y = "Mean pH", colour = "Habitat", shape = "Habitat") + base_theme

swarm <- function(d, v, ylab, tag) ggplot(d, aes(Treatment, .data[[v]], fill = Treatment)) +
  ggbeeswarm::geom_quasirandom(shape = 21, colour = "white", alpha = 0.8, size = 3) +
  scale_x_discrete(labels = function(x) sub("vegetated habitat", "\nvegetated", x)) +
  labs(title = tag, x = NULL, y = ylab) + base_theme + theme(legend.position = "none")
fig4 <- fig4a / (swarm(r_ph, "pH.Range", "pH range", "(B)") | swarm(r_do, "DO.range.mg.l", "DO range (mg/L)", "(C)"))
ggsave(file.path(out_dir, "Figure4_pH_DO_by_habitat.png"), fig4, width = 10, height = 8, dpi = 300)

# ---- 13. FIGURE 6: GAM PARTIAL EFFECTS ---------------------------

gvars <- c("mean.DO.mg.l", "Temperature.mean", "Salinity.mean")
at_means <- function(v, x) {
  g <- as.data.frame(lapply(gam_data[gvars], function(z) rep(mean(z), length(x)))); g[[v]] <- x; g
}
curves <- lapply(gvars, function(v) {
  x <- seq(min(gam_data[[v]]), max(gam_data[[v]]), length.out = 200)
  p <- predict(gam_ph, at_means(v, x), se.fit = TRUE)
  data.frame(x = x, fit = as.numeric(p$fit), lower = as.numeric(p$fit - 1.96 * p$se.fit), upper = as.numeric(p$fit + 1.96 * p$se.fit))
})
resid_pts <- lapply(gvars, function(v) data.frame(x = gam_data[[v]], Treatment = gam_data$Treatment,
  y = as.numeric(predict(gam_ph, at_means(v, gam_data[[v]]))) + residuals(gam_ph, type = "response")))
y_lim <- range(sapply(curves, function(d) range(d$lower, d$upper)), sapply(resid_pts, function(d) range(d$y)))

panel6 <- function(i, xlab, tag, ylab = NULL) ggplot() +
  geom_ribbon(data = curves[[i]], aes(x, ymin = lower, ymax = upper), fill = "grey75", alpha = 0.6) +
  geom_point(data = resid_pts[[i]], aes(x, y, colour = Treatment, shape = Treatment), size = 2, alpha = 0.7) +
  geom_line(data = curves[[i]], aes(x, fit), linewidth = 0.9) + coord_cartesian(ylim = y_lim) +
  labs(title = tag, x = xlab, y = ylab, colour = "Habitat", shape = "Habitat") + base_theme
fig6 <- (panel6(1, "DO (mg/L)", "(A)", "Mean pH (adjusted)") | panel6(2, "Temperature (\u00B0C)", "(B)") | panel6(3, "Salinity", "(C)")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Figure6_GAM_partial_effects.png"), fig6, width = 10, height = 4.5, dpi = 300)

# ---- 14. FIGURE 7: H+ REDUCTION ----------------------------------

h_cols <- setNames(c("#fc8d62", "#66c2a5", "#8da0cb"), lv[1:3])
fig7 <- ggplot(h_down, aes(Treatment, percentage.H.reduction, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.6, width = 0.8) + geom_boxplot(width = 0.15, alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.1, height = 0, size = 1.5, alpha = 0.6) + scale_fill_manual(values = h_cols) +
  labs(x = NULL, y = "Daytime change in H\u207A (%)") + base_theme + theme(legend.position = "none")
ggsave(file.path(out_dir, "Figure7_H_reduction.png"), fig7, width = 8, height = 6, dpi = 300)

# ---- 15. COMPARE WITH THE VALUES IN THE THESIS -------------------

sm <- summary(gam_ph)$s.table
compare <- data.frame(
  Result = c("Mean pH, Kruskal-Wallis chi-squared", "ANCOVA residual df", "ANCOVA habitat F", "Mean DO ANOVA p",
             "pH range chi-squared", "GAM pH: edf for DO", "GAM pH: F for temperature", "GAM pH: adjusted R2",
             "GAM pH with habitat: AIC", "GAM DO: F for temperature", "Pooled SMD, pH", "Pooled SMD, DO"),
  Thesis = c(8.9, 90, 5.48, 0.26, 8.45, 5.04, 8.73, 0.409, 11.86, 41.57, 0.16, 0.10),
  This.script = round(c(kw_ph$statistic, a_ph["Residuals", "Df"], a_ph["Treatment", "F value"], aov_do$`Pr(>F)`[1],
                        kw(r_ph, "pH.Range")$statistic, sm[1, "edf"], sm[2, "F"], summary(gam_ph)$r.sq, AIC(gam_hab),
                        summary(gam_do)$s.table[1, "F"], meta_ph$TE.random, meta_do$TE.random), 3))
compare$Agrees <- ifelse(abs(compare$Thesis - compare$This.script) <= pmax(0.006, 0.005 * abs(compare$Thesis)), "Yes", "CHECK")
add_table("Compare with thesis", "Values in the thesis and values from this script", compare,
          "For the author. The pooled SMD for pH is 0.16 with the repeated row removed (it was 0.15 before).")
cat("\n---- Compare with thesis ----\n"); print(compare, row.names = FALSE)

# ---- 16. WRITE THE TABLES AND VERSIONS ---------------------------

order_t <- c("Compare with thesis", "Outlier check", "Table 2", "Table 3", "Mean pH test", "Pooled effects", "Model comparison",
             "Table S2", "Table S3", "Table S4", "Table S5", "Table S6", "Table S7", "Table S8", "Table S9", "Table S9b",
             "Table S10", "Table S11", "Table S12", "Table S13", "Table S14")
wb <- createWorkbook()
bold <- createStyle(textDecoration = "bold")
for (nm in order_t) {
  t <- tables[[nm]]; k <- ncol(t$df); last <- nrow(t$df) + 2
  d <- t$df; names(d) <- gsub(".", " ", names(d), fixed = TRUE)
  addWorksheet(wb, nm)
  writeData(wb, nm, t$title, startRow = 1); addStyle(wb, nm, bold, 1, 1)
  writeData(wb, nm, d, startRow = 2, keepNA = TRUE, na.string = "\u2014",
            headerStyle = createStyle(textDecoration = "bold", border = "TopBottom"))
  addStyle(wb, nm, createStyle(border = "bottom"), rows = last, cols = 1:k, stack = TRUE)
  w <- pmin(60, pmax(10, sapply(seq_len(k), function(j) max(nchar(c(names(d)[j], as.character(d[[j]]))), na.rm = TRUE) + 3)))
  setColWidths(wb, nm, 1:k, w)
  if (nzchar(t$note)) {
    writeData(wb, nm, t$note, startRow = last + 1)
    mergeCells(wb, nm, cols = 1:k, rows = last + 1)
    addStyle(wb, nm, createStyle(wrapText = TRUE, valign = "top"), last + 1, 1)
    setRowHeights(wb, nm, last + 1, 16 * ceiling(1.2 * nchar(t$note) / sum(w)) + 4)
  }
}
saveWorkbook(wb, file.path(out_dir, "Chapter2_tables.xlsx"), overwrite = TRUE)

writeLines(c(R.version.string, "", sapply(pkgs, function(p) paste(p, packageVersion(p)))),
           file.path(out_dir, "software_versions.txt"))
cat("\nDone. Files are in the folder:", normalizePath(out_dir), "\n")
