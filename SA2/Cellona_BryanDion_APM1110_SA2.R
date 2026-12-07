# APM1110 - Real-World Applications of Probability Distributions
# UCI Abalone (Nash et al., 1994): https://doi.org/10.24432/C55C7W
# Run in a writable folder using Rscript APM1110_Abalone_Analysis.R
# or source("APM1110_Abalone_Analysis.R") in RStudio.
# The first run downloads the original UCI data. The script prints tables,
# saves nine figures in one PDF, and uses no contributed R packages.

options(width = 78)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(123)

f <- function(x, digits = 4) formatC(x, format = "f", digits = digits)
popvar <- function(x) mean((x - mean(x))^2)
skew <- function(x) mean((x - mean(x))^3) / popvar(x)^(3/2)
equal <- function(a, b, tol = 1e-10) {
  isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
}
show_table <- function(x, title, digits = 4, rows = FALSE) {
  cat("\n", title, "\n", sep = "")
  if (inherits(x, "table")) x <- unclass(x)
  x <- as.data.frame(x, optional = TRUE)
  for (j in seq_along(x)) {
    if (is.numeric(x[[j]]) && !is.integer(x[[j]])) {
      x[[j]] <- formatC(x[[j]], digits = digits, format = "f")
    }
  }
  print(x, row.names = rows, right = TRUE)
}

teal <- "#1D6B70"
rust <- "#AB582D"
slate <- "#485E79"
pal <- c("#ADD3CC", "#44968D", "#204D5C")
style <- function(rows = 1, cols = 1) {
  par(mfrow = c(rows, cols), mar = c(3.5, 3.7, 2.1, 0.8),
      mgp = c(2.15, 0.65, 0), las = 1, bty = "l",
      tcl = -0.25, cex = 0.88, cex.main = 1.05, font.main = 2,
      col.main = "#24414A", col.axis = "#324B54")
}


# I. Read and validate UCI records
data_file <- file.path("data", "abalone.data")
source_url <- "https://archive.ics.uci.edu/static/public/1/abalone.zip"
if (!file.exists(data_file)) {
  dir.create(dirname(data_file), recursive = TRUE, showWarnings = FALSE)
  archive <- tempfile(fileext = ".zip")
  download.file(source_url, archive, mode = "wb", quiet = TRUE)
  unzip(archive, files = "abalone.data", exdir = dirname(data_file))
  unlink(archive)
}
# Verify the original unmodified UCI data member before parsing.
expected_md5 <- "a769fd0119787cac09158fe08971e480"
stopifnot(unname(tools::md5sum(data_file)) == expected_md5)
fields <- c("Sex", "Length", "Diameter", "Height", "Whole_weight",
            "Shucked_weight", "Viscera_weight", "Shell_weight", "Rings")
# Read tokens first to audit numeric/integer conversion and sex labels.
raw <- read.csv(data_file, header = FALSE, col.names = fields,
                colClasses = "character", na.strings = c("", "NA", "?"),
                strip.white = TRUE)
N <- nrow(raw)
d <- raw
d[-1] <- lapply(raw[-1], as.numeric)
bad_numeric <- sum(is.na(d[-1]) & !is.na(raw[-1]))
bad_ring <- sum(d$Rings != trunc(d$Rings), na.rm = TRUE)
bad_sex <- sum(!is.na(raw$Sex) & !raw$Sex %in% c("M", "F", "I"))
stopifnot(N == 4177L, ncol(raw) == 9L, !anyNA(d), bad_numeric == 0,
          bad_ring == 0, bad_sex == 0,
          all(vapply(d[-1], function(v) all(is.finite(v)), logical(1))))
d$Rings <- as.integer(d$Rings)
d$Sex <- factor(raw$Sex, levels = c("M", "F", "I"),
                labels = c("Male", "Female", "Infant"))
L <- d$Length
X <- d$Whole_weight
Rings <- d$Rings
S <- d$Sex
A <- d$Shucked_weight
B <- d$Viscera_weight
vnames <- gsub("_", " ", fields[-1], fixed = TRUE)


# Data dictionary
dictionary <- data.frame(
  Variable = c("Sex (S)", "Length (L)", "Diameter", "Height",
               "Whole weight (X)", "Shucked weight (A)",
               "Viscera weight (B)", "Shell weight", "Rings (R)"),
  Meaning = c("Male, female, or infant", "Longest shell dimension",
              "Shell width perpendicular to length", "Height with meat inside",
              "Mass of intact abalone", "Mass of shucked meat",
              "Gut mass after bleeding", "Mass of dried shell",
              "Growth rings counted on shell"),
  Unit = c("Class", rep("LU", 3), rep("WU", 4), "Rings"),
  Scale = c("Categorical, nominal", rep("Continuous, ratio", 7),
            "Discrete, ratio"))
show_table(dictionary, "Data dictionary for the nine released fields.")


# Quality checks and Tukey fences
nums <- d[-1]
iqr_flag <- function(v) {
  q <- quantile(v, c(0.25, 0.75), names = FALSE, type = 7)
  v < q[1] - 1.5 * diff(q) | v > q[2] + 1.5 * diff(q)
}
flags <- sapply(nums, iqr_flag)
components <- d[c("Shucked_weight", "Viscera_weight", "Shell_weight")]
tol_mass <- 1e-10
any_over <- apply(components, 1, max) > X + tol_mass
sum_over <- rowSums(components) > X + tol_mass
audit <- data.frame(
  Check = c("Missing cells", "Duplicate full rows beyond first occurrence",
            "Failed numeric or integer conversions", "Unknown sex codes",
            "Negative numeric entries", "Zero shell heights",
            "Diameter greater than length", "Height greater than diameter",
            "Any single component heavier than whole",
            "Three component masses sum above whole",
            "Records outside any 1.5-IQR fence"),
  Count = c(sum(is.na(d)), sum(duplicated(d)), bad_numeric + bad_ring,
            bad_sex, sum(nums < 0), sum(d$Height == 0),
            sum(d$Diameter > L), sum(d$Height > d$Diameter),
            sum(any_over), sum(sum_over), sum(rowSums(flags) > 0)))
show_table(audit, "Checks on released records. Flag counts may overlap.", 0)


# Continuous summaries and recorded class frequencies
stats_row <- function(v) {
  q <- unname(quantile(v, c(0.25, 0.5, 0.75), type = 7))
  c(Mean = mean(v), Median = q[2], Var = popvar(v), SD = sqrt(popvar(v)),
    Min = min(v), Q1 = q[1], Q3 = q[3], Max = max(v), IQR = q[3] - q[1])
}
description <- as.data.frame(t(vapply(nums, stats_row, numeric(9))))
description <- cbind(Variable = vnames, description)
show_table(description[c("Variable", "Mean", "Median", "Var", "SD")],
           "Empirical centers and spreads. Variances use squared units.")
ranges <- description[c("Variable", "Min", "Q1", "Q3", "Max", "IQR")]
ranges$Flagged <- as.integer(colSums(flags))
show_table(ranges, "Ranges, quartiles, and counts beyond Tukey fences.")
sex_counts <- table(S)
show_table(data.frame(Group = names(sex_counts), Count = as.integer(sex_counts),
                      Probability = as.numeric(sex_counts) / N),
           "Frequency distribution of the recorded sex and maturity classes.")


# Exploratory plots
pdf("APM1110_Abalone_Figures.pdf", width = 8.2, height = 4.8)
style(2, 2)
barplot(sex_counts, col = pal, border = NA, ylab = "Specimens",
        xlab = "Recorded class", main = "Recorded classes")
hr <- seq(min(Rings) - 0.5, max(Rings) + 0.5, by = 1)
hist(Rings, breaks = hr, col = pal[2], border = "white", xlab = "Rings",
     ylab = "Specimens", main = "Shell-ring counts")
boxplot(X ~ S, col = pal, outline = TRUE, pch = 1, cex = 0.45,
        xlab = "Recorded class", ylab = "Whole weight (WU)",
        main = "Whole weight by class")
plot(L, X, pch = 16, cex = 0.45, col = adjustcolor(teal, 0.24),
     xlab = "Shell length (LU)", ylab = "Whole weight (WU)",
     main = "Length and whole weight")


# II. Empirical law and ECDF
support <- sort(unique(X))
counts <- tabulate(match(X, support), nbins = length(support))
weight_law <- data.frame(Weight = support, Frequency = counts,
                         Mass = counts / N, CDF = cumsum(counts) / N)
Fx <- ecdf(X)
Y <- log1p(X)
Fy <- ecdf(Y)
midpoints <- head(support, -1) + diff(support) / 2
y_check <- c(-1, 0, log1p(midpoints), log1p(max(X)) + 1)
stopifnot(equal(Fx(support), weight_law$CDF), equal(sum(weight_law$Mass), 1),
          equal(Fy(y_check), Fx(expm1(y_check))))
at <- unique(c(1L, 2L, match(median(X), support), length(support)))
show_table(weight_law[at, ], "Selected atoms from the complete empirical law.")


# LOTUS and empirical moments
p <- weight_law$Mass
u <- weight_law$Weight
mu_x <- sum(u * p)
mu_y <- sum(log1p(u) * p)
m2_x <- sum(u^2 * p)
m2_y <- sum(log1p(u)^2 * p)
vx <- sum((u - mu_x)^2 * p)
vy <- sum((log1p(u) - mu_y)^2 * p)
stopifnot(equal(mu_x, mean(X)), equal(mu_y, mean(Y)),
          equal(m2_x, mean(X^2)), equal(vx, m2_x - mu_x^2),
          equal(vy, m2_y - mu_y^2), equal(vx, popvar(X)),
          equal(vy, popvar(Y)), equal(vx, (N-1) / N * var(X)))
shape <- rbind("X, whole weight" = c(mean(X), median(X), sqrt(vx),
                                       IQR(X), skew(X)),
               "Y, log(1 + X)" = c(mean(Y), median(Y), sqrt(vy),
                                     IQR(Y), skew(Y)))
print(c(EX = mu_x, EY = mu_y, EX2 = m2_x, EY2 = m2_y,
        VarX = vx, VarY = vy))
colnames(shape) <- c("Mean", "Median", "SD", "IQR", "Skewness")
show_table(shape, "Location, spread, and third standardized moment.", rows = TRUE)


# Moment generating function
mgf <- function(v, t) mean(exp(t * v))
t_grid <- c(-0.2, -0.1, 0, 0.1, 0.2)
mx_grid <- vapply(t_grid, function(t) mgf(X, t), numeric(1))
show_table(data.frame(t = t_grid, MGF = mx_grid),
           "Whole-weight empirical MGF at five arguments.")
# Check analytic derivatives against central finite differences.
h <- 1e-4
m0 <- mgf(X, 0)
d1 <- (mgf(X, h) - mgf(X, -h)) / (2 * h)
d2 <- (mgf(X, h) - 2 * m0 + mgf(X, -h)) / h^2
mgf_check <- data.frame(
  Quantity = c("MGF at zero", "First derivative", "Second derivative",
               "Variance from derivatives"),
  Analytic = c(1, sum(u * p), sum(u^2 * p), m2_x - mu_x^2),
  Numerical = c(m0, d1, d2, d2 - d1^2))
stopifnot(equal(m0, 1), equal(d1, mu_x, 1e-6), equal(d2, m2_x, 1e-6),
          equal(d2 - d1^2, vx, 1e-6))
show_table(mgf_check, "Derivative identities and an independent numerical check.")


# Comparing original and transformed distributions
style(2, 2)
values <- list(X, Y)
labels <- c("Whole weight (WU)", "log(1 + whole weight in WU)")
titles <- c("Original", "Log-transformed")
for (j in 1:2) {
  v <- values[[j]]
  sm <- density(v, from = min(v), to = max(v))
  hv <- hist(v, breaks = 30, plot = FALSE)
  plot(hv, freq = FALSE, col = pal[1], border = "white",
       ylim = c(0, 1.1 * max(hv$density, sm$y)), main = titles[j],
       xlab = labels[j], ylab = "Density")
  lines(sm, col = teal, lwd = 2)
  abline(v = median(v), col = rust, lty = 2)
}
for (j in 1:2) {
  v <- values[[j]]
  plot(ecdf(v), verticals = TRUE, do.points = FALSE, col = teal,
       main = paste(titles[j], "ECDF"), xlab = labels[j],
       ylab = "Cumulative probability")
  abline(v = median(v), col = rust, lty = 2)
}


# III. Quantile categories
tertiles <- function(v) {
  unname(quantile(v, c(1/3, 2/3), type = 7))
}
ql <- tertiles(L)
qw <- tertiles(X)
levels3 <- c("Low", "Medium", "High")
category <- function(v, q) {
  cut(v, breaks = c(-Inf, q, Inf), labels = levels3, right = TRUE)
}
CL <- category(L, ql)
CW <- category(X, qw)


# Joint and marginal probabilities
freq <- table(Length = CL, Weight = CW)
joint <- freq / N
pl <- rowSums(joint)
pw <- colSums(joint)
stopifnot(sum(freq) == N, equal(sum(joint), 1),
          equal(sum(pl), 1), equal(sum(pw), 1),
          equal(pl, as.numeric(table(CL)) / N),
          equal(pw, as.numeric(table(CW)) / N))
bounds <- data.frame(Measurement = c("Length (LU)", "Whole weight (WU)"),
                     Lower = c(ql[1], qw[1]), Upper = c(ql[2], qw[2]))
show_table(bounds, "Lower and upper tertile cutoffs.")
show_table(as.matrix(freq), "Joint frequencies. Rows are length; columns are weight.",
           digits = 0, rows = TRUE)
joint_margins <- rbind(cbind(joint, Marginal = pl), Marginal = c(pw, 1))
show_table(joint_margins, "Empirical joint PMF and its two marginal distributions.",
           rows = TRUE)


# Joint probability heatmap
style()
par(mar = c(3.9, 4.6, 2.2, 1.1))
shades <- colorRampPalette(c("#F2F6F4", "#8BC0B5", "#17525B"))(101)
plot.new()
plot.window(xlim = c(.5, 3.5), ylim = c(.5, 3.5), xaxs = "i", yaxs = "i")
for (i in 1:3) for (j in 1:3) {
  share <- joint[i, j] / max(joint)
  rect(j-.5, i-.5, j+.5, i+.5, col = shades[1 + round(100 * share)],
       border = "white", lwd = 3)
  text(j, i, f(joint[i, j]), font = 2, cex = 1.25,
       col = if (share > .65) "white" else "#19383F")
}
axis(1, 1:3, labels = levels3, tick = FALSE)
axis(2, 1:3, labels = levels3, tick = FALSE)
title(main = "Probability of each length and weight combination",
      xlab = "Whole-weight category", ylab = "Length category")


# IV.A. Conditional weight categories
cond <- sweep(joint, 1, pl, "/")
stopifnot(equal(rowSums(cond), rep(1, 3)),
          equal(cond, prop.table(freq, margin = 1)))
show_table(cbind(cond, Sum = rowSums(cond)),
           "Weight probabilities within each length category.", rows = TRUE)


# Conditional probability bars
style()
par(mar = c(3.7, 4.0, 2.0, 5.5), xpd = NA)
barplot(t(cond), col = pal, border = "white", ylim = c(0, 1),
        space = 0.35, ylab = "Conditional probability", xlab = "Length category",
        main = "Weight composition by length", names.arg = levels3)
legend("topright", inset = c(-.25, 0), legend = levels3, fill = pal,
       border = NA, bty = "n", cex = .86, title = "Weight")


# IV.B. Whole weight given sex
by_sex <- split(X, S)
groups <- data.frame(Class = names(by_sex), N = lengths(by_sex),
                     Mean = sapply(by_sex, mean),
                     Variance = sapply(by_sex, popvar))
groups$SD <- sqrt(groups$Variance)
stopifnot(sum(groups$N) == N, equal(sum(groups$Mean * groups$N / N), mu_x))
show_table(groups, "Whole weight by recorded class. Variance is in squared WU.")
female <- by_sex[["Female"]]


# Conditional densities
style()
bw <- bw.nrd0(X)
dens_sex <- lapply(by_sex, function(v) density(v, bw = bw, from = 0,
                                                to = max(X), n = 512))
cols <- c(slate, rust, teal)
plot(NA, xlim = c(0, max(X)), ylim = c(0, max(sapply(dens_sex,
       function(z) max(z$y))) * 1.05), xlab = "Whole weight (WU)",
     ylab = "Within-class density", main = "Whole weight by recorded class")
for (i in seq_along(dens_sex)) {
  lines(dens_sex[[i]], col = cols[i], lty = i, lwd = 2)
}
legend("topright", legend = names(by_sex), col = cols, lty = 1:3,
       lwd = 2, bty = "n")


# IV.C. Independence comparison
product <- outer(pl, pw)
dimnames(product) <- dimnames(joint)
residual <- joint - product
show_table(as.matrix(joint), "Observed joint probabilities.", rows = TRUE)
show_table(product, "Joint probabilities implied by independent marginals.",
           rows = TRUE)
show_table(as.matrix(residual), "Observed minus independent probabilities.",
           rows = TRUE)
stopifnot(equal(sum(product), 1), equal(rowSums(residual), rep(0, 3)),
          equal(colSums(residual), rep(0, 3)), max(abs(residual)) > 1e-10)


# IV.D. Independently resampled versus paired sums
draws <- 10000L
# Two distinct sampling operations implement the empirical product law.
a_draw <- sample(A, draws, replace = TRUE)
b_draw <- sample(B, draws, replace = TRUE)
z_ind <- a_draw + b_draw
z_pair <- A + B
cov_ab <- mean((A - mean(A)) * (B - mean(B)))
ind_var <- popvar(A) + popvar(B)
pair_var <- ind_var + 2 * cov_ab
sum_stats <- data.frame(
  Distribution = c("Paired records (empirical)", "Independent (exact)",
                   "Independent (simulation)"),
  Mean = c(mean(z_pair), mean(A) + mean(B), mean(z_ind)),
  Variance = c(popvar(z_pair), ind_var, popvar(z_ind)))
sum_stats$SD <- sqrt(sum_stats$Variance)
stopifnot(equal(popvar(z_pair), pair_var),
          equal(mean(z_pair), mean(A) + mean(B)))
show_table(sum_stats, "Mean (WU), variance (squared WU), and SD (WU) of sums.")


# MGF multiplication
sum_mgf <- data.frame(
  t = t_grid,
  Product = vapply(t_grid, function(t) mgf(A, t) * mgf(B, t), numeric(1)),
  Simulated = vapply(t_grid, function(t) mgf(z_ind, t), numeric(1)),
  Paired = vapply(t_grid, function(t) mgf(z_pair, t), numeric(1)))
show_table(sum_mgf, "Exact product MGF, independent simulated MGF, and paired MGF.",
           digits = 6)


# Distributions of sums
style(2, 2)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE))
limits <- range(c(0, z_pair, z_ind))
br <- pretty(limits, n = 30)
hp <- hist(z_pair, breaks = br, plot = FALSE)
hi <- hist(z_ind, breaks = br, plot = FALSE)
top <- max(hp$density, hi$density) * 1.07
for (j in 1:2) {
  hv <- list(hp, hi)[[j]]
  plot(hv, freq = FALSE, xlim = range(br), ylim = c(0, top),
       col = c(pal[2], "#D8A27C")[j], border = "white",
       xlab = "Sum of weights (WU)", ylab = "Density",
       main = c("Original pairs", "Independent draws")[j])
}
both_bw <- bw.nrd0(c(z_pair, z_ind))
dp <- density(z_pair, bw = both_bw, from = 0, to = max(br))
di <- density(z_ind, bw = both_bw, from = 0, to = max(br))
plot(dp, main = "Density comparison", xlab = "Sum of weights (WU)",
     ylab = "Density", ylim = c(0, max(dp$y, di$y)*1.07), col = teal, lwd = 2)
lines(di, col = rust, lwd = 2, lty = 2)
legend("topright", c("Paired", "Independent"), col = c(teal, rust),
       lty = 1:2, lwd = 2, bty = "n")


# V.A. Bounds and observed probabilities
mu_r <- mean(Rings)
v_r <- popvar(Rings)
sd_r <- sqrt(v_r)
a <- 15
k <- 4
markov_event <- Rings >= a
cheb_event <- abs(Rings - mu_r) >= k
bounds_r <- data.frame(
  Event = c("R at least 15", "Distance from mean at least 4"),
  Count = c(sum(markov_event), sum(cheb_event)),
  Empirical = c(mean(markov_event), mean(cheb_event)),
  Bound = c(mu_r / a, v_r / k^2))
stopifnot(all(bounds_r$Empirical <= bounds_r$Bound))
show_table(bounds_r, "Observed event probabilities and their theoretical upper bounds.")


# V.B. Ring sample means
sizes <- c(10L, 30L, 50L, 100L)
reps <- 10000L
epsilon <- 1
# Each column is a fresh with-replacement sample of n specimens.
ring_means <- lapply(sizes, function(n) {
  samples <- matrix(sample(Rings, n * reps, replace = TRUE), nrow = n)
  colMeans(samples)
})
names(ring_means) <- as.character(sizes)
sampling <- data.frame(
  n = sizes, Reps = reps,
  Mean = vapply(ring_means, mean, numeric(1)),
  Variance = vapply(ring_means, popvar, numeric(1)),
  SD = vapply(ring_means, function(v) sqrt(popvar(v)), numeric(1)),
  TheoryVar = v_r / sizes,
  Pdev = vapply(ring_means, function(v) mean(abs(v-mu_r) >= epsilon),
                numeric(1)))
stopifnot(all(lengths(ring_means) == reps))
show_table(sampling, paste("Sampling distributions. Pdev is the fraction",
                           "at least one ring from the mean."))


# Sampling concentration
style()
boxplot(ring_means, col = pal[1], border = teal, outline = TRUE,
        pch = 16, cex = .35, xlab = "Sample size", ylab = "Mean rings",
        main = "Concentration of sample means")
abline(h = mu_r, col = rust, lwd = 1.6)
abline(h = mu_r + c(-epsilon, epsilon), col = slate, lty = 2)


# V.C. Standardized means
z_means <- Map(function(v, n) (v - mu_r) / (sd_r / sqrt(n)),
               ring_means, sizes)
z_stats <- data.frame(n = sizes,
  Mean = vapply(z_means, mean, numeric(1)),
  SD = vapply(z_means, function(z) sqrt(popvar(z)), numeric(1)),
  Skewness = vapply(z_means, skew, numeric(1)),
  Within196 = vapply(z_means, function(z) mean(abs(z) <= 1.96), numeric(1)))
show_table(z_stats, "Standardized means. Within196 is the fraction between -1.96 and 1.96.")


# Histograms relative to the normal curve
style(2, 2)
all_z <- unlist(z_means, use.names = FALSE)
bin_width <- .4
z_breaks <- seq(floor(min(all_z) / bin_width) * bin_width,
                ceiling(max(all_z) / bin_width) * bin_width, by = bin_width)
hz <- lapply(z_means, function(z) hist(z, breaks = z_breaks, plot = FALSE))
y_top <- max(dnorm(0), vapply(hz, function(h) max(h$density), numeric(1)))
for (j in seq_along(sizes)) {
  plot(hz[[j]], freq = FALSE, xlim = range(z_breaks), ylim = c(0, y_top*1.1),
       xlab = "Standardized mean", ylab = "Density", main = paste("n =", sizes[j]),
       col = pal[1], border = "white")
  curve(dnorm(x), add = TRUE, col = rust, lwd = 2)
}


# Normal quantile plots
style(2, 2)
for (j in seq_along(sizes)) {
  qqnorm(z_means[[j]], pch = 16, cex = .33, col = teal,
         main = paste("n =", sizes[j]), xlab = "Normal quantile",
         ylab = "Simulated quantile")
  abline(0, 1, col = rust, lwd = 1.5)
}


# Sample-mean tail probability and exact check
n_tail <- 30L
threshold <- 10.5
se30 <- sd_r / sqrt(n_tail)
z_cut <- (threshold - mu_r) / se30
normal_tail <- pnorm(z_cut, lower.tail = FALSE)
hits <- sum(ring_means[["30"]] >= threshold)
sim_tail <- hits / reps
mcse <- sqrt(sim_tail * (1 - sim_tail) / reps)
# Exact reference by addition of one integer count at a time.
ring_mass <- tabulate(Rings + 1L, nbins = max(Rings) + 1L) / N
support_r <- which(ring_mass > 0) - 1L
sum_mass <- 1
for (step in seq_len(n_tail)) {
  next_mass <- numeric(length(sum_mass) + max(Rings))
  for (r in support_r) {
    at <- seq_along(sum_mass) + r
    next_mass[at] <- next_mass[at] + ring_mass[r + 1L] * sum_mass
  }
  sum_mass <- next_mass
}
target_sum <- ceiling(n_tail * threshold)
exact_tail <- sum(sum_mass[(seq_along(sum_mass) - 1L) >= target_sum])
z_cc <- (target_sum - 0.5 - n_tail * mu_r) / (sd_r * sqrt(n_tail))
cc_tail <- pnorm(z_cc, lower.tail = FALSE)
stopifnot(equal(sum(sum_mass), 1), all(sum_mass >= 0))
tail_results <- data.frame(
  Method = c("CLT, uncorrected", "CLT, continuity corrected",
             "Simulation, 10,000 means", "Exact empirical resampling law"),
  Probability = c(normal_tail, cc_tail, sim_tail, exact_tail))
show_table(tail_results, "Probability of a mean of at least 10.5 rings at n = 30.")




# VI. Validation
stopifnot(identical(levels(S), c("Male", "Female", "Infant")),
          is.integer(Rings), all(Rings >= 0L),
          length(a_draw) == draws, length(b_draw) == draws,
          length(z_means) == 4L, all(lengths(z_means) == reps),
          all(tail_results$Probability >= 0 & tail_results$Probability <= 1),
          equal(sum((seq_along(sum_mass) - 1L) * sum_mass), n_tail * mu_r),
          equal(sum(((seq_along(sum_mass) - 1L) - n_tail * mu_r)^2 *
                    sum_mass), n_tail * v_r))










# Computational environment
print(sessionInfo())
invisible(dev.off())

