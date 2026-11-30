# ==============================================================================
# Modelling Extreme Temperatures with Normal Distributions
# Shannon Airport, 1956-1965 vs 2016-2025
#
# Pipeline:
#   1. Load 20 years of daily Met Eireann observations (7,300 days)
#   2. Convert daily mean temperatures to anomalies against a calendar-day
#      baseline, removing the seasonal cycle
#   3. Flag unusually warm/cold days with Tukey fences (Q1/Q3 -/+ 1.5 IQR)
#   4. Compare observed tail probabilities with fitted Normal predictions
#   5. Test day-to-day persistence of extreme days (Fisher's exact test)
#   6. Estimate the change in warm-day rate (Poisson rate ratio)
#   7. Produce the four figures used in the report
# ==============================================================================

# ------------------------------------------------------------------------------
library(readxl) # for reading in excel
library(ggplot2) # for figures

# convert excel dates to R
fix_date <- function(x) {
  if (inherits(x, "POSIXct")) as.Date(x)
  else as.Date(as.numeric(x), origin = "1899-12-30")
}

# place excel file in same folder as this script, and set the working
# directory to source file location

data_file <- "analysis_data.xlsx" # path to data file

# read in excel file, skipped first 29 rows since they only contain headings

shannon_early <- read_excel(data_file, sheet = 1, skip = 29)
shannon_early$date <- fix_date(shannon_early$day)

shannon_recent <- read_excel(data_file, sheet = 2, skip = 29)
shannon_recent$date <- fix_date(shannon_recent$day)

# rename min temp column since I initially named it incorrectly, but max
# was already named correctly

names(shannon_early)[5]  <- "min"
names(shannon_recent)[5] <- "min"

# ------------------------------------------------------------------------------
# Analysis

# daily mean temperature, calculated as (max + min) / 2
shannon_early$tmean  <- (as.numeric(shannon_early$max)
                         + as.numeric(shannon_early$min))  / 2
shannon_recent$tmean <- (as.numeric(shannon_recent$max)
                         + as.numeric(shannon_recent$min)) / 2

# drop 29 Feb
shannon_early$md  <- format(shannon_early$date, "%m-%d")
shannon_recent$md <- format(shannon_recent$date, "%m-%d")
shannon_early  <- shannon_early[shannon_early$md != "02-29", ]
shannon_recent <- shannon_recent[shannon_recent$md != "02-29", ]

# had to remove jan 1st since that would result in 11 years of data, and not 10
shannon_early <- shannon_early[shannon_early$date != as.Date("1966-01-01"), ]
shannon_recent <- shannon_recent[shannon_recent$date != as.Date("2026-01-01"), ]

# baseline, average daily mean for each calendar day in early period
baseline <- aggregate(tmean ~ md, data = shannon_early, FUN = mean)
names(baseline)[2] <- "base"

# anomalies, with baseline as early period
shannon_early  <- merge(shannon_early, baseline, by = "md")
shannon_recent <- merge(shannon_recent, baseline, by = "md")
shannon_early$anomaly  <- shannon_early$tmean  - shannon_early$base
shannon_recent$anomaly <- shannon_recent$tmean - shannon_recent$base

# put rows back in date order
shannon_early  <- shannon_early[order(shannon_early$date), ]
shannon_recent <- shannon_recent[order(shannon_recent$date), ]

# check to see if early anomaly is distributed around 0
mean(shannon_early$anomaly, na.rm = TRUE)

# estimate of warming
mean(shannon_recent$anomaly, na.rm = TRUE)

#-------------------------------------------------------------------------------
# calculating probabilities

x_e <- na.omit(shannon_early$anomaly) #removing NAs
x_r <- na.omit(shannon_recent$anomaly)

# boundaries from early period
q1 <- quantile(x_e, 0.25)
q3 <- quantile(x_e, 0.75)
iqr <- q3 - q1
upper <- unname(q3 + 1.5 * iqr)
lower <- unname(q1 - 1.5 * iqr)
upper; lower

# P(H) and P(C) from data:
# x > upper, < lower gives TRUE/FALSE for each day (TRUE = 1, FALSE = 0),
# so the mean is the proportion of days that are unusually warm/cold

mean(x_e > upper)
mean(x_r > upper)
mean(x_e < lower)
mean(x_r < lower)

# P(H) and P(C) predictions from Normal distribution
mu_e <- mean(x_e)
sd_e <- sd(x_e)
mu_r <- mean(x_r)
sd_r <- sd(x_r)

1 - pnorm(upper, mu_e, sd_e) # right tail probabilities
1 - pnorm(upper, mu_r, sd_r)
pnorm(lower, mu_e, sd_e) # left tail probabilities
pnorm(lower, mu_r, sd_r)

# counts to see how many outlier days there were
sum(x_e > upper)
sum(x_r > upper)
sum(x_e < lower)
sum(x_r < lower)

# ------------------------------------------------------------------------------
# extreme analysis on early data

# extreme day, unusually warm or unusually cold
early_ext <- shannon_early$anomaly > upper | shannon_early$anomaly < lower

# P(E today | E yesterday)
yesterday <- head(early_ext, -1)
today <- tail(early_ext, -1)

# 2x2 table of counts
tab <- table(yesterday, today)
tab
fisher.test(tab)

# conditional probabilities: each row divided by its row total
prop.table(tab, 1)

# P(E) on its own
mean(early_ext, na.rm = TRUE)

#-------------------------------------------------------------------------------
# extreme analysis on recent data

# extreme day, unusually warm or unusually cold
rec_ext <- shannon_recent$anomaly > upper | shannon_recent$anomaly < lower

# P(E today | E yesterday)
yesterday <- head(rec_ext, -1)
today <- tail(rec_ext, -1)

# 2x2 table of counts
tab <- table(yesterday, today)
tab
fisher.test(tab)

# conditional probabilities: each row divided by its row total
prop.table(tab, 1)

# P(E) on its own
mean(rec_ext, na.rm = TRUE)

# identified great freeze period from dec 1962 - feb 1963
shannon_early$date[shannon_early$anomaly < lower & !is.na(shannon_early$anomaly)]

# comparing persistence between periods
# rows are early, recent, columns are extreme tomorrow, not extreme tomorrow

persist <- matrix(c(18, 45 - 18,
                    37, 105 - 37), nrow = 2, byrow = TRUE)

fisher.test(persist)   # p = 0.58

# 95% confidence interval for the ratio of warm days (recent / early)
poisson.test(c(sum(x_r > upper), sum(x_e > upper)))   # CI about 7 to 57

# ------------------------------------------------------------------------------
# Figures

# combine both periods into one data frame

df <- data.frame(
  anomaly = c(x_e, x_r),
  period  = rep(c("1956-1965", "2016-2025"), c(length(x_e), length(x_r)))
)

# labels showing mean and sd for each panel

stats <- data.frame(
  period = c("1956-1965", "2016-2025"),
  label  = c(paste0("Mean = ", round(mu_e, 2), "°C\nSD = ", round(sd_e, 2), "°C"),
             paste0("Mean = ", round(mu_r, 2), "°C\nSD = ", round(sd_r, 2), "°C"))
)

counts <- data.frame(
  type   = rep(c("Cold days", "Warm days"), each = 2),
  period = rep(c("1956-1965", "2016-2025"), times = 2),
  observed = c(sum(x_e < lower), sum(x_r < lower),
               sum(x_e > upper), sum(x_r > upper)),
  predicted = c(length(x_e) * pnorm(lower, mu_e, sd_e),
                length(x_r) * pnorm(lower, mu_r, sd_r),
                length(x_e) * (1 - pnorm(upper, mu_e, sd_e)),
                length(x_r) * (1 - pnorm(upper, mu_r, sd_r)))
)

# figure 1. observed vs predicted counts
ggplot(counts, aes(x = type, y = observed, fill = period)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.8) +
  geom_point(aes(y = predicted),
             position = position_dodge(width = 0.9),
             shape = 4, size = 4, stroke = 1.5, show.legend = FALSE) +
  geom_text(aes(label = observed),
            position = position_dodge(width = 0.9),
            vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("1956-1965" = "palevioletred2",
                               "2016-2025" = "deepskyblue4")) +
  labs(x = NULL, y = "Number of days", fill = "Period",
       title = "Unusually cold and warm days by period",
       subtitle = "Bars = observed, × = predicted by fitted Normal") +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

# figure 2. histogram with fitted normal

ggplot(df, aes(x = anomaly)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "grey85", colour = "grey60") +
  stat_function(data = subset(df, period == "1956-1965"),
                fun = dnorm, args = list(mu_e, sd_e),
                colour = "palevioletred2", linewidth = 1) +
  stat_function(data = subset(df, period == "2016-2025"),
                fun = dnorm, args = list(mu_r, sd_r),
                colour = "deepskyblue4", linewidth = 1) +
  geom_vline(xintercept = c(lower, upper), linetype = "dashed") +
  geom_vline(xintercept = mu_e, colour = "palevioletred2", linetype = "dotted", linewidth = 0.9) +
  geom_vline(xintercept = mu_r, colour = "deepskyblue4", linetype = "dotted", linewidth = 0.9) +
  annotate("text", x = lower, y = Inf, vjust = 4.5, hjust = 1.1, size = 2.5,
           label = paste0("Cold day\n", round(lower, 1), "°C")) +
  annotate("text", x = upper, y = Inf, vjust = 4.5, hjust = -0.1, size = 2.5,
           label = paste0("Warm day\n", round(upper, 1), "°C")) +
  annotate("text", x = mu_e, y = 0.02, label = "μ early", colour = "palevioletred2",
           hjust = 1.1, size = 3) +
  annotate("text", x = mu_r, y = 0.02, label = "μ recent", colour = "deepskyblue4",
           hjust = -0.1, size = 3) +
  geom_label(data = stats, aes(x = Inf, y = Inf, label = label),
             hjust = 1.1, vjust = 1.2, size = 3) +
  facet_wrap(~ period, ncol = 1) +
  labs(x = "Anomaly (°C)", y = "Density", title = "Fitted Normal distributions") +
  theme(plot.title = element_text(size = 11, hjust = 0.5),
        axis.title = element_text(size = 9))

# figure 3. both fitted curves together
ggplot() +
  stat_function(fun = dnorm, args = list(mu_e, sd_e),
                aes(colour = "1956-1965"), linewidth = 1.2) +
  stat_function(fun = dnorm, args = list(mu_r, sd_r),
                aes(colour = "2016-2025"), linewidth = 1.2) +
  geom_vline(xintercept = c(lower, upper), linetype = "dashed") +
  geom_vline(xintercept = mu_e, colour = "palevioletred2", linetype = "dotted", linewidth = 0.9) +
  geom_vline(xintercept = mu_r, colour = "deepskyblue4", linetype = "dotted", linewidth = 0.9) +
  annotate("text", x = lower, y = Inf, vjust = 4.5, hjust = 1.1, size = 2.5,
           label = paste0("Cold day\n", round(lower, 1), "°C")) +
  annotate("text", x = upper, y = Inf, vjust = 4.5, hjust = -0.1, size = 2.5,
           label = paste0("Warm day\n", round(upper, 1), "°C")) +
  annotate("text", x = mu_e, y = 0.02, label = "μ (early)", colour = "palevioletred2",
           hjust = 1.1, size = 3) +
  annotate("text", x = mu_r, y = 0.02, label = "μ (recent)", colour = "deepskyblue4",
           hjust = -0.1, size = 3) +
  scale_colour_manual(values = c("1956-1965" = "palevioletred2",
                                 "2016-2025" = "deepskyblue4")) +
  xlim(-10, 10) +
  labs(x = "Anomaly (°C)", y = "Density", colour = "Period",
       title = "Fitted Normal distributions") +
  theme(aspect.ratio = 0.4,
        plot.title = element_text(size = 11, hjust = 0.5),
        axis.title = element_text(size = 9),
        legend.position = "inside",
        legend.position.inside = c(0.9, 0.8),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.4, "cm"),
        legend.background = element_rect(fill = "white", colour = "grey70"))

# figure 4. QQ-Plot

ggplot(df, aes(sample = anomaly, colour = period)) +
  stat_qq() +
  stat_qq_line(colour = "black") +
  scale_x_continuous(breaks = c(-2, 0, 2)) +
  scale_colour_manual(values = c("1956-1965" = "palevioletred2",
                                 "2016-2025" = "deepskyblue4")) +
  facet_wrap(~ period, labeller = as_labeller(c(
    "1956-1965" = "Early period (1956-1965)",
    "2016-2025" = "Recent period (2016-2025)"))) +
  labs(x = "Theoretical Normal quantiles", y = "Observed anomaly (°C)",
       title = "Normal Q-Q plots of temperature anomalies") +
  theme(legend.position = "none",
        plot.title = element_text(size = 11, hjust = 0.5),
        axis.title = element_text(size = 9))