# Modelling Extreme Temperatures with Normal Distributions

**Anomaly analysis of Shannon Airport weather data, 1956–1965 vs 2016–2025**

![R](https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white)
![ggplot2](https://img.shields.io/badge/ggplot2-visualisation-E377C2)
![Data](https://img.shields.io/badge/data-Met%20%C3%89ireann-0B6E4F)

A statistical modelling project that uses **7,300 days** of weather observations to measure how the risk of extreme temperatures at Shannon Airport has changed across six decades. The analysis models daily temperature anomalies with fitted Normal distributions, finds outliers with Tukey fences, and uses hypothesis tests to check whether extreme days persist and whether their rate has changed.

> **Research question:** How has the likelihood of unusually warm and cold days at Shannon changed between 1956–1965 and 2016–2025, and can they be modelled with a Normal distribution?

---

## Results at a glance

| | 1956–1965 | 2016–2025 |
|---|---:|---:|
| Mean temperature anomaly | 0.00 °C | **+1.13 °C** |
| Standard deviation | 2.44 °C | 2.64 °C |
| Unusually **warm** days | 5 | **90** |
| Unusually **cold** days | 40 | **15** |
| P(extreme day) | 1.2% | 2.9% |
| P(extreme tomorrow \| extreme today) | 40% | 35% |

- 🔥 **Warm extremes became 18 times more common** (Poisson rate ratio, 95% CI 7.4–56.8).
- ❄️ **Cold extremes fell by more than half**, from 40 days to 15. The distribution of extremes flipped from mostly cold to overwhelmingly warm.
- 📈 **The whole distribution shifted by +1.13 °C**, which is consistent with global warming trends.
- 🔗 **Extreme days cluster.** An extreme day makes the next day about 53× (early period) and 18× (recent period) more likely to be extreme as well (Fisher's exact test, p < 10⁻²³ in both periods). However, the strength of this persistence **did not change** between periods (p = 0.58).
- 📐 **A Normal fit describes typical days well but misses the tails.** It underestimated cold extremes and overestimated warm extremes in the early period, which Q-Q plots confirm.

---

## Methodology

```
 Raw daily data ─▶ Daily mean temp ─▶ Anomalies vs ─▶ Tukey fences ─▶ Normal fit vs ─▶ Persistence &
 (Met Éireann)     (max + min) / 2    calendar-day    flag extremes    observed tails    rate-change tests
                                      baseline
```

1. **Data**: daily max/min temperatures for two 10-year windows from Met Éireann's historical archive. 1956–1965 was a period of relative "global cooling", which makes it a natural baseline.
2. **De-seasonalising**: raw temperatures mix summer and winter into a distribution that isn't Normal. Each day is therefore converted to an **anomaly**, its departure from the average for that calendar day in the baseline period. This removes the seasonal cycle and lets every day of the year be modelled together.
3. **Defining "extreme"**: a day is unusually warm or cold if its anomaly falls outside the early-period **Tukey fences**, Q1 − 1.5·IQR (−6.2 °C) and Q3 + 1.5·IQR (+6.4 °C).
4. **Distribution fitting**: a Normal distribution is fitted to each period, and its predicted tail probabilities are compared with the observed frequencies, alongside Q-Q plots.
5. **Conditional probability**: P(extreme today | extreme yesterday) is estimated from 2×2 contingency tables and tested with **Fisher's exact test**, both within each period and between them.
6. **Rate change**: a **Poisson rate test** gives a confidence interval for how much more often warm extremes occur now.

---

## Visual results

### Observed vs. model-predicted extreme days
The bars show observed counts and × marks what the fitted Normal predicts. Warm extremes went from 5 to 90.

<p align="center"><img src="figures/fig1_observed_vs_predicted.png" alt="Observed vs predicted counts of unusually cold and warm days" width="50%"></p>

### Anomaly distributions with fitted Normal curves
Histograms of daily anomalies with fitted Normal curves and Tukey fences (dashed lines). The early period has a heavier cold tail than the Normal model allows.

<p align="center"><img src="figures/fig2_histograms_fitted_normal.png" alt="Histograms of temperature anomalies with fitted Normal curves" width="50%"></p>

### The +1.13 °C shift
Overlaying both fitted distributions shows the whole curve moving towards the warm-day fence.

<p align="center"><img src="figures/fig3_fitted_normal_curves.png" alt="Fitted Normal distributions for both periods" width="50%"></p>

### Testing the Normal assumption
Normal Q-Q plots for each period. Points bending away from the line at the ends show where the tails differ from a Normal distribution.

<p align="center"><img src="figures/fig4_qq_plots.png" alt="Normal Q-Q plots of temperature anomalies" width="50%"></p>

---

## Repository structure

```
├── analysis.R            # full pipeline: data cleaning, modelling, tests, figures
├── analysis_data.xlsx    # raw daily observations, one sheet per period
├── analysis_report.pdf   # full written report with discussion and limitations
└── figures/              # PNG outputs of the four figures
```

## Reproducing the analysis

```r
install.packages(c("readxl", "ggplot2"))   # ggplot2 >= 3.5.0
```

Put `analysis_data.xlsx` in the same folder as `analysis.R`, set that folder as the working directory, and run the script. It prints every statistic above and draws all four figures.

## Limitations

The data comes from a single weather station and covers two 10-year windows, whereas climate normals are normally based on 30 years. The baseline is also built from the early period itself. These results are therefore consistent with warming but don't prove it on their own. The [report](analysis_report.pdf) discusses these limitations in full.

## Data source

[Met Éireann historical data](https://www.met.ie/climate/available-data/historical-data), Shannon Airport station (52.690° N, 8.918° W).

