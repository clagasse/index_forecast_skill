library(dplyr)
library(tidyr)
library(pacea)

stock_info <- read.csv("data/filtered_data/stock_info2026-01-05.csv")
prod_data  <- read.csv("data/filtered_data/salmon_productivity_compilation2026-01-05.csv")

source(file.path("tmp","get_index.R"))
source(file.path("tmp","crossValidation.R"))
load(file.path("tmp","oceanSSTData.RData"))  # loads oceanData_ERSST

source("v5_diagnostics.R")
source("v5_analysis_funs.R")

indices_seasonal <- list(
  PDO  = monthly_to_seasonal_wide(pdo, anomaly),
  NPGO = monthly_to_seasonal_wide(npgo, anomaly),
  ONI  = monthly_to_seasonal_wide(oni, anomaly),
  NPI  = monthly_to_seasonal_wide(npi_monthly, value),
  AO   = monthly_to_seasonal_wide(ao, anomaly),
  SOI  = monthly_to_seasonal_wide(soi, anomaly),
  MEI  = monthly_to_seasonal_wide(mei, anomaly)
)

# annual indices (will be replicated to seasons automatically)
indices_annual <- list(
  ALPI      = alpi,
  BI        = bi
)

# ====
# 1. DEFINE SPATIAL DOMAINS
# ====
spatial_domains <- list(
  "Full_NP"         = c(158, 246, 10, 62), # Original Burke et al. extent
  "Coastal_NEP"     = c(220, 246, 40, 62), # Coastal Northeast Pacific (BC/AK)
  "Salish_Sea_Plus" = c(230, 246, 47, 52), # Tight focus on Salish Sea/Vancouver Island
  "GoA_Focus"       = c(200, 235, 50, 62)  # Gulf of Alaska focus
)


# ====
# 4. RUN FOR ALL STOCKS
# ====

# Assuming you have:
# - prod_data (salmon_productivity_compilation)
# - stock_info (stock_info2026-01-05.csv)
# - oceanData_ERSST (loaded from oceanSSTData.RData)
# - pdo_seasonal, npgo_seasonal, oni_seasonal (monthly → seasonal)

# Filter to target stocks (e.g., BC Chinook with ≥15 years data)
target_stocks <- stock_info %>%
  filter(state == "BC", species == "Chinook") %>%
  distinct(stock.id, stock.name) %>%
  slice(1)

target_stocks <- stock_info %>%
  left_join(
    prod_data %>%
      group_by(stock.id) %>%
      summarise(n_years = sum(!is.na(recruits)), .groups = "drop"),
    by = "stock.id"
  ) %>%
  filter(
    region %in% c("South Coast", "Fraser"),
    (species != "Sockeye") | 
      (species == "Sockeye" & stock.name %in% c(
        "Chilko-Sockeye", "Early Stuart-Sockeye",
        "Harrison-Sockeye", "Late Shuswap-Sockeye",
        "Late Stuart-Sockeye"
      )),
    n_years >= 15
  ) %>%
  select(stock.id, stock.name, species, region, n_years)



# Run grid search for all stocks
results_list <- list()

for (i in seq_len(nrow(target_stocks))) {
  sid   <- target_stocks$stock.id[i]
  sname <- target_stocks$stock.name[i]
  
  message("Processing ", i, "/", nrow(target_stocks), ": ", sname)
  
  res <- tryCatch(
    run_index_comparison_spatial(
      prod_data = prod_data,
      stock_id = sid,
      stock_name = sname,
      oceanData = oceanData_ERSST,
      indices_seasonal = indices_seasonal,
      indices_annual = indices_annual,
      lags = 1:3,
      domains = spatial_domains
    ),
    error = function(e) {
      message("  ERROR: ", conditionMessage(e))
      NULL
    }
  )
  
  if (!is.null(res)) {
    results_list[[sid]] <- res
  }
}



#save(results_list, file = "index_comparison_spatial.Rds")

# ====
# 5. CONSOLIDATE and save RESULTS
# ====

comparison_all <- bind_rows(lapply(results_list, `[[`, "scores"))
all_cv         <- bind_rows(lapply(results_list, `[[`, "cv"))


saveRDS(
  list(
    comparison_all = comparison_all,
    all_cv     = all_cv,
    stock_info = stock_info,
    prod_data  = prod_data
  ),
  file = "analysis_outputs.rds"
)

# ====
# 6. IDENTIFY BEST MODELS PER STOCK
# ====

best_models <- comparison_all %>%
  filter(n >= 12) %>%               # Ensure minimum sample size
  filter(cor > 0) %>%               # Ignore negative correlations (likely noise)
  group_by(stock.id, stock) %>%
  # Option A: Still use Correlation but show RMSE
  slice_max(cor, n = 1, with_ties = FALSE) %>% 
  # Option B: Use RMSE (uncomment below to switch)
  #slice_min(rmse, n = 1, with_ties = FALSE) %>% 
  ungroup() %>%
  arrange(desc(cor))

print(best_models)

min_n <- 12

best_by_stock_model <- comparison_all %>%
  group_by(stock.id, stock, model) %>%
  # Optional: require positive association (esp. for CMISST)
  # filter(cor > 0) %>%
  slice_min(order_by = rmse, n = 1, with_ties = FALSE) %>%
  ungroup()



# ====
# 7. SUMMARY: Which domain wins most often?
# ====

domain_summary <- best_models %>%
  filter(model == "CMISST") %>%
  count(domain, sort = TRUE)

print(domain_summary)

# ====
# 8. Plot Diagnostics
# ====


dir.create("diagnostics", showWarnings = FALSE)

for (i in seq_len(nrow(target_stocks))) {
  sid   <- target_stocks$stock.id[i]
  sname <- target_stocks$stock.name[i]
  
  # Plot for one stock
  p <- plot_stock_diagnostics_full(
    sid = sid,
    stock_name = sname,
    all_cv = all_cv,
    all_scores = comparison_all
  )
  
  if (is.null(p)) next
  
  outfile <- file.path("diagnostics", paste0("diagnostics_", sname, ".pdf"))
  ggsave(outfile, p, width = 18, height = 16, units = "in")
}



# 9 . Cross-stock diagnostics ---------------------------------------------


# ====
# RELIABILITY REPORT: Best Model per Stock
# ====

min_n <- 12

# Find best CMISST config per stock (by RMSE)
cmisst_best <- comparison_all %>%
  filter(model == "CMISST", n >= min_n) %>%
  group_by(stock.id, stock) %>%
  slice_min(rmse, n = 1, with_ties = FALSE) %>%
  ungroup()

# Find best index per stock
index_best <- comparison_all %>%
  filter(model %in% c("PDO", "NPGO", "ONI"), n >= min_n) %>%
  group_by(stock.id, stock) %>%
  slice_min(rmse, n = 1, with_ties = FALSE) %>%
  ungroup()

# Combine and format
reliability_report <- bind_rows(
  cmisst_best %>% mutate(type = "CMISST"),
  index_best %>% mutate(type = "Best Index")
) %>%
  select(stock, type, model, domain, season, lag, 
         cor, rmse, bias, mase, dir_acc, n) %>%
  arrange(stock, type)

print(reliability_report)


p_reliability <- cmisst_best %>%
  ggplot(aes(x = rmse, y = bias, size = dir_acc, color = domain)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
  geom_vline(xintercept = median(cmisst_best$rmse, na.rm = TRUE), 
             linetype = 2, color = "grey50") +
  geom_point(alpha = 0.7) +
  scale_size_continuous(range = c(2, 8), labels = scales::percent) +
  labs(
    title = "CMISST Forecast Reliability by Stock",
    subtitle = "Best domain/season/lag per stock; ideal = low RMSE, near-zero bias, high directional accuracy",
    x = "RMSE (log1p recruits)",
    y = "Bias (mean prediction error)",
    size = "Directional\nAccuracy",
    color = "Best Domain"
  ) +
  theme_bw()

print(p_reliability)
ggsave("diagnostics/reliability_scatter.pdf", p_reliability, width = 10, height = 7)

mase_comparison <- bind_rows(
  cmisst_best %>% mutate(type = "CMISST"),
  index_best %>% mutate(type = "Best Index")
) %>%
  mutate(stock = fct_reorder(stock, mase))

p_mase <- mase_comparison %>%
  ggplot(aes(x = stock, y = mase, color = type, shape = type)) +
  geom_hline(yintercept = 1, linetype = 2, color = "red", linewidth = 0.8) +
  geom_point(size = 3, alpha = 0.8) +
  coord_flip() +
  scale_color_manual(values = c("CMISST" = "#1b9e77", "Best Index" = "#d95f02")) +
  labs(
    title = "Forecast Skill vs Naive Baseline (MASE)",
    subtitle = "MASE < 1 = model beats 'no-change' forecast; MASE > 1 = naive forecast is better",
    x = NULL, y = "MASE (Mean Absolute Scaled Error)",
    color = "Model Type", shape = "Model Type"
  ) +
  theme_bw()

print(p_mase)
ggsave("diagnostics/mase_comparison.pdf", p_mase, width = 10, height = 8)


p_dir_acc <- cmisst_best %>%
  mutate(stock = fct_reorder(stock, dir_acc)) %>%
  ggplot(aes(x = stock, y = dir_acc, fill = domain)) +
  geom_col() +
  geom_hline(yintercept = 0.5, linetype = 2, color = "red") +
  coord_flip() +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = "CMISST Directional Accuracy by Stock",
    subtitle = "% of years where model correctly predicted above/below average; >70% = reliable",
    x = NULL, y = "Directional Accuracy",
    fill = "Best Domain"
  ) +
  theme_bw()

print(p_dir_acc)
ggsave("diagnostics/directional_accuracy.pdf", p_dir_acc, width = 10, height = 8)


# 
# 
# p_dist_rmse <- best_by_stock_model %>%
#   mutate(model = factor(model, levels = c("CMISST","PDO","NPGO","ONI"))) %>%
#   ggplot(aes(x = model, y = rmse)) +
#   geom_violin(trim = TRUE, alpha = 0.25) +
#   geom_boxplot(width = 0.2, outlier.alpha = 0.3) +
#   geom_jitter(width = 0.12, alpha = 0.5, size = 1.8) +
#   labs(
#     title = "Best-per-stock LOOCV performance by model (RMSE)",
#     subtitle = paste0("Best config per stock/model chosen by min RMSE"),
#     x = NULL, y = "RMSE (log1p(recruits))"
#   ) +
#   theme_bw()
# p_dist_rmse
# 
# 
# best_cmisst <- best_by_stock_model %>%
#   filter(model == "CMISST") %>%
#   select(stock.id, stock, rmse_cmisst = rmse, cor_cmisst = cor)
# 
# best_index <- best_by_stock_model %>%
#   filter(model %in% c("PDO","NPGO","ONI")) %>%
#   group_by(stock.id, stock) %>%
#   slice_min(rmse, n = 1, with_ties = FALSE) %>%
#   ungroup() %>%
#   select(stock.id, stock, best_index_model = model, rmse_index = rmse, cor_index = cor)
# 
# hh <- best_cmisst %>%
#   inner_join(best_index, by = c("stock.id","stock")) %>%
#   mutate(win = rmse_cmisst < rmse_index)
# 
# p_h2h <- hh %>%
#   ggplot(aes(x = rmse_index, y = rmse_cmisst, color = best_index_model)) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey40") +
#   geom_point(size = 2.4, alpha = 0.9) +
#   labs(
#     title = "Head-to-head: CMISST vs best basin-scale index (per stock)",
#     subtitle = "Points below 1:1 line = CMISST lower RMSE (better)",
#     x = "Best index RMSE (PDO/NPGO/ONI)",
#     y = "CMISST RMSE"
#   ) +
#   theme_bw()
# p_h2h
# 
# 
# winners <- best_by_stock_model %>%
#   group_by(stock.id, stock) %>%
#   slice_min(rmse, n = 1, with_ties = FALSE) %>%
#   ungroup()
# 
# # Build a "best config" lookup per stock/model
# best_key <- best_by_stock_model %>%
#   select(stock.id, model, season, lag, domain)
# 
# # Join against all_cv to keep only the best configuration
# cv_best <- all_cv %>%
#   inner_join(best_key, by = c("stock.id","model","season","lag","domain"))
# 
# p_pool <- cv_best %>%
#   filter(!is.na(pred), !is.na(obs)) %>%
#   mutate(model = fct_relevel(model, "CMISST","PDO","NPGO","ONI")) %>%
#   ggplot(aes(x = obs, y = pred)) +
#   geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
#   geom_point(alpha = 0.25, size = 1.2) +
#   facet_wrap(~ model, scales = "free") +
#   labs(
#     title = "Pooled LOOCV: Observed vs Predicted (best config per stock)",
#     subtitle = "If this is a good forecasting tool, points should cluster around the 1:1 line",
#     x = "Observed log1p(recruits)",
#     y = "Predicted log1p(recruits)"
#   ) +
#   theme_bw()
# p_pool
# 
# 
# 
# 
# 
# 
# 
# # --- 1. Find the best CMISST config (any domain, season, or lag) ---
# cmisst_best_overall <- comparison_all %>%
#   filter(model == "CMISST", n >= min_n) %>%
#   group_by(stock.id, stock) %>%
#   # We pick the domain/season/lag that gives the lowest RMSE
#   slice_min(rmse, n = 1, with_ties = FALSE) %>% 
#   ungroup()
# 
# # --- 2. Find the best Basin-Scale Index (PDO/NPGO/ONI) ---
# index_best_overall <- comparison_all %>%
#   filter(model %in% c("PDO", "NPGO", "ONI"), n >= min_n) %>%
#   group_by(stock.id, stock) %>%
#   slice_min(rmse, n = 1, with_ties = FALSE) %>%
#   ungroup()
# 
# 
# p_rank_best <- cmisst_best_overall %>%
#   mutate(stock = fct_reorder(stock, rmse, .desc = TRUE)) %>%
#   ggplot(aes(x = stock, y = rmse, color = domain)) +
#   geom_point(size = 3) +
#   coord_flip() +
#   scale_color_brewer(palette = "Set1") +
#   labs(
#     title = "Best CMISST Performance by Stock",
#     subtitle = "Domain, Season, and Lag chosen automatically by minimum RMSE",
#     x = NULL, y = "LOOCV RMSE (log1p(recruits))",
#     color = "Winning Domain"
#   ) +
#   theme_bw()
# 
# print(p_rank_best)
# 
# 
# # Join the two best-of-breed datasets
# comparison_h2h <- cmisst_best_overall %>%
#   select(stock.id, stock, rmse_cmisst = rmse, domain_cmisst = domain) %>%
#   inner_join(
#     index_best_overall %>% select(stock.id, rmse_index = rmse, model_index = model),
#     by = "stock.id"
#   ) %>%
#   mutate(
#     improvement = rmse_index - rmse_cmisst,
#     stock = fct_reorder(stock, improvement)
#   )
# 
# p_comparison <- comparison_h2h %>%
#   ggplot(aes(x = stock, y = improvement, fill = improvement > 0)) +
#   geom_col() +
#   geom_hline(yintercept = 0, linetype = "dashed") +
#   coord_flip() +
#   scale_fill_manual(values = c("TRUE" = "#2ca25f", "FALSE" = "#de2d26"), 
#                     labels = c("Index Better", "CMISST Better")) +
#   labs(
#     title = "Does CMISST beat standard indices?",
#     subtitle = "Positive values = CMISST has lower error than best of PDO/NPGO/ONI",
#     x = NULL, y = "RMSE Improvement (Index RMSE - CMISST RMSE)",
#     fill = "Winner"
#   ) +
#   theme_bw()
# 
# print(p_comparison)
# 
# 
# p_domain_wins <- cmisst_best_overall %>%
#   count(domain) %>%
#   mutate(domain = fct_reorder(domain, n)) %>%
#   ggplot(aes(x = domain, y = n, fill = domain)) +
#   geom_col() +
#   coord_flip() +
#   guides(fill = "none") +
#   labs(
#     title = "Which Spatial Domains are most predictive?",
#     subtitle = "Count of stocks where this domain produced the lowest RMSE",
#     x = "Spatial Domain", y = "Number of Stocks"
#   ) +
#   theme_bw()
# 
# print(p_domain_wins)
