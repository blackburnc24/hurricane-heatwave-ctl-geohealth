STORM_TYPE <- "hurricane"

setwd(Sys.getenv("GEOHEALTH_PROJECT_DIR", unset = getwd()))
out_dir <- paste0("output_", STORM_TYPE)
dir.create(out_dir, showWarnings = FALSE)

library(tidyverse)
library(lubridate)
library(slider)
library(fixest)
library(MatchIt)
library(cobalt)

window <- 15L
outcomes <- c("total_mh", "suicide", "depressed", "anxiety", "selfharm", "substance", "loneliness")
south_state_fips <- c("10", "11", "12", "13", "24", "37", "45", "51", "54",
                      "01", "21", "28", "47", "05", "22", "40", "48")

as01 <- function(x) as.integer(replace_na(as.integer(x), 0L) == 1L)

df <- read.csv("ctl_county_day_counts.csv") %>%
  mutate(conv_date = as.Date(conv_date), fips = sprintf("%05d", as.integer(fips)))

pop_acs <- read_csv("county_population_ACS2023_5yr_OK_WV_MD_DE_DC.csv", show_col_types = FALSE) %>%
  transmute(fips = str_pad(as.character(fips), 5, "left", "0"), Population_acs = as.numeric(Population))

storm_year <- df %>%
  filter(storm_id != "", within_250km != 0,
         is_hurricane_day != 0 | is_tropical_storm_day != 0 | is_tropical_depression_day != 0) %>%
  group_by(storm_id) %>%
  summarise(storm_year = year(min(conv_date)), .groups = "drop")

df <- df %>%
  left_join(pop_acs, by = "fips") %>%
  left_join(storm_year, by = "storm_id") %>%
  mutate(
    year = year(conv_date),
    doy = yday(conv_date),
    state_fips = str_sub(fips, 1, 2),
    storm_id_unique = if_else(is.na(storm_year), "", paste0(storm_id, "_", storm_year)),
    log_pop = log(coalesce(Population_acs, as.numeric(Population))),
    within_250km = as01(within_250km),
    hw_day = as01(historical_heatwave_90th_2day_2day_dayof),
    hurr_day = as.integer(within_250km == 1L & as01(is_hurricane_day) == 1L),
    tc_day = as.integer(within_250km == 1L & (as01(is_hurricane_day) == 1L | as01(is_tropical_storm_day) == 1L | as01(is_tropical_depression_day) == 1L)),
    covid_period = as.integer(conv_date >= as.Date("2020-03-11") & conv_date <= as.Date("2023-05-11")),
    total_mh = suicide + depressed + anxiety + selfharm + substance + loneliness + grief + eating + relationship
  )

if (STORM_TYPE == "tc") df <- df %>% mutate(hurr_day = tc_day)

analysis_data <- df %>%
  filter(state_fips %in% south_state_fips, is.finite(log_pop)) %>%
  arrange(fips, conv_date)

treated_map <- analysis_data %>%
  filter(storm_id_unique != "", hurr_day == 1L) %>%
  group_by(storm_id_unique, fips) %>%
  summarise(cohort_date = min(conv_date), .groups = "drop") %>%
  mutate(treated = 1L)

compound_map <- treated_map %>%
  left_join(select(analysis_data, storm_id_unique, fips, conv_date, hw_day), by = c("storm_id_unique", "fips")) %>%
  mutate(rel = as.integer(conv_date - cohort_date)) %>%
  group_by(storm_id_unique, fips) %>%
  summarise(compound = as.integer(any(hw_day == 1L & rel >= 0L & rel <= window - 1L)), .groups = "drop")

analysis_data <- analysis_data %>%
  group_by(fips) %>%
  mutate(
    near_hurr14 = slide_int(hurr_day, ~ as.integer(any(.x == 1L)), .before = 14, .after = 14),
    near_hurr15 = slide_int(hurr_day, ~ as.integer(any(.x == 1L)), .before = 15, .after = 15),
    any_hw_pm15 = slide_int(hw_day, ~ as.integer(any(.x == 1L)), .before = 15, .after = 14),
    clean_hw_start = as.integer(hw_day == 1L & lag(hw_day, default = 0L) == 0L & near_hurr14 == 0L)
  ) %>%
  ungroup()

storm_bounds <- treated_map %>%
  group_by(storm_id_unique) %>%
  summarise(storm_start = min(cohort_date), last_exposure = max(cohort_date), .groups = "drop")

cohort_calendar <- map_dfr(seq_len(nrow(storm_bounds)), function(i) {
  tibble(
    storm_id_unique = storm_bounds$storm_id_unique[i],
    storm_start = storm_bounds$storm_start[i],
    conv_date = seq(storm_bounds$storm_start[i] - window, storm_bounds$last_exposure[i] + window - 1L, by = "day")
  )
})

stack_full <- analysis_data %>%
  select(fips, conv_date, year, doy, log_pop, hw_day, covid_period, all_of(outcomes)) %>%
  inner_join(cohort_calendar, by = "conv_date", relationship = "many-to-many") %>%
  left_join(treated_map, by = c("storm_id_unique", "fips")) %>%
  mutate(
    treated = coalesce(treated, 0L),
    rel_day = as.integer(conv_date - if_else(treated == 1L, cohort_date, storm_start)),
    post_hurr = as.integer(rel_day >= 0L)
  ) %>%
  filter(rel_day >= -window, rel_day <= window - 1L) %>%
  group_by(storm_id_unique, fips) %>%
  mutate(any_hw_in_window = as.integer(any(hw_day == 1L))) %>%
  ungroup() %>%
  left_join(compound_map, by = c("storm_id_unique", "fips")) %>%
  mutate(compound = coalesce(compound, 0L))

stack_hurr_only <- stack_full %>% filter(any_hw_in_window == 0L)
stack_total_compound <- stack_full %>%
  filter((treated == 1L & compound == 1L) | treated == 0L) %>%
  mutate(compound_treated = as.integer(treated == 1L))
stack_within_treated <- stack_full %>% filter(treated == 1L)

hw_cohorts <- analysis_data %>%
  filter(clean_hw_start == 1L) %>%
  distinct(cohort_date = conv_date) %>%
  mutate(hw_id = paste0("HW_", format(cohort_date, "%Y%m%d")))

hw_treated_map <- analysis_data %>%
  filter(clean_hw_start == 1L) %>%
  mutate(hw_id = paste0("HW_", format(conv_date, "%Y%m%d"))) %>%
  distinct(hw_id, fips) %>%
  mutate(hw_treated = 1L)

hw_all <- analysis_data %>%
  filter(near_hurr15 == 0L) %>%
  select(fips, conv_date, year, doy, log_pop, hw_day, covid_period, any_hw_pm15, all_of(outcomes)) %>%
  inner_join(crossing(hw_cohorts, rel_day = -window:(window - 1L)) %>% mutate(conv_date = cohort_date + rel_day),
             by = "conv_date", relationship = "many-to-many") %>%
  left_join(hw_treated_map, by = c("hw_id", "fips")) %>%
  mutate(hw_treated = coalesce(hw_treated, 0L)) %>%
  filter(hw_treated == 1L | any_hw_pm15 == 0L)

hw_pairs <- hw_all %>%
  group_by(hw_id, fips) %>%
  summarise(hw_treated = max(hw_treated), .groups = "drop")

n_treated <- hw_pairs %>% filter(hw_treated == 1L) %>% count(hw_id, name = "n_treated")

set.seed(42)
hw_keep <- hw_pairs %>%
  left_join(n_treated, by = "hw_id") %>%
  mutate(rand = if_else(hw_treated == 1L, 0, runif(n()))) %>%
  group_by(hw_id, hw_treated) %>%
  arrange(rand, .by_group = TRUE) %>%
  filter(hw_treated == 1L | row_number() <= 2L * n_treated) %>%
  ungroup() %>%
  select(hw_id, fips)

stack_hw_only <- hw_all %>%
  semi_join(hw_keep, by = c("hw_id", "fips")) %>%
  mutate(post_hw = as.integer(rel_day >= 0L)) %>%
  select(-any_hw_pm15)

run_model <- function(y, model, data, rhs, term, id, weights = NULL, weighting = "Unweighted") {
  fml <- as.formula(paste0(y, " ~ ", rhs, " | fips + year + doy + ", id))
  mod <- fepois(fml, data = data, offset = ~log_pop, cluster = "fips", glm.iter = 25, weights = weights)
  ct <- as.data.frame(summary(mod)$coeftable)
  if (!term %in% rownames(ct)) stop(term, " not estimated: ", model, ", ", y)
  est <- ct[term, "Estimate"]
  se <- ct[term, "Std. Error"]
  p <- round(ct[term, "Pr(>|z|)"], 4)
  data.frame(
    model = model, outcome = y, weighting = weighting,
    pct_change = round((exp(est) - 1) * 100, 2),
    ci_lower = round((exp(est - 1.96 * se) - 1) * 100, 2),
    ci_upper = round((exp(est + 1.96 * se) - 1) * 100, 2),
    p_value = p,
    n_obs = nobs(mod)
  )
}

rhs1 <- "treated * post_hurr + covid_period"
rhs2 <- "hw_treated * post_hw + covid_period"
rhs3 <- "treated * post_hurr * hw_day + covid_period"
rhs4 <- "compound_treated * post_hurr + covid_period"
rhs5 <- "compound * post_hurr + covid_period"

rows <- list()
for (y in outcomes) {
  rows[[length(rows) + 1]] <- run_model(y, "Model 1", stack_hurr_only, rhs1, "treated:post_hurr", "storm_id_unique")
  rows[[length(rows) + 1]] <- run_model(y, "Model 2", stack_hw_only, rhs2, "hw_treated:post_hw", "hw_id")
  rows[[length(rows) + 1]] <- run_model(y, "Model 3", stack_full, rhs3, "treated:post_hurr:hw_day", "storm_id_unique")
  rows[[length(rows) + 1]] <- run_model(y, "Model 4", stack_total_compound, rhs4, "compound_treated:post_hurr", "storm_id_unique")
  rows[[length(rows) + 1]] <- run_model(y, "Model 5", stack_within_treated, rhs5, "compound:post_hurr", "storm_id_unique")
}
did_results <- bind_rows(rows)
write.csv(did_results, file.path(out_dir, "did_results.csv"), row.names = FALSE)

pt_runs <- list(
  list("Model 1: Hurricane effect", stack_hurr_only, "treated", "storm_id_unique"),
  list("Model 2: Heatwave effect", stack_hw_only, "hw_treated", "hw_id"),
  list("S2: Compound vs hurricane-only", stack_within_treated, "compound", "storm_id_unique"),
  list("S1: Combined vs unexposed", stack_total_compound, "compound_treated", "storm_id_unique")
)

pt_rows <- list()
for (y in outcomes) {
  for (r in pt_runs) {
    fml <- as.formula(paste0(y, " ~ i(rel_day, ", r[[3]], ", ref = -1) + covid_period | fips + year + doy + ", r[[4]]))
    mod <- fepois(fml, data = r[[2]], offset = ~log_pop, cluster = "fips", glm.iter = 25)
    b <- coef(mod)
    pre <- grep("rel_day::-", names(b), value = TRUE)
    wald <- as.numeric(t(b[pre]) %*% solve(vcov(mod)[pre, pre]) %*% b[pre])
    pt_rows[[length(pt_rows) + 1]] <- data.frame(
      test = r[[1]], outcome = y, df = length(pre),
      wald_stat = round(wald, 3), p_value = round(pchisq(wald, length(pre), lower.tail = FALSE), 4)
    )
  }
}
write.csv(bind_rows(pt_rows), file.path(out_dir, "parallel_trends.csv"), row.names = FALSE)

match_covars <- c("log_pop", "pct_white", "pct_poverty", "pct_under18")
cut_main <- list(log_pop = 5, pct_poverty = 4, pct_white = 4, pct_under18 = 4)
cut_strict <- list(log_pop = 4, pct_poverty = 3, pct_white = 3, pct_under18 = 3)

pair_covars <- analysis_data %>%
  group_by(fips) %>%
  summarise(across(all_of(match_covars), ~ first(na.omit(.x))), .groups = "drop")

run_cem <- function(model, stack, treat, id, rhs, term, cut) {
  pairs <- stack %>%
    group_by(across(all_of(c(id, "fips")))) %>%
    summarise(across(all_of(treat), ~ max(as.integer(.x))), .groups = "drop") %>%
    left_join(pair_covars, by = "fips") %>%
    filter(complete.cases(across(all_of(match_covars)))) %>%
    group_by(.data[[id]]) %>%
    filter(any(.data[[treat]] == 1L) & any(.data[[treat]] == 0L)) %>%
    ungroup()

  m <- matchit(reformulate(match_covars, response = treat), data = pairs, method = "cem",
               cutpoints = cut, exact = reformulate(id))
  matched <- match.data(m, data = pairs)
  if (any(tapply(matched[[id]], matched$subclass, function(x) length(unique(x))) > 1)) stop("CEM subclass spans cohorts: ", model)

  bal <- as.data.frame(cobalt::bal.tab(m, un = TRUE, stats = "mean.diffs")$Balance)
  smd <- data.frame(model = model, covar = rownames(bal), smd_before = round(abs(bal$Diff.Un), 4), smd_after = round(abs(bal$Diff.Adj), 4))

  stack_use <- inner_join(stack, select(matched, all_of(c(id, "fips")), cem_weight = weights), by = c(id, "fips"))
  est <- map_dfr(outcomes, ~ run_model(.x, model, stack_use, rhs, term, id, weights = ~cem_weight, weighting = "CEM weighted"))
  list(est = est, smd = smd)
}

cem <- list(
  run_cem("Model 1", stack_hurr_only, "treated", "storm_id_unique", rhs1, "treated:post_hurr", cut_main),
  run_cem("Model 2", stack_hw_only, "hw_treated", "hw_id", rhs2, "hw_treated:post_hw", cut_main),
  run_cem("Model 3", stack_full, "treated", "storm_id_unique", rhs3, "treated:post_hurr:hw_day", cut_main),
  run_cem("Model 4", stack_total_compound, "compound_treated", "storm_id_unique", rhs4, "compound_treated:post_hurr", cut_main),
  run_cem("Model 5", stack_within_treated, "compound", "storm_id_unique", rhs5, "compound:post_hurr", cut_strict)
)

write.csv(bind_rows(did_results, map_dfr(cem, "est")), file.path(out_dir, "cem_results.csv"), row.names = FALSE)
write.csv(map_dfr(cem, "smd"), file.path(out_dir, "cem_balance.csv"), row.names = FALSE)
