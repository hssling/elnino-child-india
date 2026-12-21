# Paper B development analyses D1-D4, as fixed in papers/B/development/analysis_plan_development.md
# (committed 213bbfe before any of these models was fitted). Post hoc; they change no pre-specified verdict.
# Writes papers/B/development/results_development.json (keys B.dev.*) and the aggregate table
# papers/B/development/development_models.csv. Aggregates only.
#
# Run from <repo>/models:  Rscript B/14_development.R
# Needs data/external/nfhs_subset/development_vars.parquet (python -I models/B/py/development_vars.py).

source("common/R/load.R")
source("B/R/fe.R")
source("B/R/prep.R")
source("B/R/io.R")
source("B/R/display.R")
for (f in c("01_descriptive.R", "02_birthweight.R", "03_growth.R", "04_morbidity.R", "05_enso.R",
            "06_mediation.R", "07_sensitivity.R", "08_results.R", "09_supplementary.R", "10_figure_data.R",
            "11_covariates.R", "12_precision.R"))
  source(file.path("B", f))

S <- "models/B/14_development.R"
OUT_DIR <- file.path(REPO_ROOT, "papers", "B", "development")
B_DEV <- file.path(B_SUBSET, "development_vars.parquet")
H4_DRY <- c("T1_dry", "T2_dry", "T3_dry")
H4_TMAX <- c("T1_tmax_anom", "T2_tmax_anom", "T3_tmax_anom")
PLACEBO <- c("placebo_dry", "placebo_tmax_anom")
FE_BW <- c("region_id", "birth_ym")
FE_HZ <- c("region_id", "birth_ym", "age_fe")
PLACEBO_BASE <- 15.3                     # g per 1 degree C, A1 base (plan D4e: half = 7.65)

load_dev <- function(d, path = B_DEV) {
  if (!file.exists(path)) stop(path, " not found: python -I models/B/py/development_vars.py", call. = FALSE)
  k <- data.table::as.data.table(arrow::read_parquet(path))
  same <- function(a, b) identical(as.integer(a), as.integer(b))
  ok <- nrow(k) == nrow(d) && identical(as.character(k$round), as.character(d$round)) &&
    same(k$v001, d$v001) && same(k$bidx, d$bidx) && same(k$b3, d$birth_cmc)
  if (!ok) stop("development_vars.parquet is not row-aligned with analysis_child.parquet", call. = FALSE)
  k[, .(partner_agri, mother_agri, mother_bmi, anc_visits, facility_delivery, state_weight)]
}

main <- function() {
  set.seed(SEED_B)
  d <- load_b()
  dv <- load_dev(d)
  for (c in names(dv)) data.table::set(d, j = c, value = as.numeric(dv[[c]]))
  # agricultural household: either parent in agriculture; NA if both unknown
  d[, agri_hh := data.table::fifelse(is.na(partner_agri) & is.na(mother_agri), NA_real_,
                                     as.numeric((partner_agri %in% 1) | (mother_agri %in% 1)))]
  # state-module weight rescaled to each round's state-module count (as the primary weights are rescaled)
  d[!is.na(agri_hh), sw := state_weight / sum(state_weight) * .N, by = round]
  # district agrarian share (state-weighted, pooled rounds; >= 30 state-module children)
  sh <- d[!is.na(agri_hh), .(agr_share = sum(sw * agri_hh) / sum(sw), n_sm = .N), by = region_id]
  sh[n_sm < 30, agr_share := NA_real_]
  d <- merge(d, sh[, .(region_id, agr_share)], by = "region_id", all.x = TRUE, sort = FALSE)
  d[, rural := as.numeric(!(urban %in% TRUE))]
  d[, interview_moy := ((as.integer(interview_cmc) - 1L) %% 12L) + 1L]
  d[, hot_interview := as.numeric(interview_moy %in% 3:6)]
  d[, age2459 := as.numeric(age_m >= 24)]
  d[, bw_card_n := as.numeric(bw_card %in% TRUE)]
  d[, s_bw_n := as.numeric(s_bw %in% TRUE)]
  for (w in c("T1", "T2", "T3")) {
    x <- d[[paste0(w, "_spi3")]]
    d[, (paste0(w, "_sev")) := as.numeric(x <= -1.5)]
    d[, (paste0(w, "_mod")) := as.numeric(x > -1.5 & x <= -1)]
    d[, (paste0(w, "_wet")) := as.numeric(x >= 1)]
  }
  win <- c("T1_spi3", "T2_spi3", "T3_spi3", "inf0_11_spi3", "inf12_23_spi3")
  d[, n_dry_win := rowSums(sapply(win, function(v) as.numeric(get(v) <= -1)))]
  d[, dry_win1 := as.numeric(n_dry_win == 1)]
  d[, dry_win2 := as.numeric(n_dry_win >= 2)]

  bw <- d[s_bw == TRUE]
  hz <- d[s_haz2459 == TRUE]
  zs <- wmean_sd(bw$agr_share, bw$weight)
  d[, agr_z := (agr_share - zs[["mean"]]) / zs[["sd"]]]
  bw <- d[s_bw == TRUE]; hz <- d[s_haz2459 == TRUE]
  iqr <- vapply(c(H4_DRY, "dry1000_2459", "recent12_dry"), function(v) {
    src <- if (v == "dry1000_2459") hz else if (v == "recent12_dry") d[bidx == 1] else bw
    exp_stats(src[[v]], src$weight)[["iqr"]]
  }, numeric(1))
  p1090 <- wquantile(bw$agr_z, bw$weight, c(0.10, 0.90))

  tabs <- list()
  keep <- function(t, analysis, spec = "") {
    .a <- analysis; .s <- spec
    t[, `:=`(analysis = .a, spec = .s)]
    tabs[[length(tabs) + 1L]] <<- t
    t
  }
  e <- list()
  ok_neg <- function(r) is.finite(r$hi) && r$hi < 0

  # ---- D1a: district agrarian share (primary rule)
  bwa <- bw[!is.na(agr_z)]; hza <- hz[!is.na(agr_z)]
  ix_bw <- paste0(H4_DRY, ":agr_z")
  t1 <- keep(run_model("D1a-bw", "bw_g", c(H4_DRY, ix_bw, H4_TMAX, COV), FE_BW, bwa, c(H4_DRY, ix_bw)), "D1a_bw")
  t2 <- keep(run_model("D1a-haz", "haz", c("dry1000_2459", "dry1000_2459:agr_z", COV), FE_HZ, hza,
                       c("dry1000_2459", "dry1000_2459:agr_z")), "D1a_haz")
  for (term in ix_bw) e[[sprintf("B.dev.d1a.bw.%s", sub(":agr_z", "", term))]] <-
    ent_row(row_of(t1, term), 1, S, sprintf("birth weight: interaction %s, g per SPI unit per SD of district agrarian share", term))
  e[["B.dev.d1a.haz.dry1000"]] <- ent_row(row_of(t2, "dry1000_2459:agr_z"), 3, S,
                                          "HAZ 24-59 m: interaction dry1000 x agrarian share, z per SPI unit per SD")
  sup_bw <- ok_neg(row_of(t1, "T2_dry:agr_z")) || ok_neg(row_of(t1, "T3_dry:agr_z"))
  sup_hz <- ok_neg(row_of(t2, "dry1000_2459:agr_z"))
  e[["B.dev.d1a.rule.bw"]] <- ent_text(if (sup_bw) "supported" else "not supported", S, "D1a rule, birth weight: T2 or T3 interaction < 0, CI excludes 0")
  e[["B.dev.d1a.rule.haz"]] <- ent_text(if (sup_hz) "supported" else "not supported", S, "D1a rule, HAZ 24-59 m: interaction < 0, CI excludes 0")
  e[["B.dev.d1a.n.bw"]] <- ent_int(row_of(t1, "T2_dry")$n, S, "n, D1a birth weight")
  e[["B.dev.d1a.n.haz"]] <- ent_int(row_of(t2, "dry1000_2459")$n, S, "n, D1a HAZ")
  e[["B.dev.d1a.n.dropped.bw"]] <- ent_int(sum(is.na(bw$agr_z)), S, "birth-weight children in districts without an agrarian share (< 30 state-module children)")
  e[["B.dev.d1a.n.districts"]] <- ent_int(sum(!is.na(sh$agr_share)), S, "districts with an agrarian share")
  e[["B.dev.d1a.share.p10"]] <- .ent(zs[["mean"]] + p1090[1] * zs[["sd"]], fmt_pct(zs[["mean"]] + p1090[1] * zs[["sd"]], 0), S, "agrarian share at the children-weighted 10th percentile, %")
  e[["B.dev.d1a.share.p90"]] <- .ent(zs[["mean"]] + p1090[2] * zs[["sd"]], fmt_pct(zs[["mean"]] + p1090[2] * zs[["sd"]], 0), S, "agrarian share at the children-weighted 90th percentile, %")
  e[["B.dev.d1a.share.sd"]] <- .ent(zs[["sd"]], fmt_num(100 * zs[["sd"]], 1), S, "SD of agrarian share (percentage points), birth-weight children")
  # effects at P10 / P90: re-centre agr_z and refit (the dryness main terms are then the effects there)
  for (pp in c(p10 = 1, p90 = 2)) {
    lab <- names(c(p10 = 1, p90 = 2))[pp]
    bwa[, agr_c := agr_z - p1090[pp]]; hza[, agr_c := agr_z - p1090[pp]]
    ta <- keep(run_model(paste0("D1a-bw-", lab), "bw_g", c(H4_DRY, paste0(H4_DRY, ":agr_c"), H4_TMAX, COV), FE_BW, bwa, H4_DRY),
               "D1a_bw_at", lab)
    for (term in c("T2_dry", "T3_dry")) {
      r <- row_of(ta, term); rc <- rescale_ci(r$est, r$lo, r$hi, iqr[[term]])
      e[[sprintf("B.dev.d1a.bw.%s.%s.per_iqr", lab, term)]] <- ent_ci(rc$est, rc$lo, rc$hi, 1, S,
        sprintf("birth weight (g) per IQR of %s at the %s of agrarian share", term, lab))
    }
    tb <- keep(run_model(paste0("D1a-haz-", lab), "haz", c("dry1000_2459", "dry1000_2459:agr_c", COV), FE_HZ, hza, "dry1000_2459"),
               "D1a_haz_at", lab)
    r <- row_of(tb, "dry1000_2459"); rc <- rescale_ci(r$est, r$lo, r$hi, iqr[["dry1000_2459"]])
    e[[sprintf("B.dev.d1a.haz.%s.per_iqr", lab)]] <- ent_ci(rc$est, rc$lo, rc$hi, 3, S,
      sprintf("HAZ 24-59 m per IQR of 1,000-day dryness at the %s of agrarian share", lab))
  }

  # ---- D1b: agricultural household (state-module subsample, state weights)
  bws <- bw[!is.na(agri_hh)]; hzs <- hz[!is.na(agri_hh)]
  t3 <- keep(run_model("D1b-bw", "bw_g", c(H4_DRY, "agri_hh", "T2_dry:agri_hh", "T3_dry:agri_hh", H4_TMAX, COV), FE_BW, bws,
                       c("T2_dry", "T3_dry", "T2_dry:agri_hh", "T3_dry:agri_hh"), weights = ~sw), "D1b_bw")
  t4 <- keep(run_model("D1b-haz", "haz", c("dry1000_2459", "agri_hh", "dry1000_2459:agri_hh", COV), FE_HZ, hzs,
                       c("dry1000_2459", "dry1000_2459:agri_hh"), weights = ~sw), "D1b_haz")
  for (term in c("T2_dry:agri_hh", "T3_dry:agri_hh"))
    e[[sprintf("B.dev.d1b.bw.%s", sub(":agri_hh", "", term))]] <- ent_row(row_of(t3, term), 1, S, paste("birth weight: interaction", term, "g per SPI unit"))
  e[["B.dev.d1b.haz.dry1000"]] <- ent_row(row_of(t4, "dry1000_2459:agri_hh"), 3, S, "HAZ 24-59 m: interaction dry1000 x agricultural household")
  e[["B.dev.d1b.n.bw"]] <- ent_int(row_of(t3, "T2_dry")$n, S, "n, D1b birth weight (state module)")
  e[["B.dev.d1b.n.haz"]] <- ent_int(row_of(t4, "dry1000_2459")$n, S, "n, D1b HAZ (state module)")
  e[["B.dev.d1b.share_agri"]] <- ent_pct(sum(bws$sw * bws$agri_hh) / sum(bws$sw), S, "share of state-module birth-weight children in agricultural households, %", 0)

  # ---- D1c: rural residence
  t5 <- keep(run_model("D1c-bw", "bw_g", c(H4_DRY, "T2_dry:rural", "T3_dry:rural", H4_TMAX, COV), FE_BW, bw,
                       c("T2_dry:rural", "T3_dry:rural")), "D1c_bw")
  t6 <- keep(run_model("D1c-haz", "haz", c("dry1000_2459", "dry1000_2459:rural", COV), FE_HZ, hz, "dry1000_2459:rural"), "D1c_haz")
  for (term in c("T2_dry:rural", "T3_dry:rural"))
    e[[sprintf("B.dev.d1c.bw.%s", sub(":rural", "", term))]] <- ent_row(row_of(t5, term), 1, S, paste("birth weight: interaction", term, "g per SPI unit"))
  e[["B.dev.d1c.haz.dry1000"]] <- ent_row(row_of(t6, "dry1000_2459:rural"), 3, S, "HAZ 24-59 m: interaction dry1000 x rural")

  # ---- D2: severity
  cats <- as.vector(outer(c("T1", "T2", "T3"), c("_sev", "_mod", "_wet"), paste0))
  t7 <- keep(run_model("D2a-bw", "bw_g", c(cats, H4_TMAX, COV), FE_BW, bw, cats), "D2a_bw")
  for (term in cats) e[[sprintf("B.dev.d2a.%s", term)]] <- ent_row(row_of(t7, term), 1, S, paste("birth weight (g),", term, "vs near-normal SPI-3"))
  for (w in c("T1", "T2", "T3")) for (k in c("_sev", "_mod"))
    e[[sprintf("B.dev.d2a.share.%s%s", w, k)]] <- ent_pct(sum(bw$weight * bw[[paste0(w, k)]], na.rm = TRUE) / sum(bw$weight[!is.na(bw[[paste0(w, k)]])]), S,
                                                          paste("weighted share of birth-weight children,", w, k), 1)
  det <- ok_neg(row_of(t7, "T2_sev")) || ok_neg(row_of(t7, "T3_sev"))
  e[["B.dev.d2a.rule"]] <- ent_text(if (det) "detected" else "not detected", S, "D2a rule: T2 or T3 severe-deficit coefficient < 0, CI excludes 0")
  e[["B.dev.d2a.n"]] <- ent_int(row_of(t7, "T2_sev")$n, S, "n, D2a")
  t8 <- keep(run_model("D2b-haz", "haz", c("dry_win1", "dry_win2", COV), FE_HZ, hz, c("dry_win1", "dry_win2")), "D2b_haz")
  e[["B.dev.d2b.win1"]] <- ent_row(row_of(t8, "dry_win1"), 3, S, "HAZ 24-59 m, one dry window vs none")
  e[["B.dev.d2b.win2"]] <- ent_row(row_of(t8, "dry_win2"), 3, S, "HAZ 24-59 m, two or more dry windows vs none")
  e[["B.dev.d2b.share.win2"]] <- ent_pct(sum(hz$weight * hz$dry_win2, na.rm = TRUE) / sum(hz$weight[!is.na(hz$dry_win2)]), S, "weighted share with two or more dry windows, %", 1)
  e[["B.dev.d2b.rule"]] <- ent_text(if (ok_neg(row_of(t8, "dry_win2"))) "detected" else "not detected", S, "D2b rule: two-or-more coefficient < 0, CI excludes 0")

  # ---- D3: pathways
  mom <- d[bidx == 1]
  t9 <- keep(run_model("D3a-bmi", "mother_bmi", c("recent12_dry", "recent12_tmax_anom", COV), c("region_id", "interview_ym"),
                       mom[!is.na(mother_bmi)], "recent12_dry", cluster = ~region_id + interview_ym), "D3a_bmi")
  r <- row_of(t9, "recent12_dry"); rc <- rescale_ci(r$est, r$lo, r$hi, iqr[["recent12_dry"]])
  e[["B.dev.d3a.bmi.per_iqr"]] <- ent_ci(rc$est, rc$lo, rc$hi, 2, S, "mother's BMI (kg/m2) per IQR of 12-month dryness before interview")
  e[["B.dev.d3a.n"]] <- ent_int(r$n, S, "n mothers, D3a")
  t10 <- keep(run_model("D3b-anc", "anc_visits", c(H4_DRY, H4_TMAX, COV), FE_BW, mom[!is.na(anc_visits)], H4_DRY), "D3b_anc")
  t11 <- keep(run_model("D3c-fac", "facility_delivery", c(H4_DRY, H4_TMAX, COV), FE_BW, d[!is.na(facility_delivery)], H4_DRY), "D3c_fac")
  for (term in H4_DRY) {
    r <- row_of(t10, term); rc <- rescale_ci(r$est, r$lo, r$hi, iqr[[term]])
    e[[sprintf("B.dev.d3b.anc.%s.per_iqr", term)]] <- ent_ci(rc$est, rc$lo, rc$hi, 2, S, paste("antenatal visits per IQR of", term))
    r <- row_of(t11, term); rc <- rescale_ci(100 * r$est, 100 * r$lo, 100 * r$hi, iqr[[term]])
    e[[sprintf("B.dev.d3c.fac.%s.per_iqr", term)]] <- ent_ci(rc$est, rc$lo, rc$hi, 2, S, paste("facility delivery, percentage points per IQR of", term))
  }
  e[["B.dev.d3b.n"]] <- ent_int(row_of(t10, "T2_dry")$n, S, "n, D3b")
  e[["B.dev.d3c.n"]] <- ent_int(row_of(t11, "T2_dry")$n, S, "n, D3c")

  # ---- D4: heat placebo diagnosis
  # (ent_pct / fmt_pct take proportions and print percent)
  rhs_pl <- c(H4_DRY, H4_TMAX, PLACEBO, COV)
  t12 <- keep(run_model("D4a-sel", "s_bw_n", rhs_pl, FE_BW, d, "placebo_tmax_anom"), "D4a_sel")
  r <- row_of(t12, "placebo_tmax_anom")
  e[["B.dev.d4a.sel"]] <- ent_ci(100 * r$est, 100 * r$lo, 100 * r$hi, 2, S, "probability birth weight reported, percentage points per 1 C of post-birth heat")
  e[["B.dev.d4a.rule"]] <- ent_text(if (r$lo > 0 || r$hi < 0) "implicated" else "not implicated", S, "D4a rule: CI excludes 0")
  e[["B.dev.d4a.n"]] <- ent_int(r$n, S, "n, D4a")
  feats <- list(card = "bw_card_n", recall = "age2459", season = "hot_interview")
  for (nm in names(feats)) {
    v <- feats[[nm]]
    ix <- paste0("placebo_tmax_anom:", v)
    t <- keep(run_model(paste0("D4-", nm), "bw_g", c(rhs_pl, v, ix), FE_BW, bw, c("placebo_tmax_anom", ix)), "D4_ix", nm)
    rr <- row_of(t, ix)
    e[[sprintf("B.dev.d4.%s.ix", nm)]] <- ent_row(rr, 1, S, paste("placebo heat interaction with", v, "(g per 1 C)"))
    e[[sprintf("B.dev.d4.%s.ref", nm)]] <- ent_row(row_of(t, "placebo_tmax_anom"), 1, S, paste("placebo heat when", v, "= 0 (g per 1 C)"))
    # stratum estimate when v = 1: interact with (1 - v), so the main term is the effect at v = 1
    t1x <- keep(run_model(paste0("D4-", nm, "-1"), "bw_g", c(rhs_pl, v, paste0("placebo_tmax_anom:I(1 - ", v, ")")), FE_BW, bw,
                          "placebo_tmax_anom"), "D4_at1", nm)
    e[[sprintf("B.dev.d4.%s.at1", nm)]] <- ent_row(row_of(t1x, "placebo_tmax_anom"), 1, S, paste("placebo heat when", v, "= 1 (g per 1 C)"))
    e[[sprintf("B.dev.d4.%s.rule", nm)]] <- ent_text(if (rr$lo > 0 || rr$hi < 0) "implicated" else "not implicated", S,
                                                     "D4b-d rule: interaction CI excludes 0")
  }
  t13 <- keep(run_model("D4e-heap", "bw_g", rhs_pl, FE_BW, bw[bw_g %% 500 != 0], "placebo_tmax_anom"), "D4e_heap")
  r <- row_of(t13, "placebo_tmax_anom")
  e[["B.dev.d4e.placebo"]] <- ent_row(r, 1, S, "placebo heat, birth weights not at a multiple of 500 g (g per 1 C)")
  e[["B.dev.d4e.n"]] <- ent_int(r$n, S, "n, D4e")
  e[["B.dev.d4e.rule"]] <- ent_text(if (abs(r$est) < PLACEBO_BASE / 2 && r$lo <= 0 && r$hi >= 0) "implicated" else "not implicated", S,
                                    "D4e rule: |est| < 7.65 g and CI includes 0")
  e[["B.dev.d4e.share_heaped"]] <- ent_pct(sum(bw$weight[bw$bw_g %% 500 == 0]) / sum(bw$weight), S, "weighted share of birth weights at a multiple of 500 g, %", 1)

  tab <- data.table::rbindlist(tabs, fill = TRUE)
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  out_tab <- tab[, .(analysis, spec, model, outcome, term, est, lo, hi, n, fe, vcov_fixed)]
  check_aggregate_table("development_models", out_tab)
  data.table::fwrite(out_tab, file.path(OUT_DIR, "development_models.csv"))
  write_results(e, file.path(OUT_DIR, "results_development.json"))
  log_msg("14_development: wrote", length(e), "entries")
  invisible(e)
}

if (sys.nframe() == 0L) main()
