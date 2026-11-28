# =============================================================================
# 02_karya3_trends.R — Karya 3
# "Tracking progress: a reproducible R workflow for forest-loss and fire
#  indicators in East Kalimantan"
#
# Pertanyaan: kabupaten mana yang trennya naik signifikan, dan indikator apa
# yang layak dipantau sebuah program setiap bulan/tahun?
#
# Masukan (folder data/, hasil ekspor Google Earth Engine):
#   kab_annual_kaltim.csv  — kehilangan tutupan pohon per kabupaten per tahun
#   kab_fire_monthly.csv   — deteksi titik api FIRMS per kabupaten per bulan
#                            (opsional; bagian titik api dilewati kalau belum ada)
#
# Keluaran: output/tables/*.csv dan output/figures/*.png
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(stringr)
  library(purrr); library(ggplot2); library(scales); library(trend)
})

dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)

FIRST_YEAR <- 2001
LAST_YEAR  <- 2025
RECENT     <- 2016:2025   # jendela 10 tahun terakhir untuk uji tren kedua

# Urutan dan label kabupaten (nama geoBoundaries -> nama yang dipakai di Indonesia)
kab_label <- c(
  "Mahakam Hulu" = "Mahakam Ulu",
  "Kota Balikpapan" = "Balikpapan", "Kota Bontang" = "Bontang",
  "Kota Samarinda" = "Samarinda"
)
relabel <- function(x) ifelse(x %in% names(kab_label), kab_label[x], x)

# -----------------------------------------------------------------------------
# 1. Baca dan rapikan data
# -----------------------------------------------------------------------------
raw <- read_csv("data/kab_annual_kaltim.csv", show_col_types = FALSE)

loss_long <- raw |>
  select(kab_name, starts_with("loss_"), starts_with("lossprim_")) |>
  select(-starts_with("loss_in_"), -starts_with("loss_outside_")) |>
  pivot_longer(-kab_name, names_to = c("var", "year"),
               names_pattern = "(loss|lossprim)_(\\d{4})",
               values_to = "ha") |>
  mutate(year = as.integer(year)) |>
  pivot_wider(names_from = var, values_from = ha) |>
  rename(loss_ha = loss, loss_primary_ha = lossprim) |>
  left_join(raw |> select(kab_name, tc2000_ha, primary_ha, land_ha), by = "kab_name") |>
  mutate(kab = relabel(kab_name),
         loss_rate_pct = 100 * loss_ha / tc2000_ha,       # % tutupan pohon 2000
         share_primary_pct = 100 * loss_primary_ha / pmax(loss_ha, 1e-9))

# -----------------------------------------------------------------------------
# 2. Laporan kualitas data (Data quality assessment)
# -----------------------------------------------------------------------------
loss_cols <- grep("^loss_\\d{4}$", names(raw), value = TRUE)

dq <- tibble(
  check = c(
    "Jumlah kabupaten/kota",
    "Cakupan tahun",
    "Nilai kosong (NA) di seluruh tabel",
    "Nilai negatif",
    "Kehilangan total <= tutupan pohon 2000 (semua kabupaten)",
    "Kehilangan di hutan primer <= kehilangan total (semua baris)",
    "Selisih (loss di PA + di luar PA) vs total kehilangan (%)",
    "Total daratan (juta ha)"
  ),
  result = c(
    n_distinct(loss_long$kab_name),
    paste(range(loss_long$year), collapse = "–"),
    sum(is.na(raw)),
    sum(select(raw, where(is.numeric)) < 0, na.rm = TRUE),
    all(rowSums(raw[loss_cols]) <= raw$tc2000_ha),
    all(loss_long$loss_primary_ha <= loss_long$loss_ha + 1e-6),
    round(100 * (sum(raw$loss_in_pa_total_ha + raw$loss_outside_pa_total_ha) /
                   sum(raw[loss_cols]) - 1), 3),
    round(sum(raw$land_ha) / 1e6, 2)
  ) |> as.character()
)
write_csv(dq, "output/tables/k3_data_quality.csv")
print(dq)

# -----------------------------------------------------------------------------
# 3. Uji tren per kabupaten: Mann-Kendall + Sen's slope
#    Dua jendela: penuh (2001–2025) dan 10 tahun terakhir (2016–2025).
#    Catatan: metode Global Forest Change diperbarui di tengah periode, jadi
#    tren jangka panjang dibaca hati-hati; jendela 10 tahun lebih konsisten.
# -----------------------------------------------------------------------------
trend_test <- function(df, value) {
  x <- df[[value]][order(df$year)]
  mk <- trend::mk.test(x)
  ss <- trend::sens.slope(x)
  tibble(n_years = length(x),
         tau = unname(mk$estimates["tau"]),
         p_value = mk$p.value,
         sen_slope = unname(ss$estimates))   # satuan: ha per tahun
}

run_trends <- function(data, years, label) {
  data |>
    filter(year %in% years) |>
    group_by(kab) |>
    group_modify(~ trend_test(.x, "loss_ha")) |>
    ungroup() |>
    mutate(window = label,
           direction = case_when(p_value < 0.05 & sen_slope > 0 ~ "Increasing (p<0.05)",
                                 p_value < 0.05 & sen_slope < 0 ~ "Decreasing (p<0.05)",
                                 TRUE ~ "No significant trend"))
}

trends <- bind_rows(
  run_trends(loss_long, FIRST_YEAR:LAST_YEAR, "2001–2025"),
  run_trends(loss_long, RECENT, "2016–2025")
)
write_csv(trends, "output/tables/k3_trends_by_district.csv")
print(trends |> arrange(window, desc(sen_slope)), n = 30)

# Tren provinsi
prov <- loss_long |> group_by(year) |>
  summarise(loss_ha = sum(loss_ha), loss_primary_ha = sum(loss_primary_ha), .groups = "drop")
prov_trend <- bind_rows(
  trend_test(prov, "loss_ha") |> mutate(window = "2001–2025"),
  trend_test(filter(prov, year %in% RECENT), "loss_ha") |> mutate(window = "2016–2025")
)
write_csv(prov_trend, "output/tables/k3_trend_province.csv")
print(prov_trend)

# -----------------------------------------------------------------------------
# 4. Grafik
# -----------------------------------------------------------------------------
theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  plot.title.position = "plot"))

# 4a. Provinsi per tahun, dipisah hutan primer vs lainnya
g_prov <- prov |>
  mutate(other = loss_ha - loss_primary_ha) |>
  select(year, `Primary forest` = loss_primary_ha, `Other tree cover` = other) |>
  pivot_longer(-year, names_to = "type", values_to = "ha") |>
  mutate(type = factor(type, levels = c("Other tree cover", "Primary forest"))) |>
  ggplot(aes(year, ha / 1000, fill = type)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = c("Other tree cover" = "#9fb8a6", "Primary forest" = "#1f5f3f")) +
  scale_x_continuous(breaks = seq(2001, 2025, 4)) +
  labs(title = "East Kalimantan tree cover loss, 2001–2025",
       subtitle = "Thousand hectares per year; tree cover ≥30% in 2000",
       x = NULL, y = "Thousand ha", fill = NULL,
       caption = "Data: Hansen/UMD Global Forest Change v1.13; UMD/GLAD primary humid tropical forest") +
  theme(legend.position = "top")
ggsave("output/figures/k3_province_annual.png", g_prov, width = 8, height = 4.5, dpi = 200, bg = "white")

# 4b. Small multiples per kabupaten
g_kab <- loss_long |>
  ggplot(aes(year, loss_ha / 1000)) +
  geom_col(fill = "#3d7a5a", width = 0.8) +
  facet_wrap(~ kab, ncol = 5, scales = "free_y") +
  scale_x_continuous(breaks = c(2005, 2015, 2025)) +
  labs(title = "Tree cover loss by district",
       subtitle = "Thousand ha per year (free y-axis per panel)",
       x = NULL, y = "Thousand ha",
       caption = "Data: Hansen/UMD Global Forest Change v1.13") +
  theme(strip.text = element_text(face = "bold"))
ggsave("output/figures/k3_district_small_multiples.png", g_kab, width = 11, height = 5, dpi = 200, bg = "white")

# 4c. Peringkat Sen's slope (10 tahun terakhir)
g_rank <- trends |>
  filter(window == "2016–2025") |>
  mutate(kab = reorder(kab, sen_slope)) |>
  ggplot(aes(sen_slope, kab, fill = direction)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("Increasing (p<0.05)" = "#b2472b",
                               "Decreasing (p<0.05)" = "#2b6cb0",
                               "No significant trend" = "#bdbdbd")) +
  labs(title = "Direction of change in annual tree cover loss, 2016–2025",
       subtitle = "Sen's slope (ha per year); colour = Mann-Kendall test at p < 0.05",
       x = "Sen's slope (ha / year)", y = NULL, fill = NULL) +
  theme(legend.position = "top")
ggsave("output/figures/k3_trend_ranking.png", g_rank, width = 8, height = 4.5, dpi = 200, bg = "white")

# -----------------------------------------------------------------------------
# 5. Titik api (jalan hanya kalau file sudah ada)
# -----------------------------------------------------------------------------
fire_file <- "data/kab_fire_monthly.csv"
fire_annual <- NULL
if (file.exists(fire_file)) {
  fire <- read_csv(fire_file, show_col_types = FALSE) |>
    mutate(kab = relabel(kab_name), year = as.integer(year), month = as.integer(month))

  stopifnot(nrow(fire) == n_distinct(fire$kab_name) * (LAST_YEAR - FIRST_YEAR + 1) * 12)

  fire_annual <- fire |> filter(year <= LAST_YEAR) |>
    group_by(kab, year) |> summarise(fire_detections = sum(fire_detections), .groups = "drop")

  fire_trends <- fire_annual |> filter(year %in% RECENT) |>
    group_by(kab) |> group_modify(~ trend_test(.x, "fire_detections")) |> ungroup()
  write_csv(fire_trends, "output/tables/k3_fire_trends_2016_2025.csv")

  # Musiman: rata-rata deteksi per bulan, seluruh provinsi
  g_season <- fire |>
    group_by(year, month) |> summarise(n = sum(fire_detections), .groups = "drop") |>
    ggplot(aes(factor(month), factor(year), fill = n)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient(low = "#fff5eb", high = "#b2472b", trans = "sqrt", name = "Detections") +
    labs(title = "When fires are detected in East Kalimantan",
         subtitle = "MODIS-based FIRMS detections per month (confidence ≥ 50)",
         x = "Month", y = NULL,
         caption = "A detection is a ~1 km fire pixel on one day, not a fire event") +
    theme(panel.grid = element_blank())
  ggsave("output/figures/k3_fire_seasonality.png", g_season, width = 7, height = 7, dpi = 200, bg = "white")
} else {
  message("kab_fire_monthly.csv belum ada — bagian titik api dilewati.")
}

# -----------------------------------------------------------------------------
# 6. Usulan indikator monitoring (framing MEL)
#    Baseline = rata-rata 2021–2025. Ini USULAN, bukan pengalaman MEL.
# -----------------------------------------------------------------------------
base_years <- 2021:2025
baseline <- loss_long |> filter(year %in% base_years) |>
  group_by(year) |>   # jumlahkan kabupaten dulu → total provinsi per tahun
  summarise(loss_ha = sum(loss_ha), loss_primary_ha = sum(loss_primary_ha), .groups = "drop") |>
  summarise(loss = mean(loss_ha), primary = mean(loss_primary_ha),
            share_primary = 100 * sum(loss_primary_ha) / sum(loss_ha))

indicators <- tibble(
  indicator = c("Annual tree cover loss (province)",
                "Annual tree cover loss in primary forest",
                "Share of loss occurring in primary forest",
                "Districts with a significant increasing trend (10-yr window)",
                "Monthly fire detections in peak season (Aug–Oct)"),
  definition = c("Hectares of ≥30% tree cover lost per year",
                 "Hectares lost inside 2001 primary humid tropical forest",
                 "Primary-forest loss ÷ total loss × 100",
                 "Count of districts with Mann-Kendall p < 0.05 and positive Sen's slope",
                 "FIRMS detections (confidence ≥ 50) summed Aug–Oct"),
  source = c(rep("Hansen/UMD GFC via Google Earth Engine", 2),
             "Hansen/UMD GFC + UMD/GLAD primary forest",
             "This workflow (trend test)",
             "FIRMS via Google Earth Engine"),
  frequency = c("Annual", "Annual", "Annual", "Annual", "Monthly"),
  baseline_2021_2025 = c(
    paste0(format(round(baseline$loss), big.mark = ","), " ha/yr"),
    paste0(format(round(baseline$primary), big.mark = ","), " ha/yr"),
    paste0(round(baseline$share_primary, 1), "%"),
    as.character(sum(trends$window == "2016–2025" & trends$direction == "Increasing (p<0.05)")),
    if (is.null(fire_annual)) "[after fire export]" else {
      fire_peak <- read_csv(fire_file, show_col_types = FALSE) |>
        filter(year %in% base_years, month %in% 8:10) |>
        group_by(year) |> summarise(n = sum(fire_detections))
      paste0(round(mean(fire_peak$n)), " detections/yr")
    }),
  quality_note = c("Algorithm updates over time; compare recent years with care",
                   "Primary forest map is a 2001 snapshot",
                   "Ratio is unstable in years with very little loss",
                   "Needs ≥ 8–10 years to be meaningful",
                   "Detections ≠ burned area; cloud cover hides fires")
)
write_csv(indicators, "output/tables/k3_proposed_indicators.csv")
print(indicators)

message("Selesai. Cek folder output/figures dan output/tables.")
