# =============================================================================
# 03_karya2_hotspots.R — Karya 2
# "Where is forest loss concentrating? Emerging hot spots in East Kalimantan"
#
# Pertanyaan: di mana kehilangan tutupan pohon makin intensif selama 2001–2025,
# dan berapa porsinya di dalam vs di luar kawasan lindung dan hutan primer?
#
# Metode (sama dengan Emerging Hot Spot Analysis di ArcGIS Pro, ditulis di R):
#   1. Getis-Ord Gi* per tahun untuk tiap heksagon (sfdep::local_gstar_perm)
#   2. Uji Mann-Kendall pada deret Gi* tiap heksagon
#   3. Klasifikasi pola mengikuti definisi Esri: new, consecutive, intensifying,
#      persistent, diminishing, sporadic, oscillating, historical
#   4. Gi* per periode (2001–2010, 2011–2020, 2021–2025) sebagai peta pembanding
#   5. Uji sensitivitas: ulangi dengan heksagon 100 km²
#
# Masukan (folder data/):
#   hex25_kaltim.geojson   (gabungan part1–5; lihat langkah 0)
#   hex100_kaltim.geojson
#   kab_boundary.geojson
# =============================================================================

suppressPackageStartupMessages({
  library(sf); library(sfdep); library(dplyr); library(tidyr); library(readr)
  library(purrr); library(ggplot2); library(scales); library(trend); library(patchwork)
})
sf_use_s2(FALSE)
set.seed(20261127)

dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)

UTM      <- 32750       # meter, untuk jarak tetangga
NSIM     <- 99          # jumlah permutasi; naikkan ke 199 jika waktu cukup
ALPHA    <- 0.05
MIN_FRAC <- 0.5         # heksagon dilaporkan bila ≥ 50% luasnya di Kaltim

# -----------------------------------------------------------------------------
# 0. Gabungkan hex25 part1–5 (sekali saja)
# -----------------------------------------------------------------------------
if (!file.exists("data/hex25_kaltim.geojson")) {
  parts <- list.files("data", pattern = "^hex25_kaltim_part\\d\\.geojson$", full.names = TRUE)
  if (length(parts) == 5) {
    hex25_all <- do.call(rbind, lapply(parts, st_read, quiet = TRUE))
    st_write(hex25_all, "data/hex25_kaltim.geojson", quiet = TRUE)
    message("hex25 digabung: ", nrow(hex25_all), " heksagon")
  }
}

kab <- st_read("data/kab_boundary.geojson", quiet = TRUE) |> st_transform(UTM)

# -----------------------------------------------------------------------------
# 1. Fungsi bantu
# -----------------------------------------------------------------------------

# Tetangga = heksagon yang pusatnya berjarak ≤ 1,2 × jarak antarpusat.
# (Lebih andal daripada kontiguitas tepi, karena titik sudut heksagon hasil
#  Earth Engine tidak persis berimpit.)
make_neighbours <- function(hex) {
  area_km2 <- unique(hex$hex_area_km2)
  s <- sqrt(2 * area_km2 * 1e6 / (3 * sqrt(3)))      # sisi heksagon (m)
  spacing <- sqrt(3) * s                               # jarak antarpusat (m)
  ctr <- st_centroid(st_geometry(st_transform(hex, UTM)))
  nb <- st_dist_band(ctr, lower = 0, upper = 1.2 * spacing)   # meter
  nb <- include_self(nb)                               # Gi* memasukkan diri sendiri
  list(nb = nb, wt = st_weights(nb, style = "B"))
}

read_hex <- function(path) {
  h <- st_read(path, quiet = TRUE)
  # Earth Engine mengekspor heksagon dalam meter (UTM 50S) tanpa label proyeksi;
  # kalau koordinatnya jelas bukan derajat, pasang CRS yang benar.
  if (st_bbox(h)[["xmax"]] > 180) { st_crs(h) <- NA; st_crs(h) <- UTM }
  h |>
    mutate(hex_id = as.character(hex_id)) |>
    arrange(hex_id)
}

# Ubah ke format panjang: satu baris per heksagon per tahun.
# Intensitas = % luas heksagon yang kehilangan tutupan pohon pada tahun itu.
to_long <- function(hex) {
  hex |> st_drop_geometry() |>
    select(hex_id, hex_area_km2, starts_with("loss_")) |>
    select(-starts_with("loss_in_"), -starts_with("loss_outside_")) |>
    pivot_longer(starts_with("loss_"), names_to = "year", names_prefix = "loss_",
                 values_to = "loss_ha") |>
    mutate(year = as.integer(year),
           loss_pct = 100 * loss_ha / (hex_area_km2 * 100))
}

# Gi* untuk satu variabel. Mengembalikan z (gi_star) dan p (folded permutation).
gstar <- function(x, nbw) {
  res <- local_gstar_perm(x, nbw$nb, nbw$wt, nsim = NSIM)
  tibble(gi = res$gi_star, p = res$p_folded_sim)
}

# Mann-Kendall yang tidak berhenti kalau deretnya konstan atau ada NA.
safe_mk <- function(x) {
  out <- tryCatch(trend::mk.test(x), error = function(e) NULL)
  if (is.null(out) || is.na(out$p.value)) return(list(p = NA_real_, S = NA_real_, tau = NA_real_))
  list(p = out$p.value, S = unname(out$estimates["S"]), tau = unname(out$estimates["tau"]))
}

# Klasifikasi pola mengikuti definisi Esri Emerging Hot Spot Analysis.
classify_series <- function(gi, p, years) {
  hot  <- gi > 0 & p < ALPHA
  cold <- gi < 0 & p < ALPHA
  n <- length(hot); last <- hot[n]
  share_hot <- mean(hot)
  if (anyNA(gi) || anyNA(p)) return("No pattern detected")
  mk <- safe_mk(gi)
  trend_up   <- isTRUE(mk$p < ALPHA && mk$S > 0)
  trend_down <- isTRUE(mk$p < ALPHA && mk$S < 0)

  if (!any(hot) && !any(cold)) return("No pattern detected")
  if (!any(hot)) return("Cold spot (any pattern)")

  # panjang run hot di akhir
  run_end <- 0; for (i in n:1) { if (hot[i]) run_end <- run_end + 1 else break }

  if (last && sum(hot) == 1) return("New hot spot")
  if (last && share_hot >= 0.9 && trend_up)   return("Intensifying hot spot")
  if (last && share_hot >= 0.9 && trend_down) return("Diminishing hot spot")
  if (last && share_hot >= 0.9)               return("Persistent hot spot")
  if (last && run_end >= 2 && sum(hot) == run_end) return("Consecutive hot spot")
  if (last && any(cold))                      return("Oscillating hot spot")
  if (last)                                   return("Sporadic hot spot")
  if (!last && share_hot >= 0.9)              return("Historical hot spot")
  "Sporadic hot spot (not in final year)"
}

run_ehsa <- function(hex) {
  nbw  <- make_neighbours(hex)
  long <- to_long(hex)
  years <- sort(unique(long$year))
  message("Gi* per tahun: ", length(years), " tahun × ", nrow(hex), " heksagon")

  gi_by_year <- map_dfr(years, function(y) {
    x <- long |> filter(year == y) |> arrange(hex_id) |> pull(loss_pct)
    gstar(x, nbw) |> mutate(hex_id = hex$hex_id, year = y)
  })

  classes <- gi_by_year |>
    arrange(hex_id, year) |>
    group_by(hex_id) |>
    summarise(pattern = classify_series(gi, p, year),
              mk_tau = safe_mk(gi)$tau,
              share_years_hot = mean(gi > 0 & p < ALPHA),
              .groups = "drop")

  list(gi_by_year = gi_by_year, classes = classes, nbw = nbw, long = long)
}

# Gi* pada rata-rata intensitas per periode
run_periods <- function(hex, nbw, long) {
  periods <- list(`2001–2010` = 2001:2010, `2011–2020` = 2011:2020, `2021–2025` = 2021:2025)
  imap_dfr(periods, function(yrs, lab) {
    x <- long |> filter(year %in% yrs) |>
      group_by(hex_id) |> summarise(v = mean(loss_pct), .groups = "drop") |>
      arrange(hex_id) |> pull(v)
    gstar(x, nbw) |> mutate(hex_id = hex$hex_id, period = lab)
  }) |>
    mutate(class = case_when(gi > 0 & p < 0.01 ~ "Hot spot (99%)",
                             gi > 0 & p < 0.05 ~ "Hot spot (95%)",
                             gi < 0 & p < 0.05 ~ "Cold spot (95%+)",
                             TRUE ~ "Not significant"))
}

summarise_zones <- function(hex, classes) {
  hex |> st_drop_geometry() |>
    filter(frac_in_kaltim >= MIN_FRAC) |>
    left_join(classes, by = "hex_id") |>
    mutate(zone_pa = if_else(pct_pa >= 50, "Mostly protected (WDPA)", "Mostly outside WDPA"),
           zone_primary = if_else(pct_primary >= 50, "Mostly primary forest", "Mostly other land")) |>
    group_by(pattern, zone_pa, zone_primary) |>
    summarise(n_hex = n(),
              area_km2 = sum(hex_area_km2),
              loss_2001_2025_ha = sum(across(matches("^loss_\\d{4}$"))),
              .groups = "drop") |>
    arrange(desc(loss_2001_2025_ha))
}

# -----------------------------------------------------------------------------
# 2. Analisis utama: heksagon 25 km²
# -----------------------------------------------------------------------------
main_file <- if (file.exists("data/hex25_kaltim.geojson")) "data/hex25_kaltim.geojson" else {
  message("hex25 belum ada; sementara memakai hex100 untuk uji coba skrip.")
  "data/hex100_kaltim.geojson"
}
hex <- read_hex(main_file)
message("Heksagon dibaca: ", nrow(hex), " (", unique(hex$hex_area_km2), " km²)")

# Data quality
dq <- tibble(
  check = c("Jumlah heksagon", "Heksagon ≥50% di Kaltim", "Nilai kosong",
            "Heksagon tanpa tetangga", "CRS"),
  result = c(nrow(hex), sum(hex$frac_in_kaltim >= MIN_FRAC),
             sum(is.na(st_drop_geometry(hex))), NA, st_crs(hex)$input)
)

ehsa <- run_ehsa(hex)
dq$result[4] <- sum(lengths(ehsa$nbw$nb) <= 1)     # hanya dirinya sendiri
write_csv(dq, "output/tables/k2_data_quality.csv"); print(dq)

periods <- run_periods(hex, ehsa$nbw, ehsa$long)
zones   <- summarise_zones(hex, ehsa$classes)

write_csv(ehsa$classes, "output/tables/k2_ehsa_classes.csv")
write_csv(zones,        "output/tables/k2_pattern_by_zone.csv")
print(count(ehsa$classes, pattern, sort = TRUE))
print(zones, n = 40)

# -----------------------------------------------------------------------------
# 3. Peta
# -----------------------------------------------------------------------------
pattern_cols <- c(
  "New hot spot" = "#7a0177", "Consecutive hot spot" = "#c51b8a",
  "Intensifying hot spot" = "#b2182b", "Persistent hot spot" = "#d6604d",
  "Diminishing hot spot" = "#f4a582", "Sporadic hot spot" = "#fddbc7",
  "Oscillating hot spot" = "#e7d4e8", "Historical hot spot" = "#bababa",
  "Sporadic hot spot (not in final year)" = "#e0e0e0",
  "Cold spot (any pattern)" = "#4393c3", "No pattern detected" = "#f7f7f7")

map_df <- hex |> filter(frac_in_kaltim >= MIN_FRAC) |> left_join(ehsa$classes, by = "hex_id")

g_ehsa <- ggplot() +
  geom_sf(data = map_df, aes(fill = pattern), colour = NA) +
  geom_sf(data = kab, fill = NA, colour = "grey25", linewidth = 0.25) +
  scale_fill_manual(values = pattern_cols, drop = TRUE) +
  labs(title = "Emerging hot spots of tree cover loss, East Kalimantan 2001–2025",
       subtitle = paste0("Getis-Ord Gi* per year on ", unique(hex$hex_area_km2),
                         " km² hexagons, Mann-Kendall trend on Gi*, Esri pattern rules"),
       fill = NULL,
       caption = "Data: Hansen/UMD GFC v1.13; boundaries: geoBoundaries. Analysis: own work, R (sfdep).") +
  guides(fill = guide_legend(ncol = 3)) +
  theme_void(base_size = 10) +
  theme(legend.position = "bottom", plot.title.position = "plot",
        plot.margin = margin(10, 10, 10, 10))
ggsave("output/figures/k2_emerging_hotspots.png", g_ehsa, width = 8, height = 9, dpi = 220, bg = "white")

g_periods <- hex |> filter(frac_in_kaltim >= MIN_FRAC) |>
  left_join(periods, by = "hex_id", relationship = "one-to-many") |>
  ggplot() +
  geom_sf(aes(fill = class), colour = NA) +
  geom_sf(data = kab, fill = NA, colour = "grey30", linewidth = 0.2) +
  facet_wrap(~ period) +
  scale_fill_manual(values = c("Hot spot (99%)" = "#b2182b", "Hot spot (95%)" = "#ef8a62",
                               "Cold spot (95%+)" = "#67a9cf", "Not significant" = "#f0f0f0")) +
  labs(title = "Where loss clustered in each period", fill = NULL,
       subtitle = "Getis-Ord Gi* on mean annual loss intensity per period") +
  theme_void(base_size = 10) + theme(legend.position = "bottom")
ggsave("output/figures/k2_period_hotspots.png", g_periods, width = 11, height = 5, dpi = 200, bg = "white")

# -----------------------------------------------------------------------------
# 4. Uji sensitivitas: heksagon 100 km²
# -----------------------------------------------------------------------------
if (main_file != "data/hex100_kaltim.geojson") {
  hex100  <- read_hex("data/hex100_kaltim.geojson")
  ehsa100 <- run_ehsa(hex100)
  hot_share <- function(hx, cl) {
    hx |> st_drop_geometry() |> filter(frac_in_kaltim >= MIN_FRAC) |>
      left_join(cl, by = "hex_id") |>
      mutate(loss = rowSums(across(matches("^loss_\\d{4}$"))),
             is_hot = grepl("hot spot", pattern) & !grepl("Historical|not in final", pattern)) |>
      summarise(share_loss_in_current_hotspots = 100 * sum(loss[is_hot]) / sum(loss),
                share_area_current_hotspots    = 100 * mean(is_hot))
  }
  sens <- bind_rows(
    hot_share(hex, ehsa$classes)     |> mutate(grid = paste0(unique(hex$hex_area_km2), " km²")),
    hot_share(hex100, ehsa100$classes) |> mutate(grid = "100 km²"))
  write_csv(sens, "output/tables/k2_sensitivity.csv"); print(sens)
}

message("Selesai. Cek output/figures/k2_*.png dan output/tables/k2_*.csv")
