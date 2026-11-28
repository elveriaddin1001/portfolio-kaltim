# =============================================================================
# 01_setup.R — jalankan SEKALI di Posit Cloud
# Instal paket yang dibutuhkan Karya 2 dan Karya 3.
# Di akun gratis, ini bisa makan waktu 10–20 menit (instalasi berjalan di server
# Posit, jadi tidak memakan kuota internetmu).
# =============================================================================

pkgs <- c(
  "sf",        # data spasial (heksagon, batas kabupaten)
  "sfdep",     # Getis-Ord Gi* dan bobot ketetanggaan
  "spdep",     # dipakai sfdep
  "dplyr", "tidyr", "readr", "purrr", "stringr", "tibble",
  "ggplot2", "scales", "patchwork",
  "trend",     # Mann-Kendall dan Sen's slope
  "knitr",     # tabel di laporan Quarto
  "renv"       # mengunci versi paket supaya hasil bisa direproduksi
)

to_install <- setdiff(pkgs, rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install)

# Buat folder keluaran kalau belum ada.
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("output/tables",  recursive = TRUE, showWarnings = FALSE)

# Cek cepat bahwa semuanya bisa dimuat.
invisible(lapply(pkgs, library, character.only = TRUE))
message("Semua paket siap. Versi R: ", R.version.string)

# Setelah semua skrip berjalan tanpa error, kunci versinya:
#   renv::init(bare = TRUE); renv::snapshot()
