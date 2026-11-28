# East Kalimantan forest-loss hot spots and monitoring indicators

Independent project · desk-based · public data · November 2026

Two small, reproducible analyses of tree cover loss in East Kalimantan (10 districts/cities, 2001–2025):

- **Karya 2 — Emerging hot spots.** Where is loss clustering and intensifying? Getis-Ord Gi* per year on a 25 km² hexagon grid, a Mann-Kendall trend on each hexagon's Gi* series, and Esri's emerging-hot-spot pattern rules, implemented in R. Sensitivity check on 100 km² hexagons.
- **Karya 3 — Monitoring indicators.** Which districts show a significant trend, and what should a program track? Mann-Kendall and Sen's slope per district, a data-quality report, and a proposed indicator table with 2021–2025 baselines.

## Data

| Dataset | Use | Source |
| --- | --- | --- |
| Global Forest Change v1.13 (2001–2025), tree cover ≥ 30% in 2000 | Annual tree cover loss | Hansen et al. / UMD, via Google Earth Engine |
| Primary humid tropical forest (2001) | Loss inside primary forest | UMD/GLAD, via Google Earth Engine |
| WDPA (excluding "Proposed") | Protected-area share | UNEP-WCMC & IUCN, via Google Earth Engine |
| FIRMS fire detections (confidence ≥ 50) | Monthly fire detections | NASA FIRMS, via Google Earth Engine |
| geoBoundaries v6 ADM2 | District boundaries | geoBoundaries, via Google Earth Engine |

`gee/gee_kaltim_portfolio.js` builds the hexagon grids and exports every table in `data/`.

## How to run (Posit Cloud or RStudio)

1. Open the project and run `R/01_setup.R` once to install packages.
2. Run `R/02_karya3_trends.R` (Karya 3). Outputs go to `output/`.
3. Run `R/03_karya2_hotspots.R` (Karya 2). It merges `hex25_kaltim_part1–5.geojson` automatically.
4. Render the dashboard: `quarto render karya3_dashboard.qmd`.
5. Lock package versions: `renv::init(bare = TRUE); renv::snapshot()`.

## Limitations

- Tree cover loss ≠ deforestation: it includes selective logging, plantation harvest and fire.
- Global Forest Change methods changed over the period; compare long-run trends with care.
- Trend results depend on the window. The 2016–2025 window starts at the 2016 peak, so both windows are reported.
- Hexagons on the provincial edge include some loss outside East Kalimantan; official totals come from the district table, and maps show hexagons with ≥ 50% of their area inside the province.
- WDPA misses most protection forest (*hutan lindung*), so "outside protected areas" is not the same as "outside protection-function forest".
- FIRMS counts ~1 km fire pixels per day, not fire events or burned area.

## Author

Elveri Addin Amrulloh — Forestry undergraduate, Universitas Gadjah Mada. Contact: elveriaddinamrulloh@mail.ugm.ac.id

## Final run notes (28 Nov 2026)

- Karya 2 final run uses 25 km² hexagons (5,024 cells with ≥ 50% of area in East Kalimantan). The 100 km² run is kept as a sensitivity check.
- `output/tables/k2_grid_rle.txt` stores the emerging-hot-spot class of every hexagon as a run-length-encoded grid (A = cold spot, B = consecutive, C = new, D = no pattern, E = oscillating, F = sporadic, G = sporadic not in final year). `scripts/k2_map_redraw.py` rebuilds the portfolio map from it without R.
- Karya 3 now includes FIRMS fire detections (2001–2025, monthly, per district). The monthly table is produced by the GEE script; it is not committed here because of size.
