# Losing the Ash: Did Emerald Ash Borer Tree Removal Warm Madison, Wisconsin?
# GEOG 560 Final Project, UW-Madison. Author: Akhila Vattaluri Gangireddigari
#
# R code extracted, in order, from the rendered R Notebook (index.html).
# Run from the repository root with the input data placed in data/ (see data/README.md).
library(sf)          # vector data
library(terra)       # raster data
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(viridis)
library(spdep)       # neighbours, Moran's I, LM tests
library(spatialreg)  # spatial lag / error models
library(ranger)      # random forest
library(knitr)
library(kableExtra)

theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold")))
sf_use_s2(FALSE)

data_dir <- "data"    # folder holding the Landsat TIFs and the street tree zips/folders
crs_utm  <- 32616     # WGS 84 / UTM 16N, native Landsat CRS
# Madison study window in UTM meters (xmin, xmax, ymin, ymax)
study_ext <- ext(285000, 330000, 4760000, 4790000)

st_files <- sort(list.files(data_dir, "ST_B10\\.TIF$", recursive = TRUE, full.names = TRUE))
scene_date <- as.Date(sub(".*_L2SP_\\d{6}_(\\d{8})_.*", "\\1", basename(st_files)), "%Y%m%d")

read_lst <- function(f) {
  st <- crop(rast(f), study_ext)
  qa <- crop(rast(sub("ST_B10", "QA_PIXEL", f)), study_ext)
  lst <- st * 0.00341802 + 149.0 - 273.15
  bad   <- (bitwAnd(values(qa), 1 + 2 + 4 + 8 + 16) > 0) | values(st) == 0
  water <- bitwAnd(values(qa), 128) > 0
  lst[bad | water] <- NA
  wat <- qa; values(wat) <- as.integer(water)
  list(lst = lst, water = wat, cloud_pct = 100 * mean(bad))
}
scenes <- lapply(st_files, read_lst)
lst_stack <- rast(lapply(scenes, `[[`, "lst"))
names(lst_stack) <- format(scene_date, "%Y-%m-%d")

data.frame(Scene = basename(st_files),
           Date = scene_date,
           Period = ifelse(format(scene_date, "%Y") < "2018", "Early", "Late"),
           `Cloud/fill masked (%)` = round(sapply(scenes, `[[`, "cloud_pct"), 2),
           check.names = FALSE) |>
  kable(caption = "Landsat scenes used") |> kable_styling(full_width = FALSE)

water_n <- sum(rast(lapply(scenes, `[[`, "water")))
water   <- classify(water_n >= 3, cbind(0, NA))
pat     <- patches(water, directions = 8)
psize   <- freq(pat)
big     <- psize$value[psize$count * 900 > 1e6]
lakes   <- as.polygons(classify(pat, cbind(big, 1), others = NA)) |>
  st_as_sf() |> st_union() |> st_sf()
st_crs(lakes) <- crs_utm
cat("Large-lake area (km²):", round(as.numeric(st_area(lakes)) / 1e6, 1))

find_trees <- function(year) {
  # unzip any matching zip that has not been extracted yet
  z <- list.files(data_dir, paste0(year, ".*\\.zip$"), recursive = TRUE, full.names = TRUE)
  for (zz in z) {
    out <- file.path(dirname(zz), paste0("trees_", year))
    if (!dir.exists(out)) unzip(zz, exdir = out)
  }
  gdb <- list.dirs(data_dir, recursive = TRUE)
  gdb <- gdb[grepl(paste0(year, "\\.gdb$"), gdb)]
  shp <- list.files(data_dir, paste0(year, "\\.shp$"), recursive = TRUE, full.names = TRUE)
  src <- c(gdb, shp)
  src <- src[!grepl("__MACOSX|/\\._", src)][1]   # skip __MACOSX files
  st_read(src, quiet = TRUE) |> st_transform(crs_utm)
}

ash_codes <- c("540", "541", "544", "546", "547")
std_trees <- function(x, year) {
  if ("SPECIES" %in% names(x)) {
    x$ash    <- x$SPECIES %in% ash_codes
    x$vacant <- x$SPECIES == "001"
  } else {
    x <- x[is.na(x$STATUS) | x$STATUS == "Active", ]
    x$ash    <- grepl("^Fraxinus", x$SPP_BOT)
    x$vacant <- grepl("Vacant|Stump|Cancel", x$SPP_COM, ignore.case = TRUE)
  }
  x$dbh <- suppressWarnings(as.numeric(x$DIAMETER))
  x <- x[!x$vacant & !is.na(x$dbh) & x$dbh > 0, ]
  st_sf(year = year, ash = x$ash, dbh = x$dbh, geometry = st_geometry(x))
}

trees <- lapply(c(2016, 2019, 2024, 2025), function(y) std_trees(find_trees(y), y))
names(trees) <- c("t16", "t19", "t24", "t25")

sapply(trees, function(t) c(`Street trees` = nrow(t), `Ash trees` = sum(t$ash),
                            `Ash share (%)` = round(100 * mean(t$ash), 1))) |>
  t() |> as.data.frame() |>
  `rownames<-`(c("2016", "2019", "2024", "2025")) |>
  kable(caption = "Live street trees by inventory year", format.args = list(big.mark = ",")) |>
  kable_styling(full_width = FALSE)

crown_area <- function(dbh) { cd <- pmin(1.2 + 0.4 * dbh, 20); pi * (cd / 2)^2 }
trees <- lapply(trees, function(t) { t$crown_m2 <- crown_area(t$dbh); t })

grid <- st_make_grid(st_as_sfc(st_bbox(c(xmin = 285000, xmax = 330000,
                                          ymin = 4760000, ymax = 4790000),
                                        crs = st_crs(crs_utm))),
                     cellsize = 500, square = FALSE) |>
  (\(g) st_sf(geometry = g))() |> mutate(hex_id = row_number())
hex_area <- as.numeric(st_area(grid[1, ]))

count_in <- function(t, col = NULL) {
  j <- st_intersects(grid, t)
  if (is.null(col)) lengths(j) else sapply(j, function(i) sum(t[[col]][i]))
}
grid <- grid |>
  mutate(n16  = count_in(trees$t16),
         ash16 = count_in(trees$t16, "ash"), ash19 = count_in(trees$t19, "ash"),
         ash24 = count_in(trees$t24, "ash"), ash25 = count_in(trees$t25, "ash"),
         n24  = count_in(trees$t24),
         crown16 = count_in(trees$t16, "crown_m2"),
         crown24 = count_in(trees$t24, "crown_m2"))

# lake fraction per hexagon
lake_frac <- st_intersection(grid, lakes) |>
  mutate(a = as.numeric(st_area(geometry))) |> st_drop_geometry() |>
  group_by(hex_id) |> summarise(lake_a = sum(a))
grid <- left_join(grid, lake_frac, by = "hex_id") |>
  mutate(lake_frac = coalesce(lake_a, 0) / hex_area)

hex_v <- vect(grid)
valid_frac <- terra::extract(!is.na(lst_stack), hex_v, fun = mean, na.rm = TRUE)[, -1]
grid$valid_min <- apply(valid_frac, 1, min)

study <- grid |> filter(n16 >= 25, lake_frac < 0.25, valid_min >= 0.8)

# city mean per scene, computed only over the study hexagons
study_mask <- rasterize(vect(study), lst_stack[[1]])
city_mean  <- global(mask(lst_stack, study_mask), "mean", na.rm = TRUE)$mean
anom_stack <- lst_stack - city_mean

hex_anom <- terra::extract(anom_stack, vect(study), fun = mean, na.rm = TRUE)[, -1]
names(hex_anom) <- paste0("anom_", format(scene_date, "%Y%m%d"))
study <- bind_cols(study, hex_anom)

early <- grep("2015", names(hex_anom), value = TRUE)
late  <- grep("2022|2024", names(hex_anom), value = TRUE)
study <- study |>
  mutate(anom_early = rowMeans(across(all_of(early))),
         anom_late  = rowMeans(across(all_of(late))),
         dLST       = anom_late - anom_early)

data.frame(Date = scene_date, `City mean LST (°C)` = round(city_mean, 2), check.names = FALSE) |>
  kable(caption = "City-wide mean land surface temperature by scene") |>
  kable_styling(full_width = FALSE)

cat("Study hexagons:", nrow(study), " | Area:", round(nrow(study) * hex_area / 1e6, 1), "km²")

cent <- st_centroid(st_geometry(study))
study <- study |>
  mutate(
    can16        = pmin(100 * crown16 / hex_area, 100),          # baseline street canopy (%)
    can24        = pmin(100 * crown24 / hex_area, 100),
    dCan         = can24 - can16,                                 # change in street canopy (pp)
    ash_loss     = pmax(ash16 - ash24, 0),                        # ash trees lost
    ash_loss_pct = 100 * ash_loss / n16,                          # % of 2016 street trees lost as ash
    ash_share16  = 100 * ash16 / n16,
    tree_dens    = n16 / (hex_area / 1e6),                        # street trees per km² (development proxy)
    lake_km      = as.numeric(st_distance(cent, lakes)) / 1000,   # distance to large lake
    x_km = st_coordinates(cent)[, 1] / 1000,
    y_km = st_coordinates(cent)[, 2] / 1000)

vars <- c("dLST", "dCan", "ash_loss_pct", "can16", "anom_early", "lake_km", "tree_dens")
labs <- c(dLST = "Δ LST anomaly (°C)", dCan = "Δ street canopy (pp)",
          ash_loss_pct = "Ash loss (% of 2016 trees)", can16 = "Baseline street canopy (%)",
          anom_early = "Baseline LST anomaly (°C)", lake_km = "Distance to lake (km)",
          tree_dens = "Street trees per km²")

st_drop_geometry(study)[, vars] |>
  pivot_longer(everything()) |>
  group_by(Variable = labs[name]) |>
  summarise(Mean = mean(value), SD = sd(value), Min = min(value),
            Median = median(value), Max = max(value)) |>
  mutate(across(where(is.numeric), ~ round(.x, 2))) |>
  kable(caption = "Descriptive statistics, study hexagons") |>
  kable_styling(full_width = FALSE)

# map helpers: background points, lake labels, scale bar, north arrow, theme
library(cowplot)

bb <- st_bbox(study)
pad <- 600
xl <- c(bb["xmin"] - pad, bb["xmax"] + pad); yl <- c(bb["ymin"] - pad, bb["ymax"] + pad)

# 2016 street trees used as a background layer
tree_xy <- as.data.frame(st_coordinates(trees$t16))
tree_xy <- tree_xy[tree_xy$X > xl[1] & tree_xy$X < xl[2] & tree_xy$Y > yl[1] & tree_xy$Y < yl[2], ]

lake_lab <- data.frame(name = c("Lake\nMendota", "Lake\nMonona", "Lake\nWaubesa"),
                       x = c(303700, 307500, 310850), y = c(4776030, 4771050, 4764750))
city_outline <- st_union(st_buffer(study, 1)) |> st_sf()

scalebar <- function(km = 5, x0 = xl[1] + 1200, y0 = yl[1] + 900) {
  seg <- km * 1000 / 2
  list(
    annotate("rect", xmin = x0 - 400, xmax = x0 + 2 * seg + 900, ymin = y0 - 350, ymax = y0 + 1050,
             fill = "white", alpha = 0.85, colour = NA),
    annotate("rect", xmin = x0, xmax = x0 + seg, ymin = y0, ymax = y0 + 220, fill = "grey15"),
    annotate("rect", xmin = x0 + seg, xmax = x0 + 2 * seg, ymin = y0, ymax = y0 + 220,
             fill = "white", colour = "grey15", linewidth = 0.3),
    annotate("text", x = c(x0, x0 + seg, x0 + 2 * seg), y = y0 + 650,
             label = c("0", km / 2, paste(km, "km")), size = 2.8, colour = "grey15"))
}
north_arrow <- function(x0 = xl[2] - 1300, y0 = yl[2] - 2600) {
  list(
    annotate("polygon", x = x0 + c(0, -450, 0), y = y0 + c(1500, 0, 350), fill = "grey15"),
    annotate("polygon", x = x0 + c(0, 450, 0), y = y0 + c(1500, 0, 350), fill = "white",
             colour = "grey15", linewidth = 0.3),
    annotate("text", x = x0, y = y0 + 2000, label = "N", fontface = "bold", size = 3.6))
}

map_theme <- theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0),
        plot.subtitle = element_text(colour = "grey35", size = 9, hjust = 0),
        plot.caption = element_text(colour = "grey45", size = 7.5, hjust = 1),
        legend.position = "bottom", legend.title = element_text(size = 9),
        legend.key.width = unit(1.6, "cm"), legend.key.height = unit(0.32, "cm"),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "#f7f5f0", colour = NA),
        plot.margin = margin(6, 6, 6, 6))

# tree points drawn over the fill
streets_layer <- function(col = "white", alpha = 0.35, size = 0.03)
  geom_point(data = tree_xy, aes(X, Y), inherit.aes = FALSE,
             colour = col, alpha = alpha, size = size, stroke = 0)

base_map <- function(fill_layer, title, subtitle = NULL, labels = TRUE, bar = TRUE) {
  p <- ggplot() +
    geom_point(data = tree_xy, aes(X, Y), colour = "grey80", size = 0.02, stroke = 0) +
    fill_layer +
    streets_layer() +
    geom_sf(data = lakes, fill = "#bcd7ea", colour = "#8fb6d3", linewidth = 0.25) +
    geom_sf(data = city_outline, fill = NA, colour = "grey25", linewidth = 0.35) +
    coord_sf(xlim = xl, ylim = yl, expand = FALSE, datum = NA) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) + map_theme
  if (labels) p <- p + annotate("text", x = lake_lab$x, y = lake_lab$y, label = lake_lab$name,
                                size = 2.7, fontface = "italic", colour = "#3d6f96", lineheight = 0.9)
  if (bar) p <- p + scalebar() + north_arrow()
  p
}
src_cap <- "Data: USGS Landsat 8/9 C2 L2; City of Madison Urban Forestry street tree inventories. Hexagons 500 m. UTM 16N."

late_anom <- mean(anom_stack[[grep("2022|2024", names(anom_stack))]])
lst_df <- as.data.frame(aggregate(late_anom, 2, mean, na.rm = TRUE), xy = TRUE, na.rm = TRUE)
names(lst_df)[3] <- "anom"
m_lst <- base_map(
  geom_raster(data = lst_df, aes(x, y, fill = anom), interpolate = TRUE),
  "LST anomaly, July 2022 and 2024",
  "Pixel LST minus the study-area mean on each date, 60 m") +
  scale_fill_distiller(palette = "RdYlBu", limits = c(-8, 8), oob = scales::squish,
                       name = "LST anomaly (°C)", breaks = seq(-8, 8, 4),
                       labels = c("≤ -8", "-4", "0", "4", "≥ 8"),
                       guide = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  labs(caption = src_cap)

m_lst

ash16 <- trees$t16[trees$t16$ash, ]
ash24 <- trees$t24[trees$t24$ash, ]
still <- lengths(st_is_within_distance(ash16, ash24, dist = 3)) > 0
ash_pts <- data.frame(st_coordinates(ash16), status = ifelse(still, "Still standing in 2024", "Gone by 2024"))
ash_pts$status <- factor(ash_pts$status, c("Gone by 2024", "Still standing in 2024"))
m_ash <- ggplot() +
  geom_point(data = tree_xy, aes(X, Y), colour = "grey70", size = 0.08, stroke = 0) +
  geom_point(data = ash_pts[ash_pts$status != "Gone by 2024", ], aes(X, Y, colour = status), size = 0.45, stroke = 0, alpha = 0.75) +
  geom_point(data = ash_pts[ash_pts$status == "Gone by 2024", ], aes(X, Y, colour = status), size = 0.5, stroke = 0, alpha = 0.8) +
  geom_sf(data = lakes, fill = "#bcd7ea", colour = "#8fb6d3", linewidth = 0.25) +
  annotate("text", x = lake_lab$x, y = lake_lab$y, label = lake_lab$name, size = 2.7,
           fontface = "italic", colour = "#3d6f96", lineheight = 0.9) +
  scale_colour_manual(values = c("Gone by 2024" = "#d7301f", "Still standing in 2024" = "#1a9850"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  coord_sf(xlim = xl, ylim = yl, expand = FALSE, datum = NA) +
  scalebar() + north_arrow() + map_theme +
  labs(title = "Street ash trees, 2016 vs 2024",
       subtitle = sprintf("%s of %s street ash trees in the 2016 inventory had no ash within 3 m in 2024 (grey: all other street trees)",
                          format(sum(!still), big.mark = ","), format(length(still), big.mark = ",")),
       caption = src_cap)

m_ash

hexmap <- function(var, title, scale, sub = NULL)
  base_map(geom_sf(data = study, aes(fill = .data[[var]]), colour = "white", linewidth = 0.08),
           title, sub, labels = FALSE, bar = FALSE) + scale
brk <- function(v, k = 7) unique(round(classInt::classIntervals(v, k, "quantile")$brks, 2))
q1 <- hexmap("ash_loss_pct", "Ash loss", sub = "% of 2016 street trees",
  scale_fill_fermenter(palette = "YlOrRd", direction = 1, breaks = c(5, 10, 15, 20, 30, 45), name = NULL))
q2 <- hexmap("dCan", "Street canopy change", sub = "percentage points, 2016-2024",
  scale_fill_fermenter(palette = "BrBG", direction = 1, breaks = c(-2, -1, -0.5, 0, 0.5, 1, 2),
                       limits = c(-4.5, 4.5), name = NULL))
q3 <- hexmap("anom_early", "Baseline heat", sub = "LST anomaly, July 2015 (°C)",
  scale_fill_fermenter(palette = "RdBu", direction = -1, breaks = c(-4, -2, -1, 0, 1, 2, 4),
                       limits = c(-8.5, 8.5), name = NULL))
q4 <- hexmap("dLST", "Relative warming", sub = "change in LST anomaly, 2015 to 2022/24 (°C)",
  scale_fill_fermenter(palette = "RdBu", direction = -1, breaks = c(-1.5, -0.75, -0.25, 0.25, 0.75, 1.5),
                       limits = c(-5, 5), name = NULL))
m_inputs <- plot_grid(q1, q2, q3, q4, ncol = 2)

m_inputs

q <- quantile(study$ash_loss_pct, c(0.25, 0.75))
study <- study |>
  mutate(loss_group = case_when(ash_loss_pct >= q[2] ~ "High loss (top 25%)",
                                ash_loss_pct <= q[1] ~ "Low loss (bottom 25%)",
                                TRUE ~ "Middle"))
hi <- study$dLST[study$loss_group == "High loss (top 25%)"]
lo <- study$dLST[study$loss_group == "Low loss (bottom 25%)"]
tt <- t.test(hi, lo, var.equal = FALSE)
cohen_d <- (mean(hi) - mean(lo)) / sqrt((var(hi) + var(lo)) / 2)
tt

data.frame(Group = c("High loss", "Low loss"),
           n = c(length(hi), length(lo)),
           `Ash loss cut-off (%)` = round(c(q[2], q[1]), 2),
           `Mean ΔLST (°C)` = round(c(mean(hi), mean(lo)), 3),
           SD = round(c(sd(hi), sd(lo)), 3), check.names = FALSE) |>
  kable(caption = "Welch t-test groups") |> kable_styling(full_width = FALSE)

cat("Difference:", round(mean(hi) - mean(lo), 3), "°C; 95% CI",
    paste(round(tt$conf.int, 3), collapse = " to "), "; Cohen's d =", round(cohen_d, 2))

study |> filter(loss_group != "Middle") |>
  ggplot(aes(loss_group, dLST, fill = loss_group)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_violin(alpha = 0.35, colour = NA) +
  geom_boxplot(width = 0.18, outlier.size = 0.8) +
  scale_fill_manual(values = c("#b2182b", "#2166ac"), guide = "none") +
  labs(x = NULL, y = "Δ LST anomaly (°C)",
       title = "Change in LST anomaly by ash-loss group",
       subtitle = sprintf("Welch t = %.2f, df = %.0f, p = %s",
                          tt$statistic, tt$parameter, format.pval(tt$p.value, digits = 2)))

qc <- quantile(study$dCan, c(0.25, 0.75))
can_lo <- study$dLST[study$dCan <= qc[1]]   # largest canopy losses
can_hi <- study$dLST[study$dCan >= qc[2]]   # largest canopy gains
tt_can <- t.test(can_lo, can_hi, var.equal = FALSE)
tt_can

cat("Mean ΔLST, biggest canopy losers:", round(mean(can_lo), 3), "°C | biggest gainers:",
    round(mean(can_hi), 3), "°C | difference:", round(mean(can_lo) - mean(can_hi), 3), "°C")

cat("\nCorrelation of ash loss with net canopy change: r =",
    round(cor(study$ash_loss_pct, study$dCan), 2))

m1 <- lm(dLST ~ dCan, data = study)
m2 <- lm(dLST ~ dCan + ash_loss_pct + can16 + anom_early + lake_km + tree_dens, data = study)

vif <- function(m) { X <- model.matrix(m)[, -1]
  sapply(seq_len(ncol(X)), function(j) 1 / (1 - summary(lm(X[, j] ~ X[, -j]))$r.squared)) |>
    setNames(colnames(X)) }

coef_tab <- function(m, name) {
  s <- summary(m)$coefficients
  data.frame(Model = name, Term = rownames(s), Estimate = s[, 1], SE = s[, 2], p = s[, 4])
}
bind_rows(coef_tab(m1, "M1"), coef_tab(m2, "M2")) |>
  mutate(across(c(Estimate, SE), ~ signif(.x, 3)), p = format.pval(p, digits = 2, eps = 1e-4)) |>
  kable(row.names = FALSE, caption = "First-difference OLS coefficients") |>
  kable_styling(full_width = FALSE)

cat("M1 adj. R² =", round(summary(m1)$adj.r.squared, 3),
    "| M2 adj. R² =", round(summary(m2)$adj.r.squared, 3), "\n")

round(vif(m2), 2)

b_can  <- coef(m2)["dCan"]; ci_can <- confint(m2)["dCan", ]
cat(sprintf("Effect of losing 1 pp street canopy (M2): %+.3f °C (95%% CI %+.3f to %+.3f)",
            -b_can, -ci_can[2], -ci_can[1]))

ggplot(study, aes(dCan, dLST)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(alpha = 0.35, size = 1.3, colour = "#4d4d4d") +
  geom_smooth(method = "lm", colour = "#b2182b", fill = "#f4a582") +
  labs(x = "Δ street canopy, 2016-2024 (percentage points)", y = "Δ LST anomaly (°C)",
       title = "Street canopy change and LST change")

tert <- function(v) cut(v, quantile(v, 0:3 / 3), include.lowest = TRUE, labels = 1:3)
study$bi_can <- tert(-study$dCan)    # 3 = largest canopy LOSS
study$bi_lst <- tert(study$dLST)     # 3 = most warming
study$bi <- paste(study$bi_can, study$bi_lst, sep = "-")
bipal <- c("1-1" = "#e8e8e8", "2-1" = "#e4acac", "3-1" = "#c85a5a",
           "1-2" = "#b0d5df", "2-2" = "#ad9ea5", "3-2" = "#985356",
           "1-3" = "#64acbe", "2-3" = "#627f8c", "3-3" = "#574249")
m_bi <- base_map(geom_sf(data = study, aes(fill = bi), colour = "white", linewidth = 0.08),
                 "Street canopy loss and change in LST anomaly",
                 "Terciles of each variable") +
  scale_fill_manual(values = bipal, guide = "none") + labs(caption = src_cap)
leg_df <- expand.grid(c = 1:3, l = 1:3); leg_df$fill <- bipal[paste(leg_df$c, leg_df$l, sep = "-")]
bi_leg <- ggplot(leg_df, aes(c, l, fill = fill)) + geom_tile() + scale_fill_identity() +
  labs(x = "More canopy loss →", y = "More warming →") + coord_fixed() +
  theme_void(base_size = 8) +
  theme(axis.title = element_text(size = 7.5), axis.title.y = element_text(angle = 90),
        plot.background = element_rect(fill = "white", colour = NA))
m_bi_full <- ggdraw() + draw_plot(m_bi) + draw_plot(bi_leg, x = 0.05, y = 0.62, width = 0.19, height = 0.19)

m_bi_full

nb <- poly2nb(study, queen = TRUE)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
moran_y   <- moran.test(study$dLST, lw, zero.policy = TRUE)
moran_res <- lm.morantest(m2, lw, zero.policy = TRUE)
lm_tests  <- lm.LMtests(m2, lw, test = c("LMerr", "LMlag", "RLMerr", "RLMlag"), zero.policy = TRUE)

data.frame(Test = c("Moran's I, ΔLST", "Moran's I, M2 residuals",
                    names(lm_tests)),
           Statistic = c(moran_y$estimate[1], moran_res$estimate[1],
                         sapply(lm_tests, function(x) x$statistic)),
           p = c(moran_y$p.value, moran_res$p.value, sapply(lm_tests, function(x) x$p.value))) |>
  mutate(Statistic = round(Statistic, 3), p = format.pval(p, digits = 2, eps = 1e-4)) |>
  kable(row.names = FALSE, caption = "Spatial diagnostics (queen contiguity, row-standardised)") |>
  kable_styling(full_width = FALSE)

lisa <- localmoran(study$dLST, lw, zero.policy = TRUE)
z <- as.numeric(scale(study$dLST)); lagz <- lag.listw(lw, z, zero.policy = TRUE)
p_l <- lisa[, 5]
study$lisa <- factor(case_when(p_l > 0.05 ~ "Not significant",
                               z > 0 & lagz > 0 ~ "Hot spot (High-High)",
                               z < 0 & lagz < 0 ~ "Cool spot (Low-Low)",
                               z > 0 & lagz < 0 ~ "High-Low outlier",
                               TRUE ~ "Low-High outlier"),
                     levels = c("Hot spot (High-High)", "Cool spot (Low-Low)", "High-Low outlier",
                                "Low-High outlier", "Not significant"))
m_lisa <- base_map(geom_sf(data = study, aes(fill = lisa), colour = "white", linewidth = 0.08),
                   "LISA clusters of change in LST anomaly",
                   "Local Moran's I, queen contiguity, p < 0.05") +
  scale_fill_manual(values = c("Hot spot (High-High)" = "#ca0020", "Cool spot (Low-Low)" = "#0571b0",
                               "High-Low outlier" = "#f4a582", "Low-High outlier" = "#92c5de",
                               "Not significant" = "#e6e3dc"), name = NULL, drop = FALSE) +
  guides(fill = guide_legend(nrow = 2)) + labs(caption = src_cap)

m_lisa

f2 <- formula(m2)
slm <- lagsarlm(f2, data = study, listw = lw, zero.policy = TRUE)
sem <- errorsarlm(f2, data = study, listw = lw, zero.policy = TRUE)

imp <- impacts(slm, listw = lw, R = 500)
imp_s <- summary(imp, zstats = TRUE, short = TRUE)
summary(sem)

sem_can <- sem$coefficients["dCan"]; sem_se <- sem$rest.se["dCan"]
slm_tot <- imp$res$total[which(names(coef(m2))[-1] == "dCan")]
comp <- data.frame(
  Model = c("OLS (M2)", "Spatial lag (SLM)", "Spatial error (SEM)"),
  `β ΔCanopy` = c(b_can, slm_tot, sem_can),
  `Effect of −1 pp canopy (°C)` = -c(b_can, slm_tot, sem_can),
  `Spatial parameter` = c(NA, slm$rho, sem$lambda),
  AIC = c(AIC(m2), AIC(slm), AIC(sem)),
  check.names = FALSE)
comp |> mutate(across(where(is.numeric), ~ round(.x, 3))) |>
  kable(caption = "Model comparison (SLM coefficient is the total impact)") |>
  kable_styling(full_width = FALSE)

moran_sem <- moran.test(residuals(sem), lw, zero.policy = TRUE)
cat("Moran's I of SEM residuals:", round(moran_sem$estimate[1], 3),
    "(p =", format.pval(moran_sem$p.value, digits = 2), ")")

gwr_vars <- c("dCan", "ash_loss_pct", "can16", "anom_early", "lake_km", "tree_dens")
X  <- cbind(1, scale(st_drop_geometry(study)[, gwr_vars]))
colnames(X)[1] <- "(Intercept)"
y  <- study$dLST
D  <- as.matrix(dist(cbind(study$x_km, study$y_km)))
n  <- nrow(X); k <- ncol(X)

gwr_fit <- function(nn, full = FALSE) {
  B <- matrix(NA, n, k); SE <- B; S_diag <- numeric(n); yhat <- numeric(n)
  for (i in seq_len(n)) {
    h <- sort(D[i, ])[nn]
    w <- ifelse(D[i, ] < h, (1 - (D[i, ] / h)^2)^2, 0)
    XtW <- t(X * w)
    A <- solve(XtW %*% X, XtW)
    B[i, ] <- A %*% y
    S_diag[i] <- (X[i, ] %*% A)[i]
    yhat[i] <- sum(X[i, ] * B[i, ])
    if (full) SE[i, ] <- sqrt(diag(A %*% t(A)))
  }
  res <- y - yhat; trS <- sum(S_diag); sig2 <- sum(res^2) / n
  aicc <- n * log(sig2) + n * log(2 * pi) + n * (n + trS) / (n - 2 - trS)
  if (full) SE <- SE * sqrt(sum(res^2) / (n - trS))
  list(B = B, SE = SE, aicc = aicc, trS = trS, res = res, yhat = yhat)
}
nn_grid <- round(seq(40, n * 0.6, length.out = 18))
aicc <- sapply(nn_grid, function(nn) gwr_fit(nn)$aicc)
nn_best <- nn_grid[which.min(aicc)]
g <- gwr_fit(nn_best, full = TRUE)
colnames(g$B) <- colnames(X); colnames(g$SE) <- colnames(X)

ols_std <- lm(y ~ X - 1)
cat("Adaptive bandwidth:", nn_best, "neighbours | effective parameters:", round(g$trS, 1),
    "\nGWR AICc:", round(g$aicc, 1), " | OLS AICc:",
    round(AIC(ols_std) + 2 * (k + 1) * (k + 2) / (n - k - 2), 1),
    "\nGWR R²:", round(1 - sum(g$res^2) / sum((y - mean(y))^2), 3))

study$gwr_dCan   <- g$B[, "dCan"] / sd(study$dCan)            # back to °C per pp
study$gwr_dCan_t <- g$B[, "dCan"] / g$SE[, "dCan"]
study$gwr_ash    <- g$B[, "ash_loss_pct"] / sd(study$ash_loss_pct)
study$gwr_ash_t  <- g$B[, "ash_loss_pct"] / g$SE[, "ash_loss_pct"]
summary(data.frame(`°C per 1 pp canopy lost` = -study$gwr_dCan, check.names = FALSE))

cat("Share of hexagons with |t| > 1.96 for ΔCanopy:", round(100 * mean(abs(study$gwr_dCan_t) > 1.96), 1), "%")

study$gwr_can10 <- -study$gwr_dCan
study$gwr_ash10 <- 10 * study$gwr_ash
sig_outline <- function(t) st_union(study[abs(t) > 1.96, ]) |> st_sf()
lim1 <- max(abs(study$gwr_can10))
g1 <- base_map(geom_sf(data = study, aes(fill = gwr_can10), colour = NA), "GWR coefficient: canopy change",
               "°C of relative warming per 1 pp of street canopy lost", labels = FALSE, bar = FALSE) +
  geom_sf(data = sig_outline(study$gwr_dCan_t), fill = NA, colour = "black", linewidth = 0.55) +
  scale_fill_distiller(palette = "RdBu", limits = c(-lim1, lim1), name = NULL) + theme(legend.key.width = unit(1.1, "cm"))
lim2 <- max(abs(study$gwr_ash10))
g2 <- base_map(geom_sf(data = study, aes(fill = gwr_ash10), colour = NA), "GWR coefficient: ash loss",
               "°C per 10 points of ash loss (% of 2016 street trees)", labels = FALSE, bar = FALSE) +
  geom_sf(data = sig_outline(study$gwr_ash_t), fill = NA, colour = "black", linewidth = 0.55) +
  scale_fill_distiller(palette = "RdBu", limits = c(-lim2, lim2), name = NULL) + theme(legend.key.width = unit(1.1, "cm"))
m_gwr <- plot_grid(g1, g2, ncol = 2)
m_gwr

rf_df <- st_drop_geometry(study)[, c("dLST", gwr_vars, "x_km", "y_km")]
study$block <- interaction(floor(study$x_km / 3), floor(study$y_km / 3), drop = TRUE)
blocks <- unique(study$block)
fold_blk <- setNames(sample(rep(1:5, length.out = length(blocks))), blocks)
fold_spatial <- fold_blk[as.character(study$block)]
fold_random  <- sample(rep(1:5, length.out = n))

cv_rmse <- function(folds) {
  pr_rf <- pr_ols <- numeric(n)
  for (f in 1:5) {
    tr <- folds != f; te <- folds == f
    rf <- ranger(dLST ~ ., data = rf_df[tr, c("dLST", gwr_vars)], num.trees = 500,
                 mtry = 2, min.node.size = 5, seed = 560)
    pr_rf[te]  <- predict(rf, rf_df[te, ])$predictions
    pr_ols[te] <- predict(lm(formula(m2), data = rf_df[tr, ]), rf_df[te, ])
  }
  c(RF = sqrt(mean((rf_df$dLST - pr_rf)^2)), OLS = sqrt(mean((rf_df$dLST - pr_ols)^2)))
}
cv_sp <- cv_rmse(fold_spatial); cv_rd <- cv_rmse(fold_random)
rmse_tab <- data.frame(Model = c("Random forest", "OLS (M2)"),
                       `Spatial-block CV RMSE (°C)` = cv_sp,
                       `Random CV RMSE (°C)` = cv_rd,
                       `Null RMSE (°C)` = sd(rf_df$dLST), check.names = FALSE)
rmse_tab |> mutate(across(where(is.numeric), ~ round(.x, 3))) |>
  kable(row.names = FALSE, caption = "Cross-validated prediction error") |>
  kable_styling(full_width = FALSE)

rf_full <- ranger(dLST ~ ., data = rf_df[, c("dLST", gwr_vars)], num.trees = 500,
                  mtry = 2, min.node.size = 5, importance = "permutation", seed = 560)

data.frame(var = names(rf_full$variable.importance), imp = rf_full$variable.importance) |>
  ggplot(aes(reorder(labs[var], imp), imp)) +
  geom_col(fill = "#2c7fb8") + coord_flip() +
  labs(x = NULL, y = "Permutation importance (increase in MSE)",
       title = "Random forest variable importance")

pdp <- function(var, grid_n = 30) {
  xs <- quantile(rf_df[[var]], seq(0.02, 0.98, length.out = grid_n))
  data.frame(var = var, x = xs, yhat = sapply(xs, function(v) {
    d <- rf_df; d[[var]] <- v; mean(predict(rf_full, d)$predictions) }))
}
pd <- bind_rows(lapply(c("dCan", "ash_loss_pct", "can16"), pdp))
ggplot(pd, aes(x, yhat)) + geom_line(linewidth = 1, colour = "#b2182b") +
  geom_rug(data = rf_df |> select(dCan, ash_loss_pct, can16) |>
             pivot_longer(everything(), names_to = "var", values_to = "x"),
           aes(x = x), inherit.aes = FALSE, alpha = 0.15, sides = "b") +
  facet_wrap(~ var, scales = "free_x", labeller = as_labeller(labs)) +
  labs(x = NULL, y = "Predicted Δ LST anomaly (°C)", title = "Random forest partial dependence")

# hinge (threshold) test on canopy change
cs <- quantile(study$dCan, seq(0.1, 0.9, by = 0.02))
rss <- sapply(cs, function(cc) {
  d <- st_drop_geometry(study); d$hinge <- pmin(d$dCan - cc, 0)
  deviance(lm(update(formula(m2), . ~ . + hinge), data = d)) })
c_best <- cs[which.min(rss)]
d_h <- st_drop_geometry(study); d_h$hinge <- pmin(d_h$dCan - c_best, 0)
m_hinge <- lm(update(formula(m2), . ~ . + hinge), data = d_h)
hinge_F <- anova(m2, m_hinge)
cat("Best breakpoint in ΔCanopy:", round(c_best, 2), "pp | F =", round(hinge_F$F[2], 2),
    "| p =", format.pval(hinge_F$`Pr(>F)`[2], digits = 2),
    "\n(The p-value is optimistic because the breakpoint was chosen from the data.)")

ts <- study |> st_drop_geometry() |> filter(loss_group != "Middle") |>
  select(loss_group, starts_with("anom_2")) |>
  pivot_longer(-loss_group, names_to = "scene", values_to = "anom") |>
  mutate(date = as.Date(sub("anom_", "", scene), "%Y%m%d")) |>
  group_by(loss_group, date) |>
  summarise(mean = mean(anom), se = sd(anom) / sqrt(n()), .groups = "drop")
gap <- ts |> select(loss_group, date, mean) |> pivot_wider(names_from = loss_group, values_from = mean) |>
  mutate(gap = `High loss (top 25%)` - `Low loss (bottom 25%)`)

t1 <- ggplot(ts, aes(date, mean, colour = loss_group)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se)) +
  geom_line() +
  scale_colour_manual(values = c("#b2182b", "#2166ac"), name = NULL) +
  labs(x = NULL, y = "Mean LST anomaly (°C)", title = "LST anomaly by scene") +
  theme(legend.position = "bottom")
ash_ts <- data.frame(year = c(2016, 2019, 2024, 2025),
                     ash = sapply(trees, function(t) sum(t$ash)))
t2 <- ggplot(ash_ts, aes(year, ash)) + geom_line(colour = "#4d4d4d") +
  geom_point(size = 2.5, colour = "#4d4d4d") +
  geom_text(aes(label = format(ash, big.mark = ",")), vjust = -0.9, size = 3.3) +
  scale_y_continuous(limits = c(0, max(ash_ts$ash) * 1.15), labels = scales::comma) +
  scale_x_continuous(breaks = ash_ts$year) +
  labs(x = NULL, y = "Live street ash trees", title = "Street ash in the city inventories")
t1 | t2

gap |> mutate(across(where(is.numeric), ~ round(.x, 3))) |>
  kable(caption = "High-minus-low loss gap in LST anomaly by scene (°C)") |>
  kable_styling(full_width = FALSE)

library(htmltools)
web <- study |>
  transmute(dLST = round(dLST, 2), dCan = round(dCan, 2), ash = round(ash_loss_pct, 1),
            can16 = round(can16, 2), gwr = round(gwr_can10, 3), lisa = as.character(lisa),
            ash16 = ash16, ash24 = ash24, n16 = n16) |>
  st_transform(4326)
tmp <- tempfile(fileext = ".geojson")
st_write(web, tmp, quiet = TRUE, layer_options = "COORDINATE_PRECISION=5")
gj <- paste(readLines(tmp, warn = FALSE), collapse = "")

js <- paste0("
(function(){
var data = ", gj, ";
var map = L.map('ashmap', {scrollWheelZoom: false}).setView([43.075, -89.40], 12);
L.tileLayer('https://{s}.basemaps.cartocdn.com/light_all/{z}/{x}/{y}{r}.png',
  {attribution: '&copy; OpenStreetMap contributors &copy; CARTO', maxZoom: 18}).addTo(map);
function ramp(cols, brks){ return function(v){ for (var i=0;i<brks.length;i++){ if (v < brks[i]) return cols[i]; } return cols[cols.length-1]; }; }
var L_ = {
 'Relative warming (°C)': {f:'dLST', c: ramp(['#2166ac','#67a9cf','#d1e5f0','#f7f7f7','#fddbc7','#ef8a62','#b2182b'], [-1.5,-0.75,-0.25,0.25,0.75,1.5]), b:['< -1.5','-1.5 to -0.75','-0.75 to -0.25','-0.25 to 0.25','0.25 to 0.75','0.75 to 1.5','> 1.5']},
 'Street canopy change (pp)': {f:'dCan', c: ramp(['#8c510a','#d8b365','#f6e8c3','#c7eae5','#5ab4ac','#01665e'], [-1,-0.5,0,0.5,1]), b:['< -1','-1 to -0.5','-0.5 to 0','0 to 0.5','0.5 to 1','> 1']},
 'Ash loss (% of 2016 trees)': {f:'ash', c: ramp(['#ffffb2','#fecc5c','#fd8d3c','#f03b20','#bd0026'], [5,10,20,30]), b:['< 5','5 to 10','10 to 20','20 to 30','> 30']},
 'GWR: °C per pp canopy lost': {f:'gwr', c: ramp(['#f7f7f7','#fddbc7','#f4a582','#d6604d','#b2182b'], [0.05,0.1,0.15,0.2]), b:['< 0.05','0.05 to 0.10','0.10 to 0.15','0.15 to 0.20','> 0.20']},
 'Hot and cool spots (LISA)': {f:'lisa', c: function(v){ return {'Hot spot (High-High)':'#ca0020','Cool spot (Low-Low)':'#0571b0','High-Low outlier':'#f4a582','Low-High outlier':'#92c5de'}[v] || '#e6e3dc'; }, b:null}
};
function popup(p){ return '<b>Relative warming:</b> '+p.dLST+' °C<br><b>Canopy change:</b> '+p.dCan+' pp (2016: '+p.can16+'%)'+
  '<br><b>Ash loss:</b> '+p.ash+'% ('+p.ash16+' ash in 2016, '+p.ash24+' in 2024)<br><b>Street trees 2016:</b> '+p.n16+
  '<br><b>GWR canopy effect:</b> '+p.gwr+' °C/pp<br><b>LISA:</b> '+p.lisa; }
var layers = {};
Object.keys(L_).forEach(function(k){
  var d = L_[k];
  layers[k] = L.geoJSON(data, {style: function(ft){ return {fillColor: d.c(ft.properties[d.f]), fillOpacity: 0.78, color: 'white', weight: 0.6}; },
    onEachFeature: function(ft, lyr){ lyr.bindPopup(popup(ft.properties));
      lyr.on('mouseover', function(){ lyr.setStyle({weight: 2.5, color: '#222'}); });
      lyr.on('mouseout', function(){ lyr.setStyle({weight: 0.6, color: 'white'}); }); }});
});
var legend = L.control({position: 'bottomright'});
legend.onAdd = function(){ this._div = L.DomUtil.create('div', 'ashlegend'); return this._div; };
legend.addTo(map);
function setLegend(k){ var d = L_[k], h = '<b>'+k+'</b><br>';
  if (d.b) { var vals = {'dLST':[-2,-1,-0.5,0,0.5,1,2],'dCan':[-2,-0.7,-0.2,0.2,0.7,2],'ash':[2,7,15,25,40],'gwr':[0.02,0.07,0.12,0.17,0.3]}[d.f];
    d.b.forEach(function(lab,i){ h += '<i style=\"background:'+d.c(vals[i])+'\"></i>'+lab+'<br>'; }); }
  else { ['Hot spot (High-High)','Cool spot (Low-Low)','High-Low outlier','Low-High outlier','Not significant'].forEach(function(lab){ h += '<i style=\"background:'+d.c(lab)+'\"></i>'+lab+'<br>'; }); }
  legend._div.innerHTML = h; }
var first = 'Relative warming (°C)';
layers[first].addTo(map); setLegend(first);
L.control.layers(layers, null, {collapsed: false}).addTo(map);
map.on('baselayerchange', function(e){ setLegend(e.name); });
L.control.scale({imperial: false}).addTo(map);
map.fitBounds(layers[first].getBounds());
})();
")

tagList(
  tags$style(HTML(paste(readLines("lib/leaflet/leaflet.css", warn = FALSE), collapse = "\n"))),
  tags$style(HTML("#ashmap{height:620px;border-radius:6px;border:1px solid #ccc}
    .ashlegend{background:rgba(255,255,255,.92);padding:8px 10px;font-size:12px;line-height:18px;border-radius:5px;box-shadow:0 1px 4px rgba(0,0,0,.3)}
    .ashlegend i{width:16px;height:12px;float:left;margin:3px 7px 0 0;opacity:.85}")),
  tags$div(id = "ashmap"),
  tags$script(HTML(paste(readLines("lib/leaflet/leaflet.js", warn = FALSE), collapse = "\n"))),
  tags$script(HTML(js))
)

sessionInfo()$R.version$version.string
## [1] "R version 4.3.3 (2024-02-29)"
