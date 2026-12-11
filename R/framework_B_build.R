# Framework B, data build: small-area education and certified 2024 votes on one geography (census block groups,
# grouped into ZIP Code Tabulation Areas), cached under data/raw/derived_framework_B/ for R/framework_B_analysis.R.
# Stage 1 (about a minute): block groups with ACS 2019-2023 education and race, their ZCTA, and a ZIP-to-ZCTA
# crosswalk for CES respondents. Stage 2 (about 15 minutes): NYT 2024 precinct results allocated to block groups.
#
# Sources and the names used (read from the files, not guessed):
# - ACS 2019-2023 five-year table-based summary file, B29002 (citizens 18+ by educational attainment), every summary
#   level; block groups are GEO_ID "1500000US" + 12-digit GEOID. E001 total, E002 less than 9th grade, E003 9th-12th
#   no diploma, E004 high school, E005 some college, E006 associate's, E007 bachelor's, E008 graduate or professional.
#   Already local in data/raw/acs2023_5yr_county/ (downloaded by R/ces2024_county_truth.R).
# - Same summary file, B03002 (total population by Hispanic origin and race): E001 total, E003 not Hispanic White alone,
#   E004 not Hispanic Black alone, E006 not Hispanic Asian alone, E012 Hispanic or Latino (checked against the national
#   row: 193.3M White alone of 332.4M, 63.1M Hispanic). Total population, not citizens: used only to band areas.
# - TIGER/Line cartographic boundary files: cb_2023_us_bg_500k (STATEFP, COUNTYFP, TRACTCE, GEOID, ALAND) and
#   cb_2020_us_zcta520_500k (ZCTA5CE20). Cartographic files are clipped to the shoreline, so water does not count as area.
# - ZIP Code to ZCTA crosswalk (UDS Mapper, published by HRSA at data.hrsa.gov/DataDownload/GeoCareNavigator/; ZCTAs of
#   TIGER 2022, ZIP codes of March 2023): sheet ZiptoZCTA, fields ZIP_CODE, PO_NAME, STATE, ZIP_TYPE, zcta,
#   zip_join_type ("Zip matches ZCTA", "Spatial join to ZCTA" for PO-box and unique ZIPs, two others). Read with
#   GDAL's XLSX driver because readxl is not installed.
# - New York Times 2024 precinct results with geometry (TopoJSON, longitude/latitude): state, GEOID (county FIPS + "-"
#   + precinct id), votes_dem, votes_rep, votes_total, official_boundary (false = boundary drawn by the NYT, e.g.
#   from voter addresses). Alaska is not covered; some Oklahoma and South Dakota counties are missing; New England
#   reports by town. Votes as published by the NYT, not the final certified canvass; compared with MEDSL below.
# Run from the repo root: Rscript R/framework_B_build.R   (about 15 minutes; stage 1 alone: Rscript R/framework_B_build.R 1)
set.seed(507)
source("R/ces2024_setup_core.R")
source("R/ces2024_estimators.R")
suppressPackageStartupMessages({
  library(sf)
  library(parallel)
})
sf_use_s2(FALSE)   # planar operations in an equal-area projection; s2 is not needed and is slower

stage_only <- commandArgs(trailingOnly = TRUE)
der <- "data/raw/derived_framework_B"
dir.create(der, recursive = TRUE, showWarnings = FALSE)
ea_crs <- 5070     # NAD83 / CONUS Albers: equal-area, so area shares are true shares (Hawaii too, with shape distortion)
n_cores <- 2      # the machine is shared with other long jobs; the result does not depend on the core count
t_start <- Sys.time()

read_acs5 <- function(f) read_delim(f, delim = "|", col_types = cols(GEO_ID = "c", .default = "d"), progress = FALSE)
acs5_url <- "https://www2.census.gov/programs-surveys/acs/summary_file/2023/table-based-SF/data/5YRData"
get_file <- function(f, url) {
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(f)) download.file(url, f, quiet = TRUE, mode = "wb")
  f
}
f_b29002 <- get_file("data/raw/acs2023_5yr_county/acsdt5y2023-b29002.dat", file.path(acs5_url, "acsdt5y2023-b29002.dat"))
f_b03002 <- get_file("data/raw/acs2023_5yr_bg/acsdt5y2023-b03002.dat", file.path(acs5_url, "acsdt5y2023-b03002.dat"))
f_xwalk <- get_file("data/raw/zip_zcta/ZIP_Code_to_ZCTA_Crosswalk_HRSA.xlsx",
                    "https://data.hrsa.gov/DataDownload/GeoCareNavigator/ZIP%20Code%20to%20ZCTA%20Crosswalk.xlsx")
state_fips <- fips %>% transmute(STATEFP = sprintf("%02d", state_fips), state_po)

# ==== Stage 1: block groups, their ZCTA, education and race ====
xwalk <- st_read(f_xwalk, layer = "ZiptoZCTA", quiet = TRUE, options = "HEADERS=FORCE") %>%
  transmute(zip = ZIP_CODE, zcta = zcta, zip_state = STATE, zip_join_type) %>%
  distinct()   # ZIP 42223 (Fort Campbell) is listed twice with identical fields
stopifnot(!anyDuplicated(xwalk$zip), all(nchar(xwalk$zip) == 5))
saveRDS(xwalk, file.path(der, "zip_zcta.rds"))

bg_geo <- st_read("/vsizip/data/raw/tiger/cb_2023_us_bg_500k.zip/cb_2023_us_bg_500k.shp", quiet = TRUE) %>%
  select(GEOID, STATEFP, ALAND) %>%
  inner_join(state_fips, by = "STATEFP") %>%   # drops Puerto Rico and the island areas
  st_transform(ea_crs)
zcta_geo <- st_read("/vsizip/data/raw/tiger/cb_2020_us_zcta520_500k.zip/cb_2020_us_zcta520_500k.shp", quiet = TRUE) %>%
  select(zcta = ZCTA5CE20) %>% st_transform(ea_crs)

# A block group belongs to the ZCTA that contains a point on its surface; urban block groups are much smaller than
# ZCTAs, rural ones can straddle two, and the error is the same for the CES and the certified side because both are
# grouped through these block groups. Block groups whose point falls outside every ZCTA (water, parks, unpopulated
# land) take the nearest ZCTA.
pt <- st_point_on_surface(st_geometry(bg_geo))
hit <- st_intersects(pt, zcta_geo)
bg_zcta <- vapply(hit, function(i) if (length(i)) zcta_geo$zcta[i[1]] else NA_character_, "")
miss <- is.na(bg_zcta)
bg_zcta[miss] <- zcta_geo$zcta[st_nearest_feature(pt[miss], zcta_geo)]

edu <- read_acs5(f_b29002) %>% filter(grepl("^1500000US", GEO_ID)) %>%
  transmute(GEOID = sub("1500000US", "", GEO_ID), cvap = B29002_E001,
            n_hs_or_less = B29002_E002 + B29002_E003 + B29002_E004, n_some_college = B29002_E005 + B29002_E006,
            n_degree = B29002_E007 + B29002_E008)
race <- read_acs5(f_b03002) %>% filter(grepl("^1500000US", GEO_ID)) %>%
  transmute(GEOID = sub("1500000US", "", GEO_ID), pop = B03002_E001, pop_white = B03002_E003, pop_black = B03002_E004,
            pop_asian = B03002_E006, pop_hispanic = B03002_E012)
bg <- st_drop_geometry(bg_geo) %>%
  mutate(zcta = bg_zcta, zcta_by_nearest = miss, county = substr(GEOID, 1, 5), tract = substr(GEOID, 1, 11)) %>%
  left_join(edu, by = "GEOID") %>% left_join(race, by = "GEOID") %>%
  mutate(n_no_degree = n_hs_or_less + n_some_college)
stopifnot(!anyDuplicated(bg$GEOID), mean(!is.na(bg$cvap)) > 0.999)
bg <- bg %>% mutate(across(c(cvap:n_degree, pop:pop_hispanic, n_no_degree), ~ coalesce(.x, 0)))
saveRDS(bg, file.path(der, "bg.rds"))
# Small ZCTAs can hold no block-group point. A CES respondent in one of them is placed in the ZCTA of the block group
# that contains a point on that ZCTA's surface (the ZCTA it sits inside or next to).
zpt <- st_point_on_surface(st_geometry(zcta_geo))
zhit <- st_intersects(zpt, bg_geo)
zcta_host <- tibble(zcta = zcta_geo$zcta,
                    host_bg = vapply(zhit, function(i) if (length(i)) bg_geo$GEOID[i[1]] else NA_character_, "")) %>%
  mutate(host_zcta = ifelse(zcta %in% bg$zcta, zcta, bg$zcta[match(host_bg, bg$GEOID)]))
saveRDS(zcta_host, file.path(der, "zcta_host.rds"))
cat(sprintf("Stage 1 done: %d block groups (%d placed by nearest ZCTA, %.4f of CVAP), %d ZCTAs, %.1f min\n",
            nrow(bg), sum(miss), sum(bg$cvap[bg$zcta_by_nearest]) / sum(bg$cvap), n_distinct(bg$zcta),
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
if ("1" %in% stage_only) quit(save = "no")

# ==== Stage 2: precinct votes allocated to block groups ====
prec <- st_read("/vsigzip/data/raw/nyt_precincts2024/precincts-with-results.topojson.gz", quiet = TRUE)
st_crs(prec) <- 4326   # the TopoJSON carries no CRS; coordinates are longitude/latitude
prec <- prec %>% transmute(pid = seq_len(n()), state_po = state, precinct = GEOID, county = substr(GEOID, 1, 5),
                           harris = votes_dem, trump = votes_rep, total = votes_total, official = official_boundary)
stopifnot(!anyNA(prec$harris), !anyNA(prec$trump), !anyNA(prec$official), all(prec$state_po %in% state_fips$state_po))
prec <- st_transform(prec, ea_crs)
prec_tab <- st_drop_geometry(prec)
prec_tab$area <- as.numeric(st_area(prec))
cat(sprintf("Precincts read: %d, %.1f min\n", nrow(prec), as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

# Intersect each state's precincts with its block groups. Precincts are matched only to block groups of their own
# state: across a state line the overlap is boundary noise. Invalid rings (self-intersections in the published
# polygons) are repaired first. GEOS can still stop on a "non-noded intersection" (California), so precincts go in
# chunks of 500; a failing chunk is redone precinct by precinct, a failing precinct is retried with a zero-width
# buffer, and if that fails too its votes go to the block group under a point on its surface (counted in the log
# and in precincts.rds as fallback). Each state is cached, so a rerun only redoes missing states.
piece_dir <- file.path(der, "pieces_by_state")
dir.create(piece_dir, showWarnings = FALSE)
as_pieces <- function(x) data.frame(pid = x$pid, GEOID = x$GEOID, area = as.numeric(st_area(x)), fallback = FALSE)
# Last resort: the whole precinct to the block group under its centroid (area = the precinct's, so weights are 1)
point_piece <- function(p, bb) {
  j <- tryCatch(st_intersects(st_centroid(st_geometry(p)), bb)[[1]], error = function(e) integer(0))
  data.frame(pid = p$pid, GEOID = if (length(j)) bb$GEOID[j[1]] else NA_character_,
             area = prec_tab$area[prec_tab$pid == p$pid], fallback = TRUE)
}
intersect_one <- function(p, bb) tryCatch(as_pieces(suppressWarnings(st_intersection(p, bb))), error = function(e)
  tryCatch(as_pieces(suppressWarnings(st_intersection(st_buffer(p, 0), bb))), error = function(e) point_piece(p, bb)))
# Repair invalid outlines one by one: GEOS's MakeValid itself stops on one California precinct (06061-0231257,
# "non-noded intersection"); such a precinct is tried with a zero-width buffer and is otherwise marked broken.
repair <- function(x) {
  broken <- rep(FALSE, nrow(x))
  for (k in which(!(st_is_valid(x) %in% TRUE))) {
    g <- tryCatch(st_make_valid(st_geometry(x)[k]), error = function(e) tryCatch(st_buffer(st_geometry(x)[k], 0), error = function(e) NULL))
    if (is.null(g)) broken[k] <- TRUE else st_geometry(x)[k] <- g
  }
  attr(x, "broken") <- broken
  x
}
intersect_state <- function(st) {
  f <- file.path(piece_dir, paste0(st, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- Sys.time()
  # Precinct outlines are simplified to a 10 m tolerance (in Wisconsin: 0.05% of intersection area moved,
  # intersection 40% faster); block-group outlines are already generalised in the cartographic file. Where
  # simplifying leaves an outline that cannot be repaired, the unsimplified one is used.
  pp <- repair(prec[prec$state_po == st, "pid"])
  broken <- attr(pp, "broken")
  pp_ok <- pp[!broken, ]
  pp_s <- repair(st_simplify(pp_ok, dTolerance = 10))
  pp_use <- rbind(pp_s[!attr(pp_s, "broken"), ], pp_ok[attr(pp_s, "broken"), ])
  bb <- bg_geo[bg_geo$state_po == st, "GEOID"]
  chunks <- split(seq_len(nrow(pp_use)), ceiling(seq_len(nrow(pp_use)) / 500))
  # unname(): bind_rows() would read a named list of data frames as columns
  out <- bind_rows(c(
    unname(lapply(chunks, function(i) tryCatch(as_pieces(suppressWarnings(st_intersection(pp_use[i, ], bb))),
                                               error = function(e) bind_rows(lapply(i, function(k) intersect_one(pp_use[k, ], bb)))))),
    lapply(which(broken), function(k) point_piece(pp[k, ], bb))))
  out <- out[!is.na(out$GEOID), ]
  saveRDS(out, f)
  cat(sprintf("  %s: %d precincts (%d unrepairable), %d pieces, %d precincts by point fallback, %.1f min\n", st, nrow(pp), sum(broken),
              nrow(out), length(unique(out$pid[out$fallback])), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  out
}
states_run <- names(sort(table(prec_tab$state_po), decreasing = TRUE))   # largest first, for load balance
pieces <- mclapply(states_run, intersect_state, mc.cores = n_cores, mc.preschedule = FALSE)
bad <- !vapply(pieces, is.data.frame, TRUE)
if (any(bad)) stop("intersection failed for ", paste(states_run[bad], collapse = ", "), ": ", paste(unlist(pieces[bad]), collapse = "; "))
pieces <- bind_rows(pieces) %>% mutate(fallback = coalesce(fallback, FALSE)) %>% filter(area > 0)
cat(sprintf("Intersections: %d pieces, %.1f min\n", nrow(pieces), as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

# Allocation weights within each precinct. Areal: the share of the precinct's land (inside block groups) in each
# block group, i.e. votes spread evenly over land. Dasymetric (primary): the same pieces weighted by the block group's
# CVAP density, i.e. votes spread in proportion to adult citizens, which matters where a precinct joins a dense
# block group and an empty one. Precincts whose pieces hold no CVAP fall back to the areal weights.
bg_area <- setNames(as.numeric(st_area(bg_geo)), bg_geo$GEOID)
pieces <- pieces %>%
  mutate(cvap_piece = bg$cvap[match(GEOID, bg$GEOID)] * area / bg_area[GEOID],
         w_area = area / ave(area, pid, FUN = sum),
         cvap_tot = ave(cvap_piece, pid, FUN = sum),
         w_dasy = ifelse(cvap_tot > 0, cvap_piece / cvap_tot, w_area)) %>%
  select(-cvap_tot)
prec_tab <- prec_tab %>%
  left_join(pieces %>% group_by(pid) %>% summarise(area_in_bg = sum(area), n_bg = n(), fallback = any(fallback), .groups = "drop"), by = "pid") %>%
  mutate(area_in_bg = coalesce(area_in_bg, 0), n_bg = coalesce(n_bg, 0L), fallback = coalesce(fallback, FALSE))

alloc <- function(wcol) pieces %>%
  transmute(GEOID, w = .data[[wcol]], pid) %>%
  left_join(prec_tab %>% select(pid, harris, trump, total, official), by = "pid") %>%
  group_by(GEOID) %>%
  summarise(harris = sum(w * harris), trump = sum(w * trump), total = sum(w * total),
            generated_2p = sum(w * (harris + trump) * !official), n_precincts = n(), .groups = "drop")
bg_votes <- full_join(alloc("w_dasy"),
                      alloc("w_area") %>% select(GEOID, harris_area = harris, trump_area = trump, total_area = total),
                      by = "GEOID")
# Coverage of each block group by precinct polygons: area of its pieces over its area
bg_votes <- bg_votes %>%
  left_join(pieces %>% group_by(GEOID) %>% summarise(covered_area = sum(area), .groups = "drop"), by = "GEOID")
bg_cov <- tibble(GEOID = bg_geo$GEOID, bg_area = bg_area) %>%
  left_join(bg_votes, by = "GEOID") %>%
  mutate(across(c(harris:total_area, covered_area), ~ coalesce(.x, 0)), n_precincts = coalesce(n_precincts, 0L),
         area_coverage = pmin(1, covered_area / bg_area))

saveRDS(prec_tab, file.path(der, "precincts.rds"))
saveRDS(pieces, file.path(der, "precinct_bg_pieces.rds"))
saveRDS(bg_cov, file.path(der, "bg_votes.rds"))
cat(sprintf("Stage 2 done: two-party votes in precincts %.0f, allocated %.0f (%.5f); total %.1f min\n",
            sum(prec_tab$harris + prec_tab$trump), sum(bg_cov$harris + bg_cov$trump),
            sum(bg_cov$harris + bg_cov$trump) / sum(prec_tab$harris + prec_tab$trump),
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
