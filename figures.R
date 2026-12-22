source("model.R")
library(ggrepel)
library(sf)
library(tigris)
options(tigris_use_cache = TRUE)

save_fig <- function(p, file, width, height, dpi = 220) {
  ggsave(file.path("figures", file), p, width = width, height = height, dpi = dpi, bg = "white")
}

labels <- c(baseline = "No intervention", isolation = "Isolation only",
            status_quo = "Status quo\n(21-day quarantine)",
            targeted = "Targeted\n(<90% coverage)", short_q = "14-day quarantine")

### 1) Observed outbreak (SC DPH press releases) ----------------------------------
# One row per outbreak update, with hand-coded corrections for early releases
# whose wording was irregular (data/manual_overrides.csv).
releases  <- read_csv("data/releases.csv", show_col_types = FALSE)
overrides <- read_csv("data/manual_overrides.csv", show_col_types = FALSE)

obs <- releases |>
  filter(release_type == "outbreak_update") |>
  select(date, outbreak_total, quarantine_n, isolation_n)
for (i in seq_len(nrow(overrides))) {
  o <- overrides[i, ]
  if (o$field %in% names(obs)) obs[obs$date == o$date, o$field] <- o$value
}
obs <- obs |>
  arrange(date) |>
  filter(!is.na(outbreak_total)) |>
  distinct(date, .keep_all = TRUE) |>   # final release repeats the previous one
  mutate(new_cases_per_day = (outbreak_total - lag(outbreak_total)) /
           as.numeric(date - lag(date)))

scale_q <- max(obs$quarantine_n, na.rm = TRUE) / max(obs$new_cases_per_day, na.rm = TRUE)
p_obs <- ggplot(obs, aes(x = date)) +
  geom_col(aes(y = new_cases_per_day * scale_q, fill = "New cases per day"),
           width = 3, alpha = 0.6) +
  geom_line(data = filter(obs, !is.na(quarantine_n)),
            aes(y = quarantine_n, colour = "In quarantine"), linewidth = 0.9) +
  geom_point(data = filter(obs, !is.na(quarantine_n)),
             aes(y = quarantine_n, colour = "In quarantine"), size = 1.2) +
  geom_line(data = filter(obs, !is.na(isolation_n)),
            aes(y = isolation_n, colour = "In isolation"), linewidth = 0.9) +
  scale_y_continuous(name = "People currently in quarantine / isolation",
                     sec.axis = sec_axis(~ . / scale_q, name = "New cases per day")) +
  scale_fill_manual(values = c("New cases per day" = "grey55"), name = NULL) +
  scale_colour_manual(values = c("In quarantine" = "#2a6fb0", "In isolation" = "#d9822b"),
                      name = NULL) +
  scale_x_date(date_breaks = "1 month", date_labels = "%b %Y") +
  labs(title = "2025-26 Upstate South Carolina measles outbreak (997 cases)",
       subtitle = "Twice-weekly SC DPH press releases; quarantine census first reported Nov 4, 2025",
       x = NULL, caption = "Source: SC Department of Public Health news releases") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank())
save_fig(p_obs, "fig_cases_quarantine.png", 9, 5, dpi = 200)


# Gravity network map
flow <- sweep(p_main, 2, sp$N, "*")#flow[j, k] = N_k * p[j, k]
W <- flow + t(flow)
diag(W) <- 0
keep <- matrix(FALSE, n_sch, n_sch)
for (j in 1:n_sch) keep[order(W[, j], decreasing = TRUE)[1:3], j] <- TRUE
keep <- (keep | t(keep)) & upper.tri(keep)
ed <- which(keep, arr.ind = TRUE)

crs_m <- 32617# UTM 17N
xy <- st_coordinates(st_transform(st_as_sf(sp, coords = c("lon", "lat"), crs = 4326), crs_m))
edges <- data.frame(x = xy[ed[, 1], 1], y = xy[ed[, 1], 2],
                    xend = xy[ed[, 2], 1], yend = xy[ed[, 2], 2],
                    w = pmax(W[ed] / max(W[ed]), 1e-3))
edges <- edges[order(edges$w), ]
aff <- read_excel(xlsx, sheet = "Affected Schools")
nodes <- data.frame(x = xy[, 1], y = xy[, 2], N = sp$N, unvax = 1 - sp$cov,
                    affected = sp$school %in% aff$`Name in 45-day report`)
nodes <- nodes[order(nodes$N, decreasing = TRUE), ]   # small schools on top

spart <- st_transform(counties(state = "SC", cb = TRUE, year = 2023), crs_m)
spart <- spart[spart$NAME == "Spartanburg", ]
towns <- st_transform(places(state = "SC", cb = TRUE, year = 2023), crs_m)
towns <- towns[st_intersects(towns, spart, sparse = FALSE)[, 1], ]
bb <- st_bbox(st_buffer(spart, 1500))

p_map <- ggplot() +
  geom_sf(data = spart, fill = "grey95", colour = "grey40") +
  geom_sf(data = towns, fill = "grey85", colour = NA) +
  geom_segment(data = edges, aes(x = x, y = y, xend = xend, yend = yend, linewidth = w),
               colour = "grey30") +
  geom_point(data = nodes, aes(x, y, size = N, fill = unvax, colour = affected),
             shape = 21, stroke = 0.8) +
  scale_linewidth_continuous(range = c(0.1, 2), limits = c(1e-3, 1), trans = "log10",
                             breaks = c(0.01, 0.1, 1), labels = c("1%", "10%", "100%"),
                             name = "Link strength\n(% of strongest,\nlog scale)") +
  scale_size_area(max_size = 7, name = "Enrollment", breaks = c(250, 1000, 2500)) +
  # capped at 40% so differences among typical schools show
  scale_fill_viridis_c(limits = c(0, 0.4), oob = scales::squish,
                       breaks = seq(0, 0.4, 0.1),
                       labels = c("0%", "10%", "20%", "30%", "40%+"),
                       name = "Unvaccinated\nstudents") +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey60"),
                      labels = c(`TRUE` = "Exposure reported", `FALSE` = "No exposure reported"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4, fill = "white", stroke = 1))) +
  coord_sf(crs = crs_m, xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]) +
  labs(x = "Longitude", y = "Latitude") +
  theme_bw(base_size = 11)
save_fig(p_map, "fig_gravity_network.png", 9.5, 9, dpi = 200)

### 4) Cumulative cases over time ----------------------------------------------------
cum <- map_dfr(runs, \(y) tibble(time = 0:300, cases = colSums(y$cases)), .id = "scenario") |>
  mutate(scenario = factor(scenario, names(labels)))

# targeted is dashed so the status-quo line underneath it stays visible
p_cum <- ggplot(cum, aes(time, cases, colour = scenario, linetype = scenario)) +
  geom_line(linewidth = 1) +
  scale_colour_discrete(labels = labels, name = "Scenario") +
  scale_linetype_manual(values = c(baseline = "solid", isolation = "solid",
                                   status_quo = "solid", targeted = "22", short_q = "solid"),
                        labels = labels, name = "Scenario") +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Days since outbreak start", y = "Cumulative cases") +
  theme_bw(base_size = 12) +
  theme(legend.key.height = unit(1.4, "lines"))
save_fig(p_cum, "fig_cumulative_cases.png", 8, 4.8)
### 5) New infections per day: seed schools vs other schools --------------------------
# Shows the two waves: the seed school (Global Academy, 21% coverage) saturates
# first, then the epidemic accelerates again in the other schools.
grp <- case_when(sp$school == "Global Academy of SC" ~ "Global Academy (seed)",
                 sp$school == "Fairforest Elementary" ~ "Fairforest Elementary (seed)",
                 TRUE ~ "Other 91 schools")
inc <- map_dfr(runs, function(y) {
  new <- t(apply(y$cases, 1, diff))   # school x day
  map_dfr(unique(grp), \(gname) tibble(time = 1:300, group = gname,
                                       new_cases = colSums(new[grp == gname, , drop = FALSE])))
}, .id = "scenario") |>
  mutate(scenario = factor(scenario, names(labels), gsub("\n", " ", labels)),
         group = factor(group, c("Global Academy (seed)", "Fairforest Elementary (seed)",
                                 "Other 91 schools")))

p_inc <- ggplot(inc, aes(time, new_cases, colour = group)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~scenario, ncol = 1, scales = "free_y") +
  labs(x = "Days since outbreak start", y = "New infections per day", colour = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top")
save_fig(p_inc, "fig_cases_by_school.png", 7.5, 9.5)
