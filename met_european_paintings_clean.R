# ============================================================
# THE METROPOLITAN MUSEUM OF ART
# European Paintings — Collection Research
# ============================================================
# Structure
#   0.     Setup (packages, palette, theme, parameters, helper functions)
#   1–18.  Data preparation and analysis (no plots)
#   19.    Donor concentration
#   20.    Formal trend tests
#   21.    Robustness checks
#   22.    Data frames used by charts and graphs
#   23.    TABLES (gt)
#   24.    CHARTS  (categorical comparisons and compositions: bars, stacked columns)
#   25.    GRAPHS  (change over time: lines, scatter with fitted trend)
# ============================================================


# 0. Setup --------------------------------------------------------------
library(tidyverse)
library(janitor)
library(gt)        # install.packages("gt")
library(sandwich)  # install.packages("sandwich")
library(showtext)

font_add_google("Playfair Display", "playfair")
showtext_auto()

# 0.1 Museum research color palette
museum_palette <- c(
  burgundy = "#7B2D3B",
  gold = "#B08D57",
  slate = "#647785",
  sage = "#899681",
  ivory = "#F6F1E8",
  charcoal = "#2C2926"
)


# 0.2 Museum ggplot theme
museum_theme <- theme_minimal(
  base_size = 15,
  base_family = "playfair"
) +
  theme(
    plot.title = element_text(
      family = "playfair",
      face = "bold",
      size = 23,
      color = museum_palette["charcoal"]
    ),
    plot.subtitle = element_text(
      size = 13,
      color = museum_palette["slate"]
    ),
    plot.caption = element_text(
      size = 10,
      color = museum_palette["slate"],
      hjust = 0
    ),
    axis.title = element_text(
      face = "bold",
      size = 13,
      color = museum_palette["charcoal"]
    ),
    axis.text = element_text(
      size = 12,
      color = museum_palette["charcoal"]
    ),
    legend.title = element_text(
      face = "bold",
      size = 13,
      color = museum_palette["charcoal"]
    ),
    legend.text = element_text(
      size = 12,
      color = museum_palette["charcoal"]
    )
  )

# 0.3 Parameters
# Minimum paintings per decade for a decade to enter any trend test
min_decade_n <- 30

# Acquisition channel colours (stack order = factor order)
channel_colors <- c(
  "Philanthropic transfers" = "#7B2D3B",
  "Purchase-related" = "#B08D57",
  "Fund / Endowment" = "#899681",
  "Unknown / Unclassified" = "#C4B8A8"
)

# 0.4 Helper functions

# Concentration metrics per accession decade for any identity key
decade_concentration <- function(df, key) {
  df %>%
    filter(!is.na(decade), !is.na({{ key }})) %>%
    count(decade, {{ key }}) %>%
    group_by(decade) %>%
    summarise(
      n_keys = n(),
      n_paintings = sum(n),
      top_10_n = sum(head(sort(n, decreasing = TRUE), 10)),
      top_10_share = top_10_n / n_paintings * 100,
      hhi = sum((n / sum(n))^2) * 10000,
      .groups = "drop"
    )
}

# Overall concentration metrics for the artist key
overall_concentration <- function(df) {
  df %>%
    filter(!is.na(artist_key)) %>%
    count(artist_key) %>%
    summarise(
      n_artists = n(),
      n_paintings = sum(n),
      top_10_share = sum(head(sort(n, decreasing = TRUE), 10)) / sum(n) * 100,
      hhi = sum((n / sum(n))^2) * 10000
    )
}

# Heteroskedasticity-robust (HC3) coefficient, SE and p-value
hc3_coef <- function(fit, term = "decade") {
  b <- coef(fit)[[term]]
  se <- sqrt(diag(vcovHC(fit, type = "HC3")))[[term]]
  p <- 2 * pt(-abs(b / se), df = fit$df.residual)
  c(b = b, se = se, p = p)
}

# Trend test: outcome ~ decade (+ log volume), plus Kendall tau
trend_row <- function(panel, outcome, label,
                      volume = "n_paintings", min_n = min_decade_n) {

  d <- panel %>%
    filter(decade < 2020, .data[[volume]] >= min_n)

  fit_control <- lm(
    reformulate(c("decade", paste0("log(", volume, ")")), response = outcome),
    data = d
  )
  fit_plain <- lm(reformulate("decade", response = outcome), data = d)

  kendall <- suppressWarnings(
    cor.test(d$decade, d[[outcome]], method = "kendall", exact = FALSE)
  )

  r_control <- hc3_coef(fit_control)
  r_plain <- hc3_coef(fit_plain)

  tibble(
    Specification = label,
    Decades = nrow(d),
    `Slope / 10 years (no control)` = r_plain[["b"]] * 10,
    `Slope / 10 years (volume control)` = r_control[["b"]] * 10,
    `HC3 SE (10 years)` = r_control[["se"]] * 10,
    `p (volume control)` = r_control[["p"]],
    `Kendall tau` = unname(kendall$estimate),
    `Kendall p` = kendall$p.value
  )
}

# Shared gt table style
museum_table_style <- function(table, title, subtitle) {

  table %>%
    tab_header(
      title = md(paste0("**", title, "**")),
      subtitle = subtitle
    ) %>%
    tab_options(
      table.background.color = "#F6F1E8",
      heading.background.color = "#F6F1E8",
      column_labels.background.color = "#7B2D3B",
      table.font.color = "#2C2926",
      heading.title.font.size = 18,
      heading.subtitle.font.size = 11,
      column_labels.font.weight = "bold",
      table.border.top.color = "#B08D57",
      table.border.bottom.color = "#B08D57",
      row.striping.background_color = "#EDE5D8",
      table.width = pct(100)
    ) %>%
    tab_style(
      style = cell_text(
        color = "#F6F1E8",
        weight = "bold"
      ),
      locations = cells_column_labels()
    )
}


# 1. Import and inspect dataset -----------------------------------------

met <- read_csv(
  "~/Downloads/MetObjects.txt",
  na = c("", "NA"),
  show_col_types = FALSE
) %>%
  clean_names()

dim(met)
names(met)
glimpse(met)


# 2. General collection overview ----------------------------------------

# Objects by department
met %>%
  count(department, sort = TRUE) %>%
  print(n = 20)

# Accession year distribution
met %>%
  count(accession_year, sort = TRUE) %>%
  print(n = 30)

# Missing accession years
met %>%
  summarise(
    total_objects = n(),
    missing_accession_year = sum(is.na(accession_year)),
    percentage_missing = mean(is.na(accession_year)) * 100
  )

# Objects with artist information
met %>%
  summarise(
    total_objects = n(),
    objects_with_artist = sum(!is.na(artist_display_name)),
    percentage_with_artist = mean(!is.na(artist_display_name)) * 100
  )


# 3. Create European Paintings subset -----------------------------------

european_paintings <- met %>%
  filter(department == "European Paintings") %>%
  mutate(
    accession_year_num = parse_number(as.character(accession_year)),
    decade = floor(accession_year_num / 10) * 10
  )

# Dataset dimensions
dim(european_paintings)

# Accession year range
european_paintings %>%
  summarise(
    earliest_year = min(accession_year_num, na.rm = TRUE),
    latest_year = max(accession_year_num, na.rm = TRUE),
    missing_years = sum(is.na(accession_year_num))
  )


# 4. Artist representation ----------------------------------------------

# Top 20 most represented artist names
european_paintings %>%
  filter(!is.na(artist_display_name)) %>%
  count(artist_display_name, sort = TRUE) %>%
  print(n = 20)


# 5. Acquisition volume by decade ---------------------------------------

acquisition_volume <- european_paintings %>%
  filter(!is.na(decade)) %>%
  count(decade, name = "paintings_acquired") %>%
  arrange(decade)

# Full decade table
acquisition_volume %>%
  print(n = 100)

# Verify total (should equal paintings with a non-missing accession year)
sum(acquisition_volume$paintings_acquired)


# 6. Investigate artist identifiers -------------------------------------

# Check how constituent IDs are stored
european_paintings %>%
  filter(str_detect(constituent_id, fixed("|"))) %>%
  select(constituent_id, artist_display_name) %>%
  distinct() %>%
  print(n = 20)

# Check IDs associated with multiple artist names
# constituent_id is not treated as a reliable unique artist key
european_paintings %>%
  filter(
    !is.na(constituent_id),
    !is.na(artist_display_name)
  ) %>%
  group_by(constituent_id) %>%
  summarise(
    names = paste(sort(unique(artist_display_name)), collapse = " | "),
    n_names = n_distinct(artist_display_name),
    .groups = "drop"
  ) %>%
  filter(n_names > 1) %>%
  print(n = 20)


# 7. External artist authority coverage ---------------------------------

european_paintings %>%
  summarise(
    total_objects = n(),
    with_ulan = sum(!is.na(artist_ulan_url) & artist_ulan_url != ""),
    with_wikidata = sum(!is.na(artist_wikidata_url) & artist_wikidata_url != ""),
    with_either = sum(
      (!is.na(artist_ulan_url) & artist_ulan_url != "") |
        (!is.na(artist_wikidata_url) & artist_wikidata_url != "")
    )
  )


# 8. Construct cleaned artist identity key ------------------------------

european_paintings <- european_paintings %>%
  mutate(
    artist_key = case_when(
      !is.na(artist_ulan_url) & artist_ulan_url != "" ~ artist_ulan_url,
      !is.na(artist_wikidata_url) & artist_wikidata_url != "" ~ artist_wikidata_url,
      !is.na(artist_display_name) & artist_display_name != "" ~ paste0("name:", artist_display_name),
      TRUE ~ "unknown"
    )
  )

# Number of distinct artist keys
european_paintings %>%
  filter(artist_key != "unknown") %>%
  summarise(
    distinct_artist_keys = n_distinct(artist_key),
    objects = n()
  )

# Inspect artist keys associated with multiple display names
european_paintings %>%
  filter(artist_key != "unknown") %>%
  group_by(artist_key) %>%
  summarise(
    names = paste(sort(unique(artist_display_name)), collapse = " | "),
    n_names = n_distinct(artist_display_name),
    objects = n(),
    .groups = "drop"
  ) %>%
  filter(n_names > 1) %>%
  arrange(desc(objects)) %>%
  print(n = 20)


# 9. Artist concentration — first pass (generic labels still included) ---

# Exclude missing and unassigned artist keys
artist_concentration_first_pass <- european_paintings %>%
  filter(
    artist_key != "unknown",
    artist_key != "name:(not assigned)"
  ) %>%
  count(artist_key, sort = TRUE)

# Total objects included in analysis
total_attributed_first_pass <- sum(artist_concentration_first_pass$n)

# Top 10 artist identities' share
top_10_share_first_pass <- artist_concentration_first_pass %>%
  summarise(
    share = sum(head(sort(n, decreasing = TRUE), 10)) /
      total_attributed_first_pass * 100
  )

# Herfindahl-Hirschman Index (HHI)
hhi_first_pass <- artist_concentration_first_pass %>%
  mutate(
    share = n / total_attributed_first_pass
  ) %>%
  summarise(
    HHI = sum(share^2) * 10000
  )

# Results
top_10_share_first_pass
hhi_first_pass

# Top 20 artist identities
artist_concentration_first_pass %>%
  arrange(desc(n), artist_key) %>%
  slice_head(n = 20) %>%
  print(n = 20)

# 10. Inspect artist names without authority identifiers ----------------

fallback_artist_names <- european_paintings %>%
  filter(str_starts(artist_key, "name:")) %>%
  mutate(
    artist_label = str_remove(artist_key, "^name:")
  ) %>%
  count(artist_label, sort = TRUE)

# Number of fallback labels
nrow(fallback_artist_names)

# Inspect the most frequent fallback labels
fallback_artist_names %>%
  print(n = 100)


# 11. Identify generic artist attributions ------------------------------

potential_generic_labels <- fallback_artist_names %>%
  filter(
    str_detect(
      artist_label,
      regex("\\bPainters?\\b", ignore_case = TRUE)
    )
  )

# Inspect potentially generic labels
potential_generic_labels %>%
  print(n = 100)

# Count potentially generic labels and objects
potential_generic_labels %>%
  summarise(
    number_of_labels = n(),
    number_of_objects = sum(n)
  )


# 12. Exclude generic artist attribution labels -------------------------

# Identify artist keys corresponding to generic labels
generic_artist_keys <- european_paintings %>%
  filter(str_starts(artist_key, "name:")) %>%
  mutate(artist_label = str_remove(artist_key, "^name:")) %>%
  filter(artist_label %in% potential_generic_labels$artist_label) %>%
  distinct(artist_key) %>%
  pull(artist_key)

# Create cleaned dataset for artist concentration analysis
paintings_clean <- european_paintings %>%
  filter(
    artist_key != "unknown",
    artist_key != "name:(not assigned)",
    !artist_key %in% generic_artist_keys
  )

# Dataset verification
paintings_clean %>%
  summarise(
    total_paintings = n(),
    unique_artists = n_distinct(artist_key),
    missing_artist_keys = sum(is.na(artist_key))
  )

# Count works per artist identity
artist_concentration_clean <- paintings_clean %>%
  count(artist_key, sort = TRUE)

# Calculate concentration metrics
concentration_metrics <- artist_concentration_clean %>%
  summarise(
    number_of_artists = n(),
    number_of_paintings = sum(n),
    top_10_share = sum(head(sort(n, decreasing = TRUE), 10)) / sum(n) * 100,
    hhi = sum((n / sum(n))^2) * 10000
  )

# Display results
concentration_metrics

# Top 20 artists by cleaned identity key
artist_concentration_clean %>%
  arrange(desc(n), artist_key) %>%
  slice_head(n = 20) %>%
  print(n = 20)


# 13. Create readable artist names --------------------------------------

artist_names <- paintings_clean %>%
  filter(
    !is.na(artist_display_name),
    artist_display_name != ""
  ) %>%
  count(artist_key, artist_display_name, sort = TRUE) %>%
  group_by(artist_key) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(artist_key, artist_name = artist_display_name)

# Join names to concentration results
artist_concentration_named <- artist_concentration_clean %>%
  left_join(artist_names, by = "artist_key") %>%
  select(artist_name, n, artist_key)

# Top 15 artists, with readable names
artist_concentration_named %>%
  arrange(desc(n)) %>%
  slice_head(n = 15) %>%
  select(artist_name, n) %>%
  print(n = 15)


# 14. Artist concentration by acquisition decade ------------------------

concentration_by_decade <- decade_concentration(paintings_clean, artist_key)

concentration_by_decade %>%
  mutate(
    top_10_share = round(top_10_share, 1),
    hhi = round(hhi, 1)
  ) %>%
  print(n = 100)


# 15. Inspect acquisition fields ----------------------------------------

names(european_paintings)

european_paintings %>%
  select(
    accession_year,
    accession_number,
    object_number,
    credit_line
  ) %>%
  head(20)

# Credit line categories
european_paintings %>%
  count(credit_line, sort = TRUE) %>%
  print(n = 30)

# Missing credit line information
european_paintings %>%
  summarise(
    total_objects = n(),
    missing_credit_line = sum(is.na(credit_line)),
    unique_credit_lines = n_distinct(credit_line)
  )


# 16. Classify acquisition mechanisms -----------------------------------

european_paintings <- european_paintings %>%
  mutate(
    acquisition_type = case_when(

      is.na(credit_line) | credit_line == "" ~ "Unknown",

      str_detect(
        credit_line,
        regex("purchase", ignore_case = TRUE)
      ) &
        str_detect(
          credit_line,
          regex("gift|bequest|estate|fund", ignore_case = TRUE)
        ) ~ "Purchase with gifts, bequests, or funds",

      str_detect(
        credit_line,
        regex("bequest|estate", ignore_case = TRUE)
      ) ~ "Bequest / Estate",

      str_detect(
        credit_line,
        regex("gift|donation|given|presented|collection", ignore_case = TRUE)
      ) ~ "Gift / Collection transfer",

      str_detect(
        credit_line,
        regex("purchase|purchased", ignore_case = TRUE)
      ) ~ "Purchase",

      str_detect(
        credit_line,
        regex("fund|endowment", ignore_case = TRUE)
      ) ~ "Fund / Endowment",

      TRUE ~ "Other / Unclassified"
    )
  )

# Summarize the classification
acquisition_summary <- european_paintings %>%
  count(acquisition_type, sort = TRUE) %>%
  mutate(
    percentage = round(n / sum(n) * 100, 1)
  )

acquisition_summary

# Validate: most common unclassified credit lines
european_paintings %>%
  filter(acquisition_type == "Other / Unclassified") %>%
  count(credit_line, sort = TRUE) %>%
  print(n = 30)

# Validate: purchases combined with gifts, bequests, or funds
european_paintings %>%
  filter(acquisition_type == "Purchase with gifts, bequests, or funds") %>%
  count(credit_line, sort = TRUE) %>%
  print(n = 30)


# 17. Collapse mechanisms into acquisition channels ---------------------

european_paintings <- european_paintings %>%
  mutate(
    acquisition_channel = factor(
      case_when(
        acquisition_type %in% c(
          "Gift / Collection transfer",
          "Bequest / Estate"
        ) ~ "Philanthropic transfers",

        acquisition_type %in% c(
          "Purchase",
          "Purchase with gifts, bequests, or funds"
        ) ~ "Purchase-related",

        acquisition_type == "Fund / Endowment" ~ "Fund / Endowment",

        TRUE ~ "Unknown / Unclassified"
      ),
      levels = names(channel_colors)
    )
  )

european_paintings %>%
  count(acquisition_channel) %>%
  mutate(percentage = round(n / sum(n) * 100, 1))


# 18. Acquisition mechanisms and channels by decade ---------------------

# 18.1 Mechanisms by decade
acquisition_by_decade <- european_paintings %>%
  filter(!is.na(decade)) %>%
  count(decade, acquisition_type) %>%
  group_by(decade) %>%
  mutate(
    decade_total = sum(n),
    percentage = round(n / decade_total * 100, 1)
  ) %>%
  ungroup() %>%
  arrange(decade, acquisition_type)

acquisition_by_decade %>%
  print(n = 200)

# 18.2 Channels by decade (every decade has all four channels; shares sum to 100)
channel_by_decade <- european_paintings %>%
  filter(!is.na(decade)) %>%
  count(decade, acquisition_channel) %>%
  complete(decade, acquisition_channel, fill = list(n = 0)) %>%
  group_by(decade) %>%
  mutate(
    decade_total = sum(n),
    percentage = n / decade_total * 100
  ) %>%
  ungroup()

# Verify that each decade totals exactly 100%
channel_by_decade %>%
  group_by(decade) %>%
  summarise(total_percentage = sum(percentage), .groups = "drop") %>%
  print(n = 100)

# 18.3 Cumulative counts and shares by channel
cumulative_channels <- channel_by_decade %>%
  arrange(acquisition_channel, decade) %>%
  group_by(acquisition_channel) %>%
  mutate(cumulative_n = cumsum(n)) %>%
  ungroup() %>%
  group_by(decade) %>%
  mutate(
    cumulative_total = sum(cumulative_n),
    cumulative_share = cumulative_n / cumulative_total * 100
  ) %>%
  ungroup() %>%
  arrange(decade, acquisition_channel)

cumulative_channels %>%
  print(n = 200)

# Cumulative philanthropic share among classified objects only
cumulative_philanthropic <- cumulative_channels %>%
  filter(acquisition_channel != "Unknown / Unclassified") %>%
  group_by(decade) %>%
  mutate(
    cumulative_classified = sum(cumulative_n),
    cumulative_share_classified = cumulative_n / cumulative_classified * 100
  ) %>%
  ungroup() %>%
  filter(acquisition_channel == "Philanthropic transfers") %>%
  select(decade, cumulative_n, cumulative_classified, cumulative_share_classified)

cumulative_philanthropic %>%
  mutate(cumulative_share_classified = round(cumulative_share_classified, 1)) %>%
  print(n = 100)

# 18.4 Philanthropic share among classified objects, by decade
philanthropic_panel <- channel_by_decade %>%
  filter(acquisition_channel != "Unknown / Unclassified") %>%
  group_by(decade) %>%
  summarise(
    n_classified = sum(n),
    n_philanthropic = sum(n[acquisition_channel == "Philanthropic transfers"]),
    philanthropic_share = n_philanthropic / n_classified * 100,
    .groups = "drop"
  )


# 19. DONOR CONCENTRATION -----------------------------------------------


# 19.1 Extract donor label from credit_line (heuristic, validate below)

donor_data <- european_paintings %>%
  mutate(
    credit_clean = str_squish(
      str_remove(credit_line, ",\\s*\\d{4}\\s*$")
    ),
    
    donor_raw = coalesce(
      # "Gift of X", "Gifts of X", "Bequest of X"
      str_match(
        credit_clean,
        regex(
          "(?:Gifts?|Bequest) of ([^,;(]+)",
          ignore_case = TRUE
        )
      )[, 2],
      
      # "..., X Gift" / "..., X Bequest"
      str_match(
        credit_clean,
        regex(
          "(?:^|,\\s*)([^,;]+?) (?:Gift|Bequest)\\b",
          ignore_case = TRUE
        )
      )[, 2],
      
      # "The X Collection"
      str_match(
        credit_clean,
        regex(
          "^(?:The )?([^,;]+?) Collection\\b",
          ignore_case = TRUE
        )
      )[, 2]
    ),
    
    donor_key = donor_raw %>%
      str_remove(
        regex("^Estate of ", ignore_case = TRUE)
      ) %>%
      str_squish() %>%
      str_to_lower() %>%
      na_if("")
  )


# 19.2 Standardize donor identities -------------------------------------

donor_aliases <- tribble(
  ~donor_key,                          ~donor_clean,
  
  # Charles and Jayne Wrightsman
  "mrs. charles wrightsman",           "charles and jayne wrightsman",
  "mr. and mrs. charles wrightsman",   "charles and jayne wrightsman",
  
  # Walter H. and Leonore Annenberg
  "walter h. annenberg",               "walter h. and leonore annenberg"
)

donor_data <- donor_data %>%
  left_join(donor_aliases, by = "donor_key") %>%
  mutate(
    donor_key = coalesce(donor_clean, donor_key),
    
    # Standardize anonymous donor labels
    donor_key = if_else(
      str_detect(donor_key, regex("^anonymous\\b", ignore_case = TRUE)),
      "anonymous",
      donor_key
    ),
    
    # Remove false-positive parsing
    donor_key = na_if(donor_key, "the")
  ) %>%
  select(-donor_clean)


# Inspect the top 40 donors, including anonymous

donor_counts <- donor_data %>%
  filter(!is.na(donor_key)) %>%
  count(donor_key, sort = TRUE)

donor_counts %>%
  slice_head(n = 40) %>%
  print(n = 40, width = Inf)


# Inspect credit lines incorrectly parsed as "the"

donor_data %>%
  filter(donor_raw == "the") %>%
  distinct(credit_line) %>%
  print(n = 20, width = Inf)


# Inspect anonymous donor credit lines

donor_data %>%
  filter(donor_key == "anonymous") %>%
  distinct(credit_line) %>%
  print(n = 20, width = Inf)


# 19.3 Validation: donor identification coverage ------------------------

# How much of the philanthropic channel has an identifiable donor?
# The denominator includes philanthropic records with missing credit lines.
# Anonymous donor labels are not treated as identifiable donors.

donor_data %>%
  filter(acquisition_channel == "Philanthropic transfers") %>%
  summarise(
    philanthropic_objects = n(),
    with_identifiable_donor = sum(
      !is.na(donor_key) & donor_key != "anonymous"
    ),
    coverage_pct = mean(
      !is.na(donor_key) & donor_key != "anonymous"
    ) * 100
  )


# Inspect parsed donors against their original credit lines

donor_data %>%
  filter(!is.na(donor_key)) %>%
  distinct(credit_line, donor_key) %>%
  slice_sample(n = min(40, n())) %>%
  print(n = 40, width = Inf)


# Inspect philanthropic credit lines where no identifiable donor was parsed
# This includes both missing donor keys and anonymous donor labels.

donor_data %>%
  filter(
    acquisition_channel == "Philanthropic transfers",
    is.na(donor_key) | donor_key == "anonymous"
  ) %>%
  count(credit_line, sort = TRUE) %>%
  print(n = 30, width = Inf)

# 19.4 Donor concentration overall --------------------------------------

# Identifiable donors only: anonymous is excluded from concentration metrics

donor_counts_identifiable <- donor_data %>%
  filter(
    acquisition_channel == "Philanthropic transfers",
    !is.na(donor_key),
    donor_key != "anonymous"
  ) %>%
  count(donor_key, sort = TRUE)

donor_overall <- donor_counts_identifiable %>%
  summarise(
    n_donors = n(),
    n_paintings = sum(n),
    top_10_share = sum(head(n, 10)) / sum(n) * 100,
    hhi = sum((n / sum(n))^2) * 10000
  )

donor_overall


# Top 15 identifiable donors

donor_counts_identifiable %>%
  slice_head(n = 15) %>%
  print(n = 15, width = Inf)


# 19.5 Sensitivity analysis: anonymous included as a category ------------

donor_overall_with_anonymous <- donor_data %>%
  filter(
    acquisition_channel == "Philanthropic transfers",
    !is.na(donor_key)
  ) %>%
  count(donor_key, sort = TRUE) %>%
  summarise(
    n_donors = n(),
    n_paintings = sum(n),
    top_10_share = sum(head(n, 10)) / sum(n) * 100,
    hhi = sum((n / sum(n))^2) * 10000
  )

donor_overall_with_anonymous


# 19.6 Donor concentration by accession decade --------------------------

# Philanthropic transfers only; exclude anonymous donors

donor_by_decade <- decade_concentration(
  donor_data %>%
    filter(
      acquisition_channel == "Philanthropic transfers",
      !is.na(donor_key),
      donor_key != "anonymous"
    ),
  donor_key
)

donor_by_decade %>%
  mutate(
    top_10_share = round(top_10_share, 1),
    hhi = round(hhi, 1)
  ) %>%
  print(n = 100, width = Inf)


# 20. Formal trend tests ------------------------------------------------

# OLS with HC3 errors, log-volume control and Kendall tau
trend_results <- bind_rows(
  trend_row(
    concentration_by_decade, "top_10_share",
    "Top-10 artist share (%)"
  ),
  trend_row(
    concentration_by_decade, "hhi",
    "Artist HHI"
  ),
  trend_row(
    donor_by_decade, "top_10_share",
    "Top-10 donor share (%)"
  ),
  trend_row(
    philanthropic_panel, "philanthropic_share",
    "Philanthropic share (%)",
    volume = "n_classified"
  )
)

trend_results

# Binomial model for philanthropic share (log-odds per decade)
philanthropic_fit_data <- philanthropic_panel %>%
  filter(decade < 2020, n_classified >= min_decade_n)

philanthropic_glm <- glm(
  cbind(n_philanthropic, n_classified - n_philanthropic) ~
    decade + log(n_classified),
  family = quasibinomial,
  data = philanthropic_fit_data
)

summary(philanthropic_glm)

# Odds multiplier per decade
exp(coef(philanthropic_glm)[["decade"]] * 10)

# Decades used in the trend tests (for chart captions)
artist_trend_data <- concentration_by_decade %>%
  filter(decade < 2020, n_paintings >= min_decade_n)


# 21. Robustness checks -------------------------------------------------

# 21.1 Qualified attributions to exclude in one variant
qualified_attribution_regex <- paste(
  "Follower of", "Workshop of", "Circle of", "School of", "Studio of",
  "Style of", "Manner of", "Copy after", "Imitator of", "Attributed to",
  "Anonymous",
  sep = "|"
)

paintings_attribution_text <- paintings_clean %>%
  mutate(
    attribution_text = str_c(
      coalesce(artist_prefix, ""),
      " ",
      coalesce(artist_display_name, "")
    )
  )

# 21.2 Sample variants
robustness_samples <- list(
  "Baseline (ULAN / Wikidata / name key; 'Painter' labels removed)" =
    list(data = paintings_clean, min_n = min_decade_n),

  "Excluding qualified attributions (Follower of, Workshop of, ...)" =
    list(
      data = paintings_attribution_text %>%
        filter(!str_detect(
          attribution_text,
          regex(qualified_attribution_regex, ignore_case = TRUE)
        )),
      min_n = min_decade_n
    ),

  "Artists with ULAN / Wikidata identifiers" =
    list(
      data = european_paintings %>%
        filter(artist_key != "unknown", !str_starts(artist_key, "name:")),
      min_n = min_decade_n
    ),

  "Name-only artist key" =
    list(
      data = paintings_clean %>%
        mutate(artist_key = na_if(artist_display_name, "")),
      min_n = min_decade_n
    ),

  "Keeping generic 'Painter' labels" =
    list(
      data = european_paintings %>%
        filter(
          artist_key != "unknown",
          artist_key != "name:(not assigned)"
        ),
      min_n = min_decade_n
    ),

  "Accessions from 1900 onward" =
    list(
      data = paintings_clean %>% filter(accession_year_num >= 1900),
      min_n = min_decade_n
    ),

  "Stricter volume threshold (>= 50 paintings per decade)" =
    list(data = paintings_clean, min_n = 50)
)

# 21.3 Overall metrics and trend test for each variant
robustness_table <- imap_dfr(robustness_samples, function(spec, label) {

  overall <- overall_concentration(spec$data)

  trend <- trend_row(
    decade_concentration(spec$data, artist_key),
    "top_10_share",
    label,
    min_n = spec$min_n
  )

  tibble(
    Specification = label,
    Paintings = overall$n_paintings,
    Artists = overall$n_artists,
    `Top-10 share (%)` = overall$top_10_share,
    HHI = overall$hhi,
    Decades = trend$Decades,
    `Slope / 10 years` = trend$`Slope / 10 years (volume control)`,
    `p (HC3)` = trend$`p (volume control)`,
    `Kendall p` = trend$`Kendall p`
  )
})

robustness_table


# 22. Data frames used by charts and graphs -----------------------------

top_15_artists <- artist_concentration_named %>%
  arrange(desc(n)) %>%
  slice_head(n = 15)

top_15_donors <- donor_counts_identifiable %>%
  slice_head(n = 15) %>%
  mutate(donor_label = str_to_title(donor_key))


# 23. TABLES ------------------------------------------------------------

# Table 1 — Dataset overview
table_1 <- tibble(
  Metric = c(
    "Museum",
    "Department",
    "Total paintings",
    "Accession year range",
    "Number of decades",
    "Unique artist identities",
    "Paintings retained in cleaned artist analysis",
    "Cleaned artist analysis coverage"
  ),
  Value = c(
    "The Metropolitan Museum of Art",
    "European Paintings",
    nrow(european_paintings),
    paste0(
      min(european_paintings$accession_year_num, na.rm = TRUE),
      "–",
      max(european_paintings$accession_year_num, na.rm = TRUE)
    ),
    n_distinct(european_paintings$decade, na.rm = TRUE),
    n_distinct(paintings_clean$artist_key),
    nrow(paintings_clean),
    paste0(
      round(nrow(paintings_clean) / nrow(european_paintings) * 100, 1),
      "%"
    )
  )
) %>%
  gt() %>%
  museum_table_style(
    title = "Dataset Overview",
    subtitle = "The Metropolitan Museum of Art — European Paintings"
  )

table_1

# Table 2 — Top 15 artists
table_2 <- top_15_artists %>%
  mutate(
    Rank = row_number(),
    Paintings = n,
    Share_of_identified_collection = round(
      n / nrow(paintings_clean) * 100, 2
    )
  ) %>%
  select(
    Rank,
    Artist = artist_name,
    Paintings,
    Share_of_identified_collection
  ) %>%
  gt() %>%
  cols_label(
    Rank = "Rank",
    Artist = "Artist",
    Paintings = "Number of Paintings",
    Share_of_identified_collection = "Collection Share (%)"
  ) %>%
  fmt_number(
    columns = Share_of_identified_collection,
    decimals = 2
  ) %>%
  museum_table_style(
    title = "Top 15 Artists in the Collection",
    subtitle = "The Metropolitan Museum of Art — European Paintings"
  )

table_2

# Table 3 — Acquisition by decade
table_3 <- acquisition_volume %>%
  rename(Decade = decade, `Paintings Acquired` = paintings_acquired) %>%
  mutate(
    `Collection Share (%)` =
      round(`Paintings Acquired` / sum(`Paintings Acquired`) * 100, 2),
    `Cumulative Share (%)` =
      round(cumsum(`Collection Share (%)`), 2),
    Decade = paste0(Decade, "s")
  ) %>%
  gt() %>%
  fmt_integer(columns = `Paintings Acquired`) %>%
  fmt_number(
    columns = c(`Collection Share (%)`, `Cumulative Share (%)`),
    decimals = 2
  ) %>%
  museum_table_style(
    title = "Acquisition by Decade",
    subtitle = "The Metropolitan Museum of Art — European Paintings"
  )

table_3

# Table 4 — Acquisition channels
table_4 <- channel_by_decade %>%
  group_by(acquisition_channel) %>%
  summarise(
    Paintings = sum(n),
    .groups = "drop"
  ) %>%
  mutate(
    `Collection Share (%)` = round(
      Paintings / sum(Paintings) * 100,
      2
    )
  ) %>%
  arrange(desc(Paintings)) %>%
  rename(`Acquisition Channel` = acquisition_channel) %>%
  gt() %>%
  fmt_integer(columns = Paintings) %>%
  fmt_number(columns = `Collection Share (%)`, decimals = 2) %>%
  museum_table_style(
    title = "Acquisition Channels",
    subtitle = "The Metropolitan Museum of Art — European Paintings"
  )

table_4

# Table 5 — Artist concentration by decade
table_5 <- concentration_by_decade %>%
  transmute(
    Decade = paste0(decade, "s"),
    `Paintings in Cleaned Artist Sample` = n_paintings,
    `Top 10 Artists' Paintings` = top_10_n,
    `Top 10 Artists' Share (%)` = round(top_10_share, 2)
  ) %>%
  gt() %>%
  fmt_integer(
    columns = c(
      `Paintings in Cleaned Artist Sample`,
      `Top 10 Artists' Paintings`
    )
  ) %>%
  fmt_number(
    columns = `Top 10 Artists' Share (%)`,
    decimals = 2
  ) %>%
  museum_table_style(
    title = "Artist Concentration by Decade",
    subtitle = "Share of the cleaned artist sample attributed to the top 10 artist identities"
  )

table_5

# Table 6 — Trend tests
table_6 <- trend_results %>%
  gt() %>%
  fmt_integer(columns = Decades) %>%
  fmt_number(
    columns = c(
      `Slope / 10 years (no control)`,
      `Slope / 10 years (volume control)`,
      `HC3 SE (10 years)`,
      `Kendall tau`
    ),
    decimals = 2
  ) %>%
  fmt_number(
    columns = c(`p (volume control)`, `Kendall p`),
    decimals = 3
  ) %>%
  museum_table_style(
    title = "Trend Tests by Accession Decade",
    subtitle = "Outcome ~ decade (+ log decade volume); HC3 robust errors; 2020s and low-volume decades excluded"
  )

table_6

# Table 7 — Robustness of the concentration trend
table_7 <- robustness_table %>%
  gt() %>%
  fmt_integer(columns = c(Paintings, Artists, Decades)) %>%
  fmt_number(
    columns = c(`Top-10 share (%)`, HHI, `Slope / 10 years`),
    decimals = 2
  ) %>%
  fmt_number(
    columns = c(`p (HC3)`, `Kendall p`),
    decimals = 3
  ) %>%
  museum_table_style(
    title = "Robustness of the Artist Concentration Trend",
    subtitle = "Top-10 artist share ~ decade + log(volume), across sample and identity-key choices"
  )

table_7


# ============================================================
# 24. CHARTS
# Categorical comparisons and compositions (bars, stacked columns)
# ============================================================

# Chart 1 — Acquisition volume by decade
chart_1 <- ggplot(
  acquisition_volume,
  aes(x = factor(decade), y = paintings_acquired)
) +
  geom_col(fill = museum_palette["burgundy"], width = 0.72) +
  geom_text(
    aes(label = paintings_acquired),
    vjust = -0.4,
    color = museum_palette["charcoal"],
    size = 3.5
  ) +
  labs(
    title = "Acquisition Volume by Decade",
    subtitle = "Metropolitan Museum of Art — European Paintings",
    x = "Accession decade",
    y = "Number of paintings",
    caption = "Source: The Met Open Access Collection. 2020s are incomplete."
  ) +
  museum_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

chart_1

# Chart 2 — Most represented artists
chart_2 <- ggplot(
  top_15_artists,
  aes(x = reorder(artist_name, n), y = n)
) +
  geom_col(fill = museum_palette["slate"], width = 0.72) +
  coord_flip() +
  geom_text(
    aes(label = n),
    hjust = -0.3,
    color = museum_palette["charcoal"],
    size = 3.5
  ) +
  labs(
    title = "Most Represented Artists",
    subtitle = "Top 15 artists in the cleaned European Paintings sample",
    x = "Artist",
    y = "Number of paintings",
    caption = "Artist identities cleaned using ULAN, Wikidata, and name-based fallback."
  ) +
  museum_theme +
  expand_limits(y = max(top_15_artists$n) * 1.15)

chart_2

# Chart 3 — Most represented donors
chart_3 <- ggplot(
  top_15_donors,
  aes(x = reorder(donor_label, n), y = n)
) +
  geom_col(fill = museum_palette["gold"], width = 0.72) +
  coord_flip() +
  geom_text(
    aes(label = n),
    hjust = -0.3,
    color = museum_palette["charcoal"],
    size = 3.5
  ) +
  labs(
    title = "Most Represented Philanthropic Donors",
    subtitle = "Top 15 identifiable donors among philanthropic transfers",
    x = "Donor",
    y = "Number of paintings",
    caption = "Donor parsed from credit-line text (heuristic)."
  ) +
  museum_theme +
  expand_limits(y = max(top_15_donors$n) * 1.15)

chart_3

# Chart 4 — Acquisition mechanisms by decade (stacked share)
chart_4 <- ggplot(
  acquisition_by_decade,
  aes(
    x = factor(decade),
    y = percentage,
    fill = acquisition_type
  )
) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = c(
      "Gift / Collection transfer" = "#7B2D3B",
      "Bequest / Estate" = "#B08D57",
      "Fund / Endowment" = "#899681",
      "Purchase" = "#647785",
      "Purchase with gifts, bequests, or funds" = "#A67C52",
      "Other / Unclassified" = "#C4B8A8",
      "Unknown" = "#DED7CC"
    )
  ) +
  labs(
    title = "Acquisition Mechanisms in the Met's European Paintings Collection",
    subtitle = "Share of credit-line categories within each acquisition decade",
    x = "Acquisition decade",
    y = "Share of acquisitions (%)",
    fill = "Credit-line category",
    caption = "Source: The Met Open Access Collection. Credit-line text classification. 2020s are incomplete."
  ) +
  museum_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

chart_4

# Chart 5 — Acquisition channels by decade (stacked share)
chart_5 <- ggplot(
  channel_by_decade,
  aes(
    x = factor(decade),
    y = percentage,
    fill = acquisition_channel
  )
) +
  geom_col(position = "stack", width = 0.78) +
  scale_fill_manual(values = channel_colors) +
  scale_y_continuous(
    breaks = seq(0, 100, 25),
    labels = function(x) paste0(x, "%"),
    expand = c(0, 0)
  ) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = "Acquisition Channels by Decade",
    subtitle = "Metropolitan Museum of Art — European Paintings",
    x = "Accession decade",
    y = "Share of acquisitions",
    fill = "Acquisition channel",
    caption = "Source: The Met Open Access Collection. Credit-line text classification. 2020s are incomplete."
  ) +
  museum_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

chart_5

# Chart 6 — Cumulative paintings acquired by channel (stacked counts)
chart_6 <- ggplot(
  cumulative_channels,
  aes(
    x = factor(decade),
    y = cumulative_n,
    fill = acquisition_channel
  )
) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = channel_colors) +
  labs(
    title = "Cumulative Paintings Acquired by Channel",
    subtitle = "Running total of European Paintings accessioned, by credit-line channel",
    x = "Accession decade",
    y = "Cumulative number of paintings",
    fill = "Acquisition channel",
    caption = "Source: The Met Open Access Collection. Credit-line text classification. 2020s are incomplete."
  ) +
  museum_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

chart_6


# ============================================================
# 25. GRAPHS
# Change over time (lines, scatter with fitted trend)
# ============================================================

# Graph 1 — Top-10 artist share by decade
graph_1 <- ggplot(
  concentration_by_decade,
  aes(x = decade, y = top_10_share)
) +
  geom_line(color = museum_palette["burgundy"], linewidth = 1) +
  geom_point(color = museum_palette["gold"], size = 3) +
  geom_text(
    aes(label = round(top_10_share, 1)),
    vjust = -0.8,
    color = museum_palette["charcoal"],
    size = 3
  ) +
  scale_x_continuous(breaks = concentration_by_decade$decade) +
  labs(
    title = "Artist Concentration by Accession Decade",
    subtitle = "Share attributed to the 10 most represented artists within each decade",
    x = "Acquisition decade",
    y = "Top-10 artist share (%)",
    caption = "Calculated from the cleaned artist sample. 2020s are incomplete."
  ) +
  museum_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

graph_1

# Graph 2 — Artist HHI by decade
graph_2 <- ggplot(
  concentration_by_decade,
  aes(x = decade, y = hhi)
) +
  geom_line(color = museum_palette["slate"], linewidth = 1) +
  geom_point(color = museum_palette["gold"], size = 3) +
  scale_x_continuous(breaks = concentration_by_decade$decade) +
  labs(
    title = "Artist HHI by Acquisition Decade",
    subtitle = "Herfindahl-Hirschman Index of artist identities per decade",
    x = "Acquisition decade",
    y = "HHI",
    caption = "Calculated from the cleaned artist sample. 2020s are incomplete."
  ) +
  museum_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

graph_2

# Graph 3 — Top-10 donor share by decade
graph_3 <- ggplot(
  donor_by_decade,
  aes(x = decade, y = top_10_share)
) +
  geom_line(color = museum_palette["burgundy"], linewidth = 1) +
  geom_point(color = museum_palette["gold"], size = 3) +
  geom_text(
    aes(label = round(top_10_share, 1)),
    vjust = -0.8,
    color = museum_palette["charcoal"],
    size = 3
  ) +
  scale_x_continuous(breaks = donor_by_decade$decade) +
  labs(
    title = "Donor Concentration by Accession Decade",
    subtitle = "Top-10 donor share among identifiable philanthropic transfers by accession decade",
    x = "Accession decade",
    y = "Top-10 donor share (%)",
    caption = "Donor parsed from credit-line text (heuristic). 2020s are incomplete."
  ) +
  museum_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

graph_3

# Graph 4 — Cumulative share of acquisitions by channel
graph_4 <- ggplot(
  cumulative_channels,
  aes(
    x = decade,
    y = cumulative_share,
    color = acquisition_channel
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_color_manual(values = channel_colors) +
  scale_x_continuous(breaks = unique(cumulative_channels$decade)) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(
    title = "Cumulative Share of Acquisitions by Channel",
    subtitle = "Share of all European Paintings accessioned up to the end of each decade",
    x = "Accession decade",
    y = "Cumulative share",
    color = "Acquisition channel",
    caption = "Source: The Met Open Access Collection. Credit-line text classification. 2020s are incomplete."
  ) +
  museum_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )

graph_4

# Graph 5 — Top-10 artist share with fitted trend
graph_5 <- ggplot(
  artist_trend_data,
  aes(x = decade, y = top_10_share)
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    color = museum_palette["burgundy"],
    fill = museum_palette["gold"],
    alpha = 0.25
  ) +
  geom_point(
    aes(size = n_paintings),
    color = museum_palette["slate"],
    alpha = 0.85
  ) +
  scale_x_continuous(breaks = seq(1870, 2010, 10)) +
  labs(
    title = "Is Artist Concentration Rising?",
    subtitle = "Top-10 artist share by decade with OLS trend; point size = paintings in the decade",
    x = "Accession decade",
    y = "Top-10 artist share (%)",
    size = "Paintings",
    caption = "Decades below the minimum volume and the 2020s are excluded."
  ) +
  museum_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

graph_5

# Graph 6 — Philanthropic share with fitted trend
graph_6 <- ggplot(
  philanthropic_fit_data,
  aes(x = decade, y = philanthropic_share)
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    color = museum_palette["burgundy"],
    fill = museum_palette["gold"],
    alpha = 0.25
  ) +
  geom_point(
    aes(size = n_classified),
    color = museum_palette["slate"],
    alpha = 0.85
  ) +
  scale_x_continuous(breaks = seq(1870, 2010, 10)) +
  labs(
    title = "Is Philanthropy's Share Rising?",
    subtitle = "Philanthropic share of classified acquisitions by decade with OLS trend",
    x = "Accession decade",
    y = "Philanthropic share (%)",
    size = "Classified paintings",
    caption = "Decades below the minimum volume and the 2020s are excluded."
  ) +
  museum_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

graph_6


# ============================================================
# 20. Export all charts and graphs
# ============================================================

library(ggplot2)

# Output folder
export_folder <- "~/Downloads/Met_Charts"

dir.create(
  export_folder,
  recursive = TRUE,
  showWarnings = FALSE
)

# Identify all ggplot objects in the global environment
all_objects <- mget(
  ls(envir = .GlobalEnv),
  envir = .GlobalEnv
)

plots <- all_objects[
  vapply(all_objects, inherits, logical(1), "ggplot")
]

# Export settings
export_width  <- 10
export_height <- 7
export_dpi    <- 300

# Export every chart
for (plot_name in names(plots)) {
  
  # Clean filename
  clean_name <- gsub(
    "[^A-Za-z0-9_-]",
    "_",
    plot_name
  )
  
  output_file <- file.path(
    export_folder,
    paste0(clean_name, ".png")
  )
  
  ggsave(
    filename = output_file,
    plot = plots[[plot_name]],
    width = export_width,
    height = export_height,
    units = "in",
    dpi = export_dpi,
    bg = museum_palette["ivory"],
    limitsize = FALSE
  )
  
  message("Exported: ", clean_name)
}

# Summary
message(
  "\nSuccessfully exported ",
  length(plots),
  " charts to: ",
  normalizePath(export_folder)
)



