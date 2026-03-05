#########################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
})

## ===Set your work directory===
setwd("")

# ===Simplify cyto-tRNA gene name===
simplify_chromosome <- function(chr_vec) {
  out <- chr_vec
  idx_cyto <- grepl("Saccharomyces_cerevisiae", out)
  out[idx_cyto] <- sub(".*(tRNA-[^_]+).*", "\\1", out[idx_cyto])
  out
}

# ===replace with your STD cruve===
convert_to_psi <- function(t2c_pct, sample) {
  if (sample %in% c("BA1","NC1")) {
    return(t2c_pct / 0.651)
  } else if (sample %in% c("BA2","NC2")) {
    return(t2c_pct / 0.628)
  } else if (sample %in% c("BA3","NC3")) {
    return(t2c_pct / 0.588)
  } else {
    return(t2c_pct)
  }
}

read_data <- function(filename, sample_label) {
  df <- read_csv(
    filename,
    col_types = cols(
      .default = col_guess(),
      tRNA_pos = col_character(),
      chromosome = col_character()
    ),
    show_col_types = FALSE
  )

  # NOTE: this script assumes the input CSV has these columns:
  # chromosome, tRNA_pos, A, T, C, G (and optional: total)
  # If any required column is missing, R will error later when it is referenced.

  if (!"total" %in% names(df)) {
    df <- df %>% mutate(total = A + T + C + G)
  }

  df %>%
    filter(!grepl("^Spike_in", chromosome)) %>%
    filter(total >= 100) %>%
    mutate(
      T2C   = C,
      Tref  = T,
      T2A   = A,
      T2G   = G,
      T2R   = T2A + T2G,
      denom_CT = T2C + Tref,
      T2C_rate = ifelse(denom_CT > 0, 100 * T2C / denom_CT, NA_real_),  # C/(C+T)*100
      T2R_rate = ifelse(total > 0,   100 * T2R / total,     NA_real_),
      sample   = sample_label
    ) %>%
    select(sample, chromosome, tRNA_pos, total, A, T, C, G,
           T2C, Tref, T2R, denom_CT, T2C_rate, T2R_rate)
}

# ===Set sample===
BA1 <- read_data("Demo_Y-BA1.csv", "BA1")
BA2 <- read_data("Demo_Y-BA2.csv", "BA2")
BA3 <- read_data("Demo_Y-BA3.csv", "BA3")
NC1 <- read_data("Demo_Y-NC1.csv", "NC1")
NC2 <- read_data("Demo_Y-NC2.csv", "NC2")
NC3 <- read_data("Demo_Y-NC3.csv", "NC3")

# ===BACS group filter===
b1 <- BA1 %>% select(chromosome, tRNA_pos, BA1_T2C_rate = T2C_rate)
b2 <- BA2 %>% select(chromosome, tRNA_pos, BA2_T2C_rate = T2C_rate)
b3 <- BA3 %>% select(chromosome, tRNA_pos, BA3_T2C_rate = T2C_rate)

candidate_sites <- b1 %>%
  inner_join(b2, by = c("chromosome","tRNA_pos")) %>%
  inner_join(b3, by = c("chromosome","tRNA_pos")) %>%
  filter(BA1_T2C_rate >= 10,
         BA2_T2C_rate >= 10,
         BA3_T2C_rate >= 10) %>%
  select(chromosome, tRNA_pos) %>%
  distinct()

# ===Untreated group filter===
NC_all <- bind_rows(NC1, NC2, NC3)

nc_perrep <- NC_all %>%
  mutate(
    pass_T2C = (!is.na(T2C_rate) & T2C_rate <= 4) | (T2C <= 2),
    pass_T2R = (!is.na(T2R_rate) & T2R_rate <= 10)
  ) %>%
  group_by(chromosome, tRNA_pos) %>%
  summarise(
    n_nc = n(),
    all_T2C = all(pass_T2C),
    all_T2R = all(pass_T2R),
    pass_bg_all = all_T2C & all_T2R,
    NC_T2C_rates = paste(round(T2C_rate, 3), collapse = ","),
    NC_T2R_rates = paste(round(T2R_rate, 3), collapse = ","),
    .groups = "drop"
  ) %>%
  filter(n_nc >= 3)

candidate_sites <- candidate_sites %>%
  inner_join(nc_perrep %>% filter(pass_bg_all) %>% select(chromosome, tRNA_pos),
             by = c("chromosome","tRNA_pos"))

n1 <- NC1 %>% select(chromosome, tRNA_pos, NC1_T2C_rate = T2C_rate)
n2 <- NC2 %>% select(chromosome, tRNA_pos, NC2_T2C_rate = T2C_rate)
n3 <- NC3 %>% select(chromosome, tRNA_pos, NC3_T2C_rate = T2C_rate)

rates <- candidate_sites %>%
  left_join(b1, by = c("chromosome","tRNA_pos")) %>%
  left_join(b2, by = c("chromosome","tRNA_pos")) %>%
  left_join(b3, by = c("chromosome","tRNA_pos")) %>%
  left_join(n1, by = c("chromosome","tRNA_pos")) %>%
  left_join(n2, by = c("chromosome","tRNA_pos")) %>%
  left_join(n3, by = c("chromosome","tRNA_pos"))

psi_tbl <- rates %>%
  rowwise() %>%
  mutate(
    BA1_psi = round(convert_to_psi(BA1_T2C_rate, "BA1"), 2),
    BA2_psi = round(convert_to_psi(BA2_T2C_rate, "BA2"), 2),
    BA3_psi = round(convert_to_psi(BA3_T2C_rate, "BA3"), 2),
    NC1_psi = round(convert_to_psi(NC1_T2C_rate, "NC1"), 2),
    NC2_psi = round(convert_to_psi(NC2_T2C_rate, "NC2"), 2),
    NC3_psi = round(convert_to_psi(NC3_T2C_rate, "NC3"), 2),

    exp_mean_psi  = mean(c(
      convert_to_psi(BA1_T2C_rate, "BA1"),
      convert_to_psi(BA2_T2C_rate, "BA2"),
      convert_to_psi(BA3_T2C_rate, "BA3")), na.rm = TRUE),
    exp_sd_psi    = sd(c(
      convert_to_psi(BA1_T2C_rate, "BA1"),
      convert_to_psi(BA2_T2C_rate, "BA2"),
      convert_to_psi(BA3_T2C_rate, "BA3")), na.rm = TRUE),
    ctrl_mean_psi = mean(c(
      convert_to_psi(NC1_T2C_rate, "NC1"),
      convert_to_psi(NC2_T2C_rate, "NC2"),
      convert_to_psi(NC3_T2C_rate, "NC3")), na.rm = TRUE),
    ctrl_sd_psi   = sd(c(
      convert_to_psi(NC1_T2C_rate, "NC1"),
      convert_to_psi(NC2_T2C_rate, "NC2"),
      convert_to_psi(NC3_T2C_rate, "NC3")), na.rm = TRUE),

    p_value = tryCatch(
      t.test(
        c(convert_to_psi(BA1_T2C_rate, "BA1"),
          convert_to_psi(BA2_T2C_rate, "BA2"),
          convert_to_psi(BA3_T2C_rate, "BA3")),
        c(convert_to_psi(NC1_T2C_rate, "NC1"),
          convert_to_psi(NC2_T2C_rate, "NC2"),
          convert_to_psi(NC3_T2C_rate, "NC3"))
      )$p.value,
      error = function(e) NA_real_
    )
  ) %>%
  ungroup() %>%
  mutate(q_BH = p.adjust(p_value, method = "BH")) %>%
  filter(!is.na(q_BH) & q_BH < 0.05)

# ===Output===
final_table <- psi_tbl %>%
  rowwise() %>%
  mutate(
    gene_name = simplify_chromosome(chromosome),
    pos_nt    = tRNA_pos,
    psi_base  = "Ψ",

    exp_mean_psi_cap  = round(pmin(exp_mean_psi,  100), 2),
    ctrl_mean_psi_cap = round(pmin(ctrl_mean_psi, 100), 2),

    BA1_psi = round(pmin(BA1_psi, 100), 2),
    BA2_psi = round(pmin(BA2_psi, 100), 2),
    BA3_psi = round(pmin(BA3_psi, 100), 2),
    NC1_psi = round(pmin(NC1_psi, 100), 2),
    NC2_psi = round(pmin(NC2_psi, 100), 2),
    NC3_psi = round(pmin(NC3_psi, 100), 2),

    qval_str = ifelse(is.na(q_BH), "NA",
                      ifelse(q_BH < 0.001, sprintf("%.2e", q_BH),
                             sprintf("%.3f", q_BH)))
  ) %>%
  ungroup() %>%
  select(
    `tRNA (Gene)` = gene_name,
    `Position (nt)` = pos_nt,
    `Ψ Base` = psi_base,

    `Exp. Ψ Ratio (%) (BACS avg)` = exp_mean_psi_cap,
    `Ctrl Ψ Ratio (%) (Untreated avg)` = ctrl_mean_psi_cap,

    `Adjusted P value` = qval_str,

    `BACS Rep1 Ψ Ratio (%)` = BA1_psi,
    `BACS Rep2 Ψ Ratio (%)` = BA2_psi,
    `BACS Rep3 Ψ Ratio (%)` = BA3_psi,
    `untreated Rep1 Ψ Ratio (%)` = NC1_psi,
    `untreated Rep2 Ψ Ratio (%)` = NC2_psi,
    `untreated Rep3 Ψ Ratio (%)` = NC3_psi
  )

write.csv(final_table, "psi_table_BACS_demo.csv", row.names = FALSE)
print(final_table)

