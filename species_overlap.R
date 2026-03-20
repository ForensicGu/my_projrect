
rm(list = ls())
set.seed(123)

library(tidyverse)

# -------- 路径 --------
input_file <- "filename"   
output_dir <- "filename"              

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


# -------- 1. 读入数据 --------
df <- read.delim(
  input_file,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>% select(-Tax_detail)

# -------- 2. 长表 --------
long_df <- df %>%
  pivot_longer(
    cols = -Taxonomy,
    names_to = "sample",
    values_to = "value"
  ) %>%
  mutate(
    value   = as.numeric(value),
    group   = stringr::str_extract(sample, "^[A-Z]+"),
    day_raw = as.numeric(stringr::str_extract(sample, "[0-9]{2}")),
    day     = day_raw - 14
  ) %>%
  filter(!is.na(value))

# -------- 3. 全局 0.005% 丰度过滤 --------
species_keep <- long_df %>%
  group_by(Taxonomy) %>%
  summarise(mean_abundance = mean(value), .groups = "drop") %>%
  filter(mean_abundance >= 0.00005) %>%
  pull(Taxonomy)

long_df_filt <- long_df %>%
  filter(Taxonomy %in% species_keep)

cat("保留 species 数量：", length(species_keep), "\n")

# -------- 4. 按实验需求组对 --------
group_pairs <- list(
  c("S", "P"),
  c("S", "B"),
  c("S", "H"),
  c("G", "P"),
  c("G", "B"),
  c("G", "H"),
  c("P", "C"),
  c("B", "C"),
  c("CH", "H")
)

# -------- 5. Top100（丰度）函数 --------
get_top100_abundance <- function(df, g, d) {
  df %>%
    filter(group == g, day == d) %>%
    group_by(Taxonomy) %>%
    summarise(mean_abundance = mean(value), .groups = "drop") %>%
    arrange(desc(mean_abundance)) %>%
    slice_head(n = 100) %>%
    pull(Taxonomy)
}

# -------- 6. 计算每天 × 组对的 overlap --------
results_all <- tibble()

for (pair in group_pairs) {
  
  g1 <- pair[1]
  g2 <- pair[2]
  
  for (d in 1:6) {
    
    top1 <- get_top100_abundance(long_df_filt, g1, d)
    top2 <- get_top100_abundance(long_df_filt, g2, d)
    
    results_all <- bind_rows(
      results_all,
      tibble(
        pair   = paste(g1, g2, sep = " vs "),
        day    = d,
        shared = length(intersect(top1, top2))
      )
    )
  }
}


########################################################
## 运行结束 后续结果可用于绘图
########################################################
