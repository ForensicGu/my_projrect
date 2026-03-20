library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
setwd("your path")
dat <- read.delim("file name", check.names = FALSE)
colnames(dat)[1] <- "Order"


sample_cols <- grep("^[A-Za-z]+[0-9]+$", colnames(dat), value = TRUE)

# ==== 1. 宽表 → 长表 ====
otu_long <- dat %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  mutate(
    Group = str_extract(Sample, "^[A-Za-z]+"),     
    Day   = as.integer(str_extract(Sample, "[0-9]+")),
    Env   = case_when(
      Group == "S" ~ "Soil",
      Group == "G" ~ "Gut",
      TRUE         ~ "Body"    
    )
  )

# ==== 2. Env × Day × Order 求平均 ====
env_days <- otu_long %>%
  group_by(Order, Env, Day) %>%
  summarise(
    Abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

# ==== 3. 每个 Env×Day 内归一化到总和 = 100 ====
env_days_norm <- env_days %>%
  group_by(Env, Day) %>%
  mutate(Abundance = Abundance / sum(Abundance) * 100) %>%
  ungroup()

# ==== 4. 为每个环境构建 Order × Day 矩阵 ====
make_env_matrix <- function(env_name) {
  env_days_norm %>%
    filter(Env == env_name) %>%
    select(Order, Day, Abundance) %>%
    pivot_wider(names_from = Day, values_from = Abundance) %>%
    column_to_rownames("Order") %>%
    as.matrix()
}

soil_mat <- make_env_matrix("Soil")
gut_mat  <- make_env_matrix("Gut")
body_mat <- make_env_matrix("Body")

# ==== 5. 拼成节点 × 时间矩阵 ====
add_prefix <- function(mat, env) {
  rownames(mat) <- paste(env, rownames(mat), sep = "__")
  mat
}

soil_ts <- add_prefix(soil_mat, "Soil")
gut_ts  <- add_prefix(gut_mat,  "Gut")
body_ts <- add_prefix(body_mat, "Body")

all_ts <- rbind(soil_ts, gut_ts, body_ts)
all_ts[is.na(all_ts)] <- 0

# ==== 6. 丰度过滤（参考science2016） ====
avg_abund <- rowMeans(all_ts)
max_abund <- apply(all_ts, 1, max)

keep <- (avg_abund >= 0.5) | (max_abund >= 5)
all_ts_filt <- all_ts[keep, , drop = FALSE]

cat("保留节点数:", nrow(all_ts_filt), "\n")

# ==== 7 分位数离散化====

disc_ts <- t(apply(all_ts_filt, 1, function(v) {
  
  # 如果全 0，则返回全 1
  if (all(v == 0)) return(rep(1L, length(v)))
  
  # 计算分位数 breaks
  qs <- quantile(v, probs = seq(0, 1, length.out = 6), na.rm = TRUE)
  
  # 去除重复分位点
  qs_unique <- unique(qs)
  
  # 如果分位点太少（≤2），fallback 到等距分箱
  if (length(qs_unique) <= 2) {
    # 用 pretty() 生成稳定区间
    qs_unique <- pretty(range(v), n = 5)
  }
  
  # 使用 cut() 实现离散化
  d <- cut(
    v,
    breaks = qs_unique,
    include.lowest = TRUE,
    labels = FALSE
  )
  
  return(as.integer(d))
}))


# ==== 8. 输出Bayes输入文件 ====
output_path 

write.table(
  disc_ts,
  output_path,
  sep = "\t",
  quote = FALSE,
  col.names = FALSE,
  row.names = TRUE
)

cat("DBN 输入文件已生成：", output_path, "\n")
