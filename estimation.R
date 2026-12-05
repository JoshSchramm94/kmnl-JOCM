# clear environment
rm(list = ls())

# load packages
library(tidyverse)
library(furrr)
library(purrr)
library(microbenchmark)
library(corrplot)
library(DT)
library(logitr)
library(Rcpp)
library(bayesm)
library(mlogit)
library(gmnl)
library(mlogit)
library(future)
library(ggpubr)
library(gt)
library(doFuture, quietly = TRUE)

# load functions and cpp
source("../funs.R")
sourceCpp("../cpp/mnl_newton_fast.cpp")

# read in data
data("camera")

# Convert dataframe

camera_df <- map(seq.int(length(camera)), function(x) {
  X <- camera[[x]][["X"]] %>%
    as.data.frame() %>%
    mutate(
      alt = rep(seq.int(5), length.out = nrow(.)),
      cs = cumsum(c(1, diff(alt) < 0)),
      id = x
    )
  
  Y <- data.frame(
    cs = seq.int(length(camera[[x]][["y"]])),
    ch = camera[[x]][["y"]]
  )
  
  brands <- names(X)[1:4]
  
  return(left_join(
    x = X,
    y = Y,
    by = "cs"
  ) %>%
    mutate(
      brand = apply(.[brands], 1, which.max),
      brand = ifelse(apply(.[brands], 1, sum) == 0, 0, brand)
    ) %>%
    relocate(id, cs, alt, brand) %>%
    select(-all_of(brands)) %>%
    mutate(ch = ifelse(alt == ch, 1, 0)))
}) %>%
  list_rbind() %>%
  as.data.frame()

# store for later purporses
camera_bu <- camera_df

# prepare for bayesm estimation
camera_bayesm <- camera_df %>%
  mutate(nobu = ifelse(apply(.[4:10], 1, sum) == 0, 1, 0)) %>%
  effects_coding(c(brand:wifi), nobu = nobu, order_cols = c(id, cs, alt)) %>%
  lin_coding(price)

# Create list format

camera_prep <- map(seq.int(length(unique(camera_bayesm$id))), function(x) {
  ws <- camera_bayesm %>%
    filter(id == x)
  
  y <- reframe(ws, ch = alt[ch == 1]) %>% pull(ch)
  X <- ws %>%
    select(nobu:price_lin) %>%
    as.matrix()
  
  list("y" = y, "X" = X)
})

# estimation

data <- list(lgtdata = camera_prep, p = 5)
prior <- list(ncomp = 1)
mcmc <- list(R = 5e4, keep = 10, nprint = 0)

set.seed(1234)
out <- rhierMnlRwMixture(Data = data, Prior = prior, Mcmc = mcmc)
output_bam <- reshapeBayesmDraws(out)

saveRDS(output_bam, "results/bayesm_results.rds")

################################################################################
# run kmnl
camera_df <- camera_df %>%
  mutate(price_lev = case_when(
    price == .79 ~ 1,
    price == 1.29 ~ 2,
    price == 1.79 ~ 3,
    price == 2.29 ~ 4,
    price == 2.79 ~ 5,
    .default = 0
  ))

kmnl_res <- kmnl_cpp(
  .data = camera_df,
  id = id,
  cs = cs,
  alt = alt,
  ch = ch,
  eff_coded = c(brand, pixels, zoom, video, swivel, wifi),
  lin_levels = price_lev,
  lin_values = price,
  nobu = TRUE,
  scale = TRUE,
  k = 18
)

saveRDS(kmnl_res, "results/kmnl_results.rds")

# different ks
ks <- c(5, 8, seq(10, 50, 5))

rezzy = list()

for (i in seq.int(length(ks))) {
  rezzy[[i]] <- kmnl_cpp(
    .data = camera_df,
    id = id,
    cs = cs,
    alt = alt,
    ch = ch,
    eff_coded = c(brand, pixels, zoom, video, swivel, wifi),
    lin_levels = price_lev,
    lin_values = price,
    nobu = TRUE,
    scale = TRUE,
    k = ks[i]
  )
}

names(rezzy) <- paste0("k", ks)

saveRDS(rezzy, "results/different_ks.rds")

# all ks (2 - 50)
rezzy = list()

for (i in seq.int(50)[-1]) {
  rezzy[[i - 1]] <- kmnl_cpp(
    .data = camera_df,
    id = id,
    cs = cs,
    alt = alt,
    ch = ch,
    eff_coded = c(brand, pixels, zoom, video, swivel, wifi),
    lin_levels = price_lev,
    lin_values = price,
    nobu = TRUE,
    scale = TRUE,
    k = i
  )
}

names(rezzy) <- paste0("k", seq.int(50)[-1])

saveRDS(rezzy, "results/different_ks_2_50.rds")

# bootstrapping
kmnl_res_boot = kmnl_cpp_boot(
  .data = camera_df,
  id = id,
  cs = cs,
  alt = alt,
  ch = ch,
  eff_coded = c(brand, pixels, zoom, video, swivel, wifi),
  lin_levels = price_lev,
  lin_values = price,
  nobu = TRUE,
  scale = TRUE,
  k = 18,
  B = 100,
  workers = 10
)

saveRDS(kmnl_res_boot, "results/kmnl_results_bootstrapped.rds")

# for standard errors
kmnl_res_boot_se = kmnl_cpp_boot_se(
  .data = camera_df,
  id = id,
  cs = cs,
  alt = alt,
  ch = ch,
  eff_coded = c(brand, pixels, zoom, video, swivel, wifi),
  lin_levels = price_lev,
  lin_values = price,
  nobu = TRUE,
  scale = TRUE,
  k = 18,
  B = 100,
  workers = 10
)

saveRDS(kmnl_res_boot_se, "results/kmnl_results_bootstrapped_se.rds")

################################################################################
# MNL
results <- mutate(camera_bayesm, chid = cumsum(c(1, diff(cs) != 0))) %>%
  with(logitr(
    data = .,
    outcome = "ch",
    obsID = "chid",
    pars = colnames(camera_bayesm)[which(colnames(camera_bayesm) == "nobu"):which(colnames(camera_bayesm) == "price_lin")]
  ))

saveRDS(results, "results/mnl_results.rds")

################################################################################
# Finite Mixture
gmnl_df <- mutate(camera_bayesm, chid = cumsum(c(1, diff(cs) != 0)))
data_ml <- mlogit.data(gmnl_df,
                       choice = "ch", shape = "long",
                       alt.var = "alt", id.var = "id", chid.var = "chid"
)

plan(multisession, workers = 5)
results <- future_map(seq.int(15)[-1], function(x) {
  gmnl(
    as.formula(paste0(
      "ch ~ ",
      paste0(colnames(gmnl_df)[which(colnames(gmnl_df) == "nobu"):which(colnames(gmnl_df) == "price_lin")], collapse = " + "),
      " | 0 | 0 | 0 | 1"
    )),
    data = data_ml, seed = 12345,
    model = "lc", Q = x, panel = TRUE, print.level = 0, print.init = FALSE
  )
})
plan(sequential)

saveRDS(results, "results/gmnl_results.rds")

################################################################################
write.csv(data.frame(
  "var" = "mean_price",
  "mw" = mean(camera_bu$price[camera_bu$price != 0])
), "results/price_info.csv", row.names = F)
