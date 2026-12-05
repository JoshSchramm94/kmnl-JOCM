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
library(mvtnorm)

# load functions and cpp
source("../../funs.R")
sourceCpp("../../cpp/mnl_newton_fast2.cpp")

# read in man price
mp <- read.csv("../results/price_info.csv")[["mw"]]

# create scenario
scen <- data.frame(
  brand = seq.int(1:4),
  pixels = 1,
  zoom = 1,
  video = 1,
  swivel = 1,
  wifi = 1
) %>%
  mutate(across(pixels:wifi, ~ factor(.x, levels = seq.int(2)))) %>%
  effects_coding(everything()) %>%
  mutate(
    price = c(1.20, 1.10, 1.30, 1.15),
    price = price - mp
  ) %>%
  mutate(nobu = 0) %>%
  select(nobu, brand_2:price) %>%
  add_row(nobu = 1) %>%
  mutate(across(everything(), ~ replace_na(.x, 0)))

scen2 <- scen %>%
  mutate(swivel_2 = ifelse(brand_2 == 1, 1, swivel_2))


# hbmnl ========================================================================

# get posterior draws from HBMNL
bayesm_res <- readRDS("../results/bayesm_results.rds")

# set seed for reprod
set.seed(1234)
res_hbmnl <- map(seq.int(5000)[-c(1:1000)], function(x) {
  betai <- mvtnorm::rmvnorm(1e4, mean = bayesm_res$b[x, ], sigma = bayesm_res$Sigma[, , x])

  res1 <- betai %*% t(as.matrix(scen)) %>%
    apply(., 1, mnl) %>%
    t() %>%
    as.data.frame() %>%
    reframe(across(everything(), ~ mean(.x)))

  res2 <- betai %*% t(as.matrix(scen2)) %>%
    apply(., 1, mnl) %>%
    t() %>%
    as.data.frame() %>%
    reframe(across(everything(), ~ mean(.x)))

  rbind(res1, res2) %>%
    mutate(
      scen = c(1, 2),
      iter = x - 1000
    )
})

# calculate the shares
res_hbmnl %>% 
  list_rbind() %>% 
  pivot_longer(
    cols = paste0("V", seq.int(5)),
    names_to = "alt",
    values_to = "share"
  ) %>% 
  pivot_wider(
    names_from = scen,
    id_cols = c(iter, alt),
    values_from = share,
    names_prefix = "scen"
  ) %>% 
  mutate(across(c(scen1, scen2), ~ .x * 100)) %>% 
  mutate(dif = scen2 - scen1) %>% 
  reframe(across(c(scen1, scen2, dif), ~ paste0(sprintf("%.3f", mean(.x)), " ", credible(.x))), .by = alt)

#   alt   scen1                   scen2                   dif                  
# 1 V1    13.090 [10.692, 15.725] 11.279 [9.067, 13.775]  -1.812 [-2.725, -0.983]
# 2 V2    13.636 [11.119, 16.431] 21.723 [18.230, 25.651] 8.088 [5.632, 10.723]  
# 3 V3    8.788 [6.944, 10.883]   7.514 [5.813, 9.413]    -1.273 [-1.965, -0.664]
# 4 V4    7.411 [5.862, 9.292]    6.390 [4.906, 8.214]    -1.020 [-1.713, -0.404]
# 5 V5    57.076 [52.349, 61.659] 53.093 [48.343, 57.662] -3.983 [-5.215, -2.948]

# kmnl =========================================================================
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

# prepare price level
camera_df <- camera_df %>%
  mutate(price_lev = case_when(
    price == .79 ~ 1,
    price == 1.29 ~ 2,
    price == 1.79 ~ 3,
    price == 2.29 ~ 4,
    price == 2.79 ~ 5,
    .default = 0
  ))

# run bootstrapping
kmnl_res_boot_unc <- kmnl_cpp_boot_uncertainty(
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
  B = 4000,
  workers = 10
)

# set seed for reprod
set.seed(1234)

# calculate market shares
# helper for updating
kmnl_unc <- map2(kmnl_res_boot_unc, seq.int(4000), function(x, y) {
  # draw samples
  X_ks <- sample(seq.int(18), size = 1e4, replace = TRUE, prob = x[, "size"])

  # simulations
  kmnlsim <- x[, c(1:10)] %>%
    as.data.frame() %>%
    mutate(wgt = table(factor(X_ks, levels = seq.int(18)))) %>%
    group_by(row_number()) %>%
    slice(rep(1:n(), times = wgt)) %>%
    ungroup() %>%
    select(-c(wgt, ncol(.)))

  # base scenarion
  res1 <- as.matrix(kmnlsim) %*% t(as.matrix(scen)) %>%
    apply(., 1, mnl) %>%
    apply(., 1, mean)

  # update
  res2 <- as.matrix(kmnlsim) %*% t(as.matrix(scen2)) %>%
    apply(., 1, mnl) %>%
    apply(., 1, mean)

  as.data.frame(rbind(res1, res2)) %>%
    mutate(
      scen = c(1, 2),
      iter = y
    )
})

# calculate the shares
kmnl_unc %>% 
  list_rbind() %>% 
  pivot_longer(
    cols = paste0("V", seq.int(5)),
    names_to = "alt",
    values_to = "share"
  ) %>% 
  pivot_wider(
    names_from = scen,
    id_cols = c(iter, alt),
    values_from = share,
    names_prefix = "scen"
  ) %>% 
  mutate(across(c(scen1, scen2), ~ .x * 100)) %>% 
  mutate(dif = scen2 - scen1) %>% 
  reframe(across(c(scen1, scen2, dif), ~ paste0(sprintf("%.3f", mean(.x)), " ", credible(.x))), .by = alt)

#   alt   scen1                   scen2                   dif                  
# 1 V1    12.875 [10.635, 15.268] 11.398 [9.234, 13.724]  -1.477 [-2.362, -0.689]
# 2 V2    14.803 [12.203, 17.680] 21.452 [17.494, 25.537] 6.649 [4.150, 9.259]   
# 3 V3    9.740 [7.882, 11.754]   8.672 [6.924, 10.653]   -1.069 [-1.722, -0.486]
# 4 V4    9.877 [8.007, 11.918]   8.576 [6.743, 10.694]   -1.301 [-2.169, -0.563]
# 5 V5    52.706 [47.083, 58.430] 49.902 [44.305, 55.573] -2.804 [-4.508, -1.447]

# gmnl =========================================================================
# read in results
gmnl_res <- readRDS("../results/gmnl_results.rds")

# get 8-class solution
gmnl_res <- gmnl_res[[7]]
Q <- gmnl_res$Q

# get draws
set.seed(1234)
coef_draws <- as.data.frame(rmvnorm(4e3, mean = coef(gmnl_res), sigma = vcov(gmnl_res), checkSymmetry = FALSE))

# get market shares
set.seed(1234)

gmnl_unc <- map(seq.int(nrow(coef_draws)), function(x) {
  # get probability
  class_prob <- mnl(c(0, unlist(coef_draws[x, 81:87])))

  X_ks <- sample(c(1:Q), size = 1e4, replace = TRUE, prob = class_prob)
  gmnlsim <- matrix(unlist(coef_draws[x, 1:(Q * 10)]), ncol = 10, byrow = TRUE) %>%
    as.data.frame() %>%
    mutate(wgt = table(factor(X_ks, levels = seq.int(Q)))) %>%
    group_by(row_number()) %>%
    slice(rep(1:n(), times = wgt)) %>%
    ungroup() %>%
    select(-c(wgt, ncol(.))) %>%
    as.matrix()

  # base scenario
  res1 <- as.matrix(gmnlsim) %*% t(as.matrix(scen)) %>%
    apply(., 1, mnl) %>%
    apply(., 1, mean)

  # update
  res2 <- as.matrix(gmnlsim) %*% t(as.matrix(scen2)) %>%
    apply(., 1, mnl) %>%
    apply(., 1, mean)

  as.data.frame(rbind(res1, res2)) %>%
    mutate(
      scen = c(1, 2),
      iter = x
    )
})

# calculate the shares
gmnl_unc %>% 
  list_rbind() %>% 
  pivot_longer(
    cols = paste0("V", seq.int(5)),
    names_to = "alt",
    values_to = "share"
  ) %>% 
  pivot_wider(
    names_from = scen,
    id_cols = c(iter, alt),
    values_from = share,
    names_prefix = "scen"
  ) %>% 
  mutate(across(c(scen1, scen2), ~ .x * 100)) %>% 
  mutate(dif = scen2 - scen1) %>% 
  reframe(across(c(scen1, scen2, dif), ~ paste0(sprintf("%.3f", mean(.x)), " ", credible(.x))), .by = alt)

#   alt   scen1                   scen2                   dif  
# 1 V1    13.012 [11.657, 14.508] 11.583 [10.241, 13.082] -1.429 [-1.939, -0.944]
# 2 V2    13.983 [12.413, 15.669] 20.829 [18.317, 23.434] 6.846 [5.157, 8.541]   
# 3 V3    9.696 [8.640, 10.795]   8.722 [7.696, 9.826]    -0.974 [-1.402, -0.558]
# 4 V4    9.719 [8.547, 10.989]   8.473 [7.265, 9.783]    -1.246 [-1.721, -0.769]
# 5 V5    53.590 [50.451, 56.714] 50.393 [47.354, 53.351] -3.198 [-4.160, -2.281]

# mnl ==========================================================================
# read in results
mnl_res <- readRDS("../results/mnl_results.rds")

# get draws
set.seed(1234)
coef_draws <- rmvnorm(4e3, mean = coef(mnl_res), sigma = vcov(mnl_res), checkSymmetry = FALSE)

# market shares
res1 <- coef_draws %*% t(as.matrix(scen)) %>%
  apply(., 1, mnl) %>%
  t() %>%
  as.data.frame()

# update
res2 <- coef_draws %*% t(as.matrix(scen2)) %>%
  apply(., 1, mnl) %>%
  t() %>%
  as.data.frame()

res1 %>% 
  mutate(iter = seq.int(nrow(.))) %>% 
  pivot_longer(
    cols = paste0("V", seq.int(5)),
    names_to = "alt",
    values_to = "share"
  ) %>% 
  left_join(
    y = res2 %>% 
      mutate(iter = seq.int(nrow(.))) %>% 
      pivot_longer(
        cols = paste0("V", seq.int(5)),
        names_to = "alt",
        values_to = "share"
      ),
    by = c("iter", "alt")
  ) %>% 
  setNames(c("iter", "alt", "scen1", "scen2")) %>% 
  mutate(across(c(scen1, scen2), ~ .x * 100)) %>% 
  mutate(dif = scen2 - scen1) %>% 
  reframe(across(c(scen1, scen2, dif), ~ paste0(sprintf("%.3f", mean(.x)), " ", credible(.x))), .by = alt)

#   alt   scen1                   scen2                   dif                    
# 1 V1    14.099 [12.866, 15.324] 13.327 [12.122, 14.537] -0.772 [-0.967, -0.598]
# 2 V2    13.045 [11.926, 14.181] 17.807 [16.209, 19.547] 4.762 [3.688, 5.907]   
# 3 V3    10.428 [9.520, 11.419]  9.857 [8.978, 10.822]   -0.571 [-0.716, -0.440]
# 4 V4    9.751 [8.827, 10.703]   9.217 [8.312, 10.166]   -0.534 [-0.669, -0.409]
# 5 V5    52.677 [49.616, 55.777] 49.791 [46.864, 52.703] -2.886 [-3.621, -2.205]
