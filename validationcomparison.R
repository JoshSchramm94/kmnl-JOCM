rm(list = ls())
library(tidyverse)
library(furrr)
library(purrr)
library(Rcpp)
library(bayesm)
library(mvtnorm)
library(logitr)
library(mlogit)
library(gmnl)
source("../funs.R")
data("camera")
sourceCpp("../cpp/mnl_newton_fast.cpp")

copytable <- function(x, ...) {
  f <- tempfile(fileext = ".html")
  print(xtable::xtable(x, ...), "html",
    file = f,
    include.rownames = FALSE
  )
  browseURL(f)
}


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


set.seed(1234)
est_id <- sample(c(1:332), 0.7 * 332)
val_id <- c(1:332)[!(c(1:332) %in% est_id)]

val_df <- camera_df %>%
  filter(id %in% val_id) %>%
  arrange(id)

est_df <- camera_df %>%
  filter(id %in% est_id)

est_bm <- est_df %>%
  mutate(nobu = ifelse(apply(.[4:10], 1, sum) == 0, 1, 0)) %>%
  effects_coding(c(brand:wifi), nobu = nobu, order_cols = c(id, cs, alt)) %>%
  lin_coding(price)

camera_prep <- map(unique(est_bm$id), function(x) {
  ws <- est_bm %>%
    filter(id == x)

  y <- reframe(ws, ch = alt[ch == 1]) %>% pull(ch)
  X <- ws %>%
    select(nobu:price_lin) %>%
    as.matrix()

  list("y" = y, "X" = X)
})

data <- list(lgtdata = camera_prep, p = 5)
prior <- list(ncomp = 1)
mcmc <- list(R = 5e4, keep = 10, nprint = 0)

set.seed(1234)
out <- rhierMnlRwMixture(Data = data, Prior = prior, Mcmc = mcmc)
output_bam <- reshapeBayesmDraws(out)

est_kmnl <- est_df %>%
  mutate(price_lev = case_when(
    price == .79 ~ 1,
    price == 1.29 ~ 2,
    price == 1.79 ~ 3,
    price == 2.29 ~ 4,
    price == 2.79 ~ 5,
    .default = 0
  ))
kmnl_res <- kmnl_cpp(
  .data = est_kmnl,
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


val_mat <- val_df %>%
  mutate(nobu = ifelse(apply(.[4:10], 1, sum) == 0, 1, 0)) %>%
  effects_coding(c(brand:wifi), nobu = nobu, order_cols = c(id, cs, alt)) %>%
  lin_coding(price) %>%
  select(nobu:price_lin) %>%
  as.matrix()

set.seed(1234)
X_bm <- asplit(mvtnorm::rmvnorm(10000, mean = colMeans(output_bam$b[-c(1:1000), ]), sigma = apply(output_bam$Sigma[, , -c(1:1000)], c(1:2), mean)), 1)

# bayesm
lapply(X_bm, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    )
}) %>%
  list_rbind() %>%
  reframe(
    prob = mean(prob),
    ch = first(ch),
    .by = c(id, cs, alt)
  ) %>%
  mutate(ch_hat = ifelse(alt == which.max(prob), 1, 0), .by = c(id, cs)) %>%
  filter(ch == 1) %>%
  reframe(
    mhp = mean(prob),
    hr = mean(ch_hat),
    ll = sum(log(prob))
  )

#         mhp      hr        ll
# 1 0.3562537 0.46625 -1969.041

# including heterogeneity
lapply(X_bm, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    ) %>%
    filter(ch == 1) %>%
    reframe(like = prod(prob), .by = id)
}) %>%
  list_rbind(names_to = "iteration") %>%
  reframe(mw = mean(like), .by = id) %>%
  reframe(ll = sum(log(mw)))

#          ll
# 1 -1452.685

# kmnl
set.seed(1234)
X_ks <- sample(c(1:18), size = 10000, replace = TRUE, prob = c(kmnl_res[["inds"]][["size"]] / sum(kmnl_res[["inds"]][["size"]])))
X_kmnl <- kmnl_res[["inds"]][c(1:10)] %>%
  as.data.frame() %>%
  mutate(wgt = table(factor(X_ks, levels = c(1:18)))) %>%
  group_by(row_number()) %>%
  slice(rep(1:n(), times = wgt)) %>%
  ungroup() %>%
  select(-c(wgt, ncol(.))) %>%
  asplit(., 1)

lapply(X_kmnl, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    )
}) %>%
  list_rbind() %>%
  reframe(
    prob = mean(prob),
    ch = first(ch),
    .by = c(id, cs, alt)
  ) %>%
  mutate(ch_hat = ifelse(alt == which.max(prob), 1, 0), .by = c(id, cs)) %>%
  filter(ch == 1) %>%
  reframe(
    mhp = mean(prob),
    hr = mean(ch_hat),
    ll = sum(log(prob))
  )

#         mhp       hr       ll
# 1 0.3547244 0.468125 -1973.53

# integrating heterogeneity
lapply(X_kmnl, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    ) %>%
    filter(ch == 1) %>%
    reframe(like = prod(prob), .by = id)
}) %>%
  list_rbind(names_to = "iteration") %>%
  reframe(mw = mean(like), .by = id) %>%
  reframe(ll = sum(log(mw)))

#          ll
# 1 -1576.683


# # check the effect of k size
# results <- map(seq.int(50)[-1], function(i) {
#   kmnl_res <- kmnl_cpp(
#     .data = est_kmnl,
#     id = id,
#     cs = cs,
#     alt = alt,
#     ch = ch,
#     eff_coded = c(brand, pixels, zoom, video, swivel, wifi),
#     lin_levels = price_lev,
#     lin_values = price,
#     nobu = TRUE,
#     scale = TRUE,
#     k = i
#   )
#   
#   set.seed(1234)
#   X_ks <- sample(c(1:i), size = 1000, replace = TRUE, prob = c(kmnl_res[["inds"]][["size"]] / sum(kmnl_res[["inds"]][["size"]])))
#   X_kmnl <- kmnl_res[["inds"]][c(1:10)] %>%
#     as.data.frame() %>%
#     mutate(wgt = table(factor(X_ks, levels = c(1:i)))) %>%
#     group_by(row_number()) %>%
#     slice(rep(1:n(), times = wgt)) %>%
#     ungroup() %>%
#     select(-c(wgt, ncol(.))) %>%
#     asplit(., 1)
#   
#   lapply(X_kmnl, function(x) {
#     val_mat %*% x %>%
#       as.data.frame() %>%
#       mutate(
#         id = val_df[["id"]],
#         cs = val_df[["cs"]],
#         alt = val_df[["alt"]],
#         ch = val_df[["ch"]]
#       ) %>%
#       mutate(
#         prob = mnl(V1),
#         ch = ch,
#         .by = c(id, cs)
#       ) %>%
#       filter(ch == 1) %>%
#       reframe(like = prod(prob), .by = id)
#   }) %>%
#     list_rbind(names_to = "iteration") %>%
#     reframe(mw = mean(like), .by = id) %>%
#     reframe(
#       k = i,
#       ll = sum(log(mw))
#     )
# })
# 
# plotty <- list_rbind(results) %>%
#   ggplot(aes(x = k, y = ll)) +
#   geom_point(size = 2) +
#   geom_line(colour = "black") +
#   scale_x_continuous(breaks = seq(2, 50, 2), labels = seq(2, 50, 2), limits = c(2, 50), expand = c(0.03, 0.03)) +
#   theme_bw() +
#   labs(x = "Number of k", y = "Log-likelihood") +
#   theme(
#     axis.text = element_text(family = "sans", size = 10, colour = "black"),
#     axis.title = element_text(family = "sans", size = 12, colour = "black", face = "bold"),
#     panel.grid.major = element_blank(),
#     panel.grid.minor = element_blank(),
#     axis.text.x = element_text(margin = margin(t = 4))
#   )
# 
# export::graph2ppt(plotty, "validation_plot", append = TRUE, height = 6, width = 6)


# MNL
mnl_res <- est_bm %>%
  mutate(chid = cumsum(c(1, diff(cs) != 0))) %>%
  with(logitr(
    data = .,
    outcome = "ch",
    obsID = "chid",
    pars = colnames(est_bm[which(colnames(est_bm) == "nobu"):which(colnames(est_bm) == "price_lin")])
  ))

set.seed(1234)
X_mnl <- asplit(mvtnorm::rmvnorm(1, mean = coef(mnl_res), sigma = vcov(mnl_res) * 0), 1)

# MNL
lapply(X_mnl, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    )
}) %>%
  list_rbind() %>%
  reframe(
    prob = mean(prob),
    ch = first(ch),
    .by = c(id, cs, alt)
  ) %>%
  mutate(ch_hat = ifelse(alt == which.max(prob), 1, 0), .by = c(id, cs)) %>%
  filter(ch == 1) %>%
  reframe(
    mhp = mean(prob),
    hr = mean(ch_hat),
    ll = sum(log(prob))
  )

#        mhp        hr        ll
# 1 0.3589441 0.476875 -1972.735

# integrating heterogeneity
lapply(X_mnl, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    ) %>%
    filter(ch == 1) %>%
    reframe(like = prod(prob), .by = id)
}) %>%
  list_rbind(names_to = "iteration") %>%
  reframe(mw = mean(like), .by = id) %>%
  reframe(ll = sum(log(mw)))

#          ll
# 1 -1972.735

# gmnl
gmnl_df <- mutate(est_bm, chid = cumsum(c(1, diff(cs) != 0)))
data_ml <- mlogit.data(gmnl_df,
  choice = "ch", shape = "long",
  alt.var = "alt", id.var = "id", chid.var = "chid"
)

results <- gmnl(
  as.formula(paste0(
    "ch ~ ",
    paste0(colnames(est_bm)[which(colnames(est_bm) == "nobu"):which(colnames(est_bm) == "price_lin")], collapse = " + "),
    " | 0 | 0 | 0 | 1"
  )),
  data = data_ml, seed = 12345,
  model = "lc", Q = 8, panel = TRUE, print.level = 0
)

set.seed(1234)
X_ks <- sample(c(1:results$Q), size = 10000, replace = TRUE, prob = colMeans(results$Wnq))
coef_table <- matrix(coef(results)[1:(10 * results$Q)], ncol = 10, byrow = TRUE)
X_gmnl <- as.data.frame(coef_table) %>%
  mutate(wgt = table(factor(X_ks, levels = c(1:results$Q)))) %>%
  group_by(row_number()) %>%
  slice(rep(1:n(), times = wgt)) %>%
  ungroup() %>%
  select(-c(wgt, ncol(.))) %>%
  asplit(., 1)

lapply(X_gmnl, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    )
}) %>%
  list_rbind() %>%
  reframe(
    prob = mean(prob),
    ch = first(ch),
    .by = c(id, cs, alt)
  ) %>%
  mutate(ch_hat = ifelse(alt == which.max(prob), 1, 0), .by = c(id, cs)) %>%
  filter(ch == 1) %>%
  reframe(
    mhp = mean(prob),
    hr = mean(ch_hat),
    ll = sum(log(prob))
  )

#         mhp       hr        ll
# 1 0.3596384 0.468125 -1976.942

# including heterogeneity
lapply(X_gmnl, function(x) {
  val_mat %*% x %>%
    as.data.frame() %>%
    mutate(
      id = val_df[["id"]],
      cs = val_df[["cs"]],
      alt = val_df[["alt"]],
      ch = val_df[["ch"]]
    ) %>%
    mutate(
      prob = mnl(V1),
      ch = ch,
      .by = c(id, cs)
    ) %>%
    filter(ch == 1) %>%
    reframe(like = prod(prob), .by = id)
}) %>%
  list_rbind(names_to = "iteration") %>%
  reframe(mw = mean(like), .by = id) %>%
  reframe(ll = sum(log(mw)))

#         ll
# 1 -1620.78

# in sample ====================================================================

val_df <- camera_df %>%
  filter(cs == 16) %>%
  mutate(nobu = ifelse(apply(.[4:10], 1, sum) == 0, 1, 0)) %>%
  effects_coding(c(brand:wifi), nobu = nobu, order_cols = c(id, cs, alt)) %>%
  lin_coding(price)

est_df <- camera_df %>%
  filter(cs != 16)

est_bm <- est_df %>%
  mutate(nobu = ifelse(apply(.[4:10], 1, sum) == 0, 1, 0)) %>%
  effects_coding(c(brand:wifi), nobu = nobu, order_cols = c(id, cs, alt)) %>%
  lin_coding(price)

camera_prep <- map(unique(est_bm$id), function(x) {
  ws <- est_bm %>%
    filter(id == x)

  y <- reframe(ws, ch = alt[ch == 1]) %>% pull(ch)
  X <- ws %>%
    select(nobu:price_lin) %>%
    as.matrix()

  list("y" = y, "X" = X)
})

data <- list(lgtdata = camera_prep, p = 5)
prior <- list(ncomp = 1)
mcmc <- list(R = 5e4, keep = 10, nprint = 0)

set.seed(1234)
out <- rhierMnlRwMixture(Data = data, Prior = prior, Mcmc = mcmc)
output_bam <- reshapeBayesmDraws(out)

est_kmnl <- est_df %>%
  mutate(price_lev = case_when(
    price == .79 ~ 1,
    price == 1.29 ~ 2,
    price == 1.79 ~ 3,
    price == 2.29 ~ 4,
    price == 2.79 ~ 5,
    .default = 0
  ))
kmnl_res <- kmnl_cpp2(
  .data = est_kmnl,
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

# bayesm
beta_bayes <- apply(output_bam$beta[, , -c(1:1000)], c(1:2), mean)
lapply(seq.int(nrow(beta_bayes)), function(x) {
  as.matrix(val_df[val_df$id == x, which(colnames(val_df) == "nobu"):which(colnames(val_df) == "price_lin")]) %*% beta_bayes[x, ] %>%
    as.data.frame() %>%
    setNames("util") %>%
    mutate(
      prob = mnl(util),
      id = x,
      choice = val_df[val_df$id == x, "ch"],
      winner = as.integer(which.max(util) == c(1:5))
    )
}) %>%
  list_rbind() %>%
  reframe(
    mhp = mean(prob[choice == 1]),
    ht = mean(winner[choice == 1]),
    ll = sum(log(prob[choice == 1]))
  )

#         mhp        ht        ll
# 1 0.6625792 0.7349398 -247.7265

# kmnl
k = 18
prior <- c(kmnl_res$inds[["size"]] / sum(kmnl_res$inds[["size"]]))

output <- data.frame(
  matrix(nrow = length(unique(est_df[["id"]])), ncol = k)
) %>%
  setNames(paste0("k", seq.int(k)))

for (i in seq.int(k)) {
  output[, i] <- tcrossprod(as.matrix(est_bm[, c(12:21)]), as.matrix(kmnl_res$inds[i, -11])) %>%
    cbind(est_bm[, c(1:3, 11)], .) %>%
    as.data.frame() %>%
    rename("u" = 5) %>%
    mutate(prob = mnl(u), .by = c(id, cs)) %>%
    filter(ch == 1) %>%
    reframe(l = prod(prob), .by = id) %>%
    pull(l)
}

Qir <- sweep(output, 2, prior, "*") %>%
  apply(., 1, function(x) x / sum(x)) %>%
  t()

beta_k <- kmnl_res$inds[, -11] |> as.matrix()
inds <- Qir %*% beta_k


lapply(seq.int(nrow(inds)), function(x) {
  as.matrix(val_df[val_df$id == x, which(colnames(val_df) == "nobu"):which(colnames(val_df) == "price_lin")]) %*% inds[x, ] %>%
    as.data.frame() %>%
    setNames("util") %>%
    mutate(
      prob = mnl(util),
      id = x,
      choice = val_df[val_df$id == x, "ch"],
      winner = as.integer(which.max(util) == c(1:5))
    )
}) %>%
  list_rbind() %>%
  reframe(
    mhp = mean(prob[choice == 1]),
    ht = mean(winner[choice == 1]),
    ll = sum(log(prob[choice == 1]))
  )

#         mhp        ht        ll
# 1 0.5632844 0.6626506 -284.2906

# mnl res
mnl_res <- est_bm %>%
  mutate(chid = cumsum(c(1, diff(cs) != 0))) %>%
  with(logitr(
    data = .,
    outcome = "ch",
    obsID = "chid",
    pars = colnames(est_bm[which(colnames(est_bm) == "nobu"):which(colnames(est_bm) == "price_lin")])
  ))

as.matrix(val_df[, which(colnames(val_df) == "nobu"):which(colnames(val_df) == "price_lin")]) %*% coef(mnl_res) %>%
  as.data.frame() %>%
  setNames("util") %>%
  mutate(
    id = val_df[["id"]],
    choice = val_df[["ch"]]
  ) %>%
  mutate(
    prob = mnl(util),
    winner = as.integer(which.max(util) == c(1:5)),
    .by = id
  ) %>%
  reframe(
    mhp = mean(prob[choice == 1]),
    ht = mean(winner[choice == 1]),
    ll = sum(log(prob[choice == 1]))
  )

#         mhp        ht        ll
# 1 0.3875791 0.4939759 -389.9651

gmnl_df <- mutate(est_bm, chid = cumsum(c(1, diff(cs) != 0)))
data_ml <- mlogit.data(gmnl_df,
  choice = "ch", shape = "long",
  alt.var = "alt", id.var = "id", chid.var = "chid"
)

gmnl_res <- gmnl(
  as.formula(paste0(
    "ch ~ ",
    paste0(colnames(est_bm)[which(colnames(est_bm) == "nobu"):which(colnames(est_bm) == "price_lin")], collapse = " + "),
    " | 0 | 0 | 0 | 1"
  )),
  data = data_ml, seed = 12345,
  model = "lc", Q = 8, panel = TRUE, print.level = 0
)

Q = 8
gmnl_inds = gmnl_res$Qir %*% matrix(coef(gmnl_res)[1:(Q * 10)], nrow = Q, ncol = 10, byrow = T)

lapply(seq.int(nrow(gmnl_inds)), function(x) {
  as.matrix(val_df[val_df$id == x, which(colnames(val_df) == "nobu"):which(colnames(val_df) == "price_lin")]) %*% gmnl_inds[x, ] %>%
    as.data.frame() %>%
    setNames("util") %>%
    mutate(
      prob = mnl(util),
      id = x,
      choice = val_df[val_df$id == x, "ch"],
      winner = as.integer(which.max(util) == c(1:5))
    )
}) %>%
  list_rbind() %>%
  reframe(
    mhp = mean(prob[choice == 1]),
    ht = mean(winner[choice == 1]),
    ll = sum(log(prob[choice == 1]))
  )

#         mhp        ht        ll
# 1 0.5355241 0.6355422 -295.9089
