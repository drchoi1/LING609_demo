# =====================================================================
#  Week: Q1. Is there an NPI illusion?
#  LING 609 -- Experimental Methods in Cognitive Science
#
#  Analyzing Kush et al's (2026 data)
# =====================================================================

library(brms)
library(bridgesampling)

options(mc.cores = parallel::detectCores())

# Load the data --------------------------------------------------------------
# All six NPI conditions: Licensor (LIC, INT, NoL) x NPI (ever, any).
# RT on the word right after the NPI.
spr <- read.csv("/Users/hj_choi/Documents/GitHub/LING609_demo/609_W13_BayesFactors/kushWuKhurana-spr.txt")
d   <- subset(spr, grepl("^NPI-(ever|any)", cond)) # grepl is GREP, but returns T/F based on presence of match
d$NPI <- ifelse(grepl("ever", d$cond), "ever", "any")

npi_word <- subset(d, gsub("[^a-z]", "", tolower(text)) == NPI)
npi_word <- npi_word[, c("PartNum", "item", "cond", "region")]
npi_word$region <- npi_word$region + 1          # the word after the NPI

spillover.data <- merge(d, npi_word)

# Kush et al's exclusions: item 10 (a typo in one version), RTs under 100 or over 3000 ms
spillover.data <- subset(spillover.data, item != 10 & RT >= 100 & RT <= 3000)

spillover.data$Licensor <- factor(sub("NPI-(ever|any)-", "", spillover.data$cond),
                        levels = c("LIC", "INT", "NoL"))

# Implements contrasts from Table 2 in Kush et al. (with one small tweak..)
spillover.data$gram <- c(LIC = -2/3, INT = 1/3, NoL = 1/3)[as.character(spillover.data$Licensor)]
spillover.data$intr <- c(LIC = 0,   INT = -1/2,  NoL = 1/2)[as.character(spillover.data$Licensor)]
spillover.data$npi  <- ifelse(spillover.data$NPI == "any", -1/2, 1/2)

# make sure grouping factors are type factor
spillover.data$PartNum <- as.factor(spillover.data$PartNum)
spillover.data$item <- as.factor(spillover.data$item)

# Defining our models

priors <- c(
  prior(normal(6, 1.5), class = Intercept),
  prior(normal(0, 0.1), class = b),     # every fixed effect
  prior(normal(0, 50), class = b, coef = intr),  # specifically for b_intr
  # you may use an uninformative prior (larger sigma) to see how it affects the resultant BF
  prior(normal(0, 1),   class = sigma), # residual SD
  prior(normal(0, 0.5), class = sd),    # every random effect's sigma
  prior(lkj(2),         class = cor)    # correlation
)

priors_m0 <- c(
  prior(normal(6, 1.5), class = Intercept),
  prior(normal(0, 0.1), class = b),     # every fixed effect
  # prior(normal(0, 0.1), class = b, coef = intr),  # specifically for b_intr
  prior(normal(0, 1),   class = sigma), # residual SD
  prior(normal(0, 0.5), class = sd),    # every random effect's sigma
  prior(lkj(2),         class = cor)    # correlation
)


# Long chains and save_pars(all = TRUE) are for bridge sampling.
# sample_prior = "yes" is for Savage-Dickey.
m1 <- brm(RT ~ 1 + gram + intr + npi + gram:npi + intr:npi 
          + (1 + gram + intr + npi | PartNum) 
          + (1 + gram + intr + npi | item),
           data = spillover.data, 
          family = lognormal(), 
          prior = priors,
          sample_prior = "yes",                # This is necessary to compute Savage Dickey
          save_pars = save_pars(all = TRUE),   # This is necessary to compute marginal likelihoods using bridge sampling
          iter = 20000, 
          warmup = 2000, 
          control = list(adapt_delta = 0.95), 
          seed = 1337,
          file = "kushetal_m1_basicpriors",    # a huge time saver!
          file_refit = "on_change"
          )

# m0 is same as m1 with one change: intr is removed.
m0 <- brm(RT ~ 1 + gram + npi + gram:npi + intr:npi 
          + (1 + gram + intr + npi | PartNum) 
          + (1 + gram + intr + npi | item),
          data = spillover.data, 
          family = lognormal(), 
          prior = priors_m0,
          sample_prior = "yes", 
          save_pars = save_pars(all = TRUE),
          iter = 20000, 
          warmup = 2000, 
          control = list(adapt_delta = 0.95), 
          seed = 1337,
          file = "kushetal_m0_basicpriors",
          file_refit = "on_change"
)

# posterior predictive check and basic model health evaluation
summary(m1)                                    # Rhat, ESS, divergences
pp_check(m1, ndraws = 50)                      # the whole RT distribution

summary(m0)                                    # Rhat, ESS, divergences
pp_check(m0, ndraws = 50)                      # the whole RT distribution

# Mean RT in each of the six conditions: data is the dark line
bayesplot::ppc_stat_grouped(spillover.data$RT, posterior_predict(m1, ndraws = 500),
                            group = spillover.data$cond, stat = "mean")
bayesplot::ppc_stat_grouped(spillover.data$RT, posterior_predict(m0, ndraws = 500),
                            group = spillover.data$cond, stat = "mean")   # M0, for comparison

fixef(m1)["intr", ]                           


# First BF approach: Use Savage-Dickey

h <- hypothesis(m1, "intr = 0")
h                                              # The evidence ratio is equal to BF01

bf10_sd <- 1 / h$hypothesis$Evid.Ratio         # We take the inverse to get BF10
bf10_sd                                        # This is evidence for M1 over M0

plot(h)                                        # Visualize the prior and posterior at 0 for m1

intr_post <- as_draws_df(m1)$b_intr         # posterior draws
quantile(intr_post, c(0.001, 0.999))        # range
p_intr <- plot(h)
p_intr[[1]] + coord_cartesian(xlim = c(-2, 2))
          # resolves the axis scaling problem (but not density estimation resolution problem)
# (constructing the densities independently)
samples <- bind_rows(
  tibble(sample = intr_post, Type = "Posterior")
  # tibble(sample = intr_prior, Type = "Prior")
)

ggplot(samples, aes(x = sample)) +
  geom_density(fill = "steelblue", alpha = 0.5, n = 4096) +
  stat_function(
    fun = dnorm,
    args = list(mean = 0, sd = 50),
    colour = "red",
    linewidth = 1
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  coord_cartesian(xlim = c(-0.03, 0.15)) +
  theme_bw()


# Second BF approach: Use bridge sampling
# First, compute the marginal likelihoods using bridge sampling
ml_m1 <- bridge_sampler(m1, repetitions = 2, silent = TRUE)    # at least 2 repetitions (for stability)
ml_m0 <- bridge_sampler(m0, repetitions = 2, silent = TRUE) 

bf10_bridge <- exp(ml_m1$logml - ml_m0$logml)  # This gives us one BF per run
bf10_bridge                                    # The two runs should agree very roughly; beware if they don't

c(savage_dickey = bf10_sd, bridge = bf10_bridge)


# Sensitivity analysis
# Let's change the prior on just the parameter of interest. Pick one from this set of values
# prior_sds <- c(0.025, 0.05, 0.1, 0.25, 0.5, 1)
# and run it:

