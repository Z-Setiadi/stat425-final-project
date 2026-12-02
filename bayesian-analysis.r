# =============================================================================
# STAT 425 Final Project: Bayesian multilevel logistic regression
#
# Question: How does adoption of an AI suggestion on puzzle t change with what
# happened on puzzle t-1 (AI reliability phase, feedback on the final move,
# reported self-confidence, reported confidence in the AI)?
#
# Data: Chong et al. (2022), Computers in Human Behavior 127, 107018.
#   - 100 people (50 per condition), 3 practice + 30 main chess puzzles each.
#   - Everyone sees the same puzzles in the same order. Within a condition the
#     AI's suggestion on a given puzzle is always right or always wrong.
#   - After feedback on each final move, people rate "How good are you / the AI
#     at making good chess moves?" on a 5-point Likert scale stored as
#     0, .25, .5, .75, 1, so the ratings on puzzle t-1 come BEFORE decision t.
#
# Workflow (same sections as STAT425_Bayesian_Regression_Workflow.html):
#   1. Question and data
#   2. Model and priors (+ prior predictive check)
#   3. Posterior computation
#   4. Mean response vs new-observation prediction
#   5. Check the fitted model
#   6. Compare predictive models using held-out data
#      (includes the decision whether to keep a puzzle random effect)
#   7. Prior sensitivity and what to report
#
# Code follows Lectures 11-12 / the workflow html: design matrix X with an
# Intercept column, prior beta ~ N_p(m0, V0) with P0 = solve(V0), posterior
# draws summarised with quantile(), MASS::mvrnorm for multivariate normal
# draws, mu_star / y_star for prediction, a Tobs/Trep loop with p_B for the
# posterior predictive check, and V0 multiplied by 4 for prior sensitivity.
# A logistic likelihood has no conjugate prior, so instead of the closed-form
# normal-inverse-gamma update we draw from the posterior with a Markov chain
# Monte Carlo (MCMC) sampler and check convergence (as the html says is
# needed for non-conjugate models). brms is used only as an optional
# cross-check at the end.
#
# Run from the project root after data-cleaning.r:  Rscript bayesian-analysis.r
# Outputs: Figures/bayes_*.png and Results/bayes_*.csv   (runtime: ~5-10 min)
# =============================================================================

suppressPackageStartupMessages({
	library(ggplot2)
	library(patchwork)
})
if (!requireNamespace("MASS", quietly = TRUE)) stop("Install the recommended R package MASS")
RUN_BRMS_CHECK <- TRUE # set FALSE to skip the (slower) brms cross-check

set.seed(42512)
fig_dir <- "Figures"
res_dir <- "Results"
dir.create(fig_dir, showWarnings = FALSE)
dir.create(res_dir, showWarnings = FALSE)
old_figs <- list.files(fig_dir, pattern = "^bayes_.*\\.png$", full.names = TRUE)
old_res <- list.files(res_dir, pattern = "^bayes_.*\\.csv$", full.names = TRUE)
invisible(file.remove(c(old_figs, old_res))) # outputs are fully regenerated below

bayes_theme <- theme_minimal(base_size = 12) +
	theme(
		plot.background = element_rect(fill = "white", color = NA),
		panel.background = element_rect(fill = "white", color = NA),
		panel.grid.minor = element_blank()
	)
col_main <- "#176B87"
col_accent <- "#D9822B"
col_ref <- "#b04d35"
model_cols <- c(col_accent, col_main)
save_png <- function(plot, name, width = 8, height = 5) {
	ggsave(file.path(fig_dir, name), plot, width = width, height = height, dpi = 300)
}
pct <- function(x) paste0(round(100 * x), "%")

# =============================================================================
# 1. QUESTION AND DATA
# =============================================================================
data_path <- file.path("Data", "cleaned_decisions.csv")
if (!file.exists(data_path)) stop("Run data-cleaning.r first to create Data/cleaned_decisions.csv.")
d <- read.csv(data_path, stringsAsFactors = FALSE)

# participant_id restarts in each condition (data1_1 and data1_2 are different
# people), so a person is identified by condition x participant_id.
d <- d[order(d$condition, d$participant_id, d$trial_index), ]
d$person_key <- paste(d$condition, d$participant_id, sep = "_")

# Lag-1 predictors: the previous row of the same person.
prev <- seq_len(nrow(d)) - 1L
prev[d$trial_index == 1L] <- NA
stopifnot(all(d$person_key[prev[!is.na(prev)]] == d$person_key[!is.na(prev)]))
d$prev_phase <- d$accuracy_phase[prev]
d$prev_feedback <- d$feedback2[prev] # feedback on the final move: +5 / -5
d$prev_selfconf <- d$selfconf[prev] # reported after feedback on puzzle t-1
d$prev_aiconf <- d$aiconf[prev]

# Outcomes: main puzzles 2-30. (Main puzzle 1 follows a practice puzzle, which
# has no 80%/20% reliability phase, so it has no lag-1 reliability value.)
an <- d[!d$practice & d$main_trial >= 2, ]
stopifnot(!anyNA(an[c("adopted", "prev_phase", "prev_feedback", "prev_selfconf", "prev_aiconf")]))
person <- as.integer(factor(an$person_key, levels = unique(an$person_key)))
# Puzzle "item" = puzzle x condition: same board for everyone in a condition,
# and the AI suggestion on it is either always right or always wrong.
an$item_key <- paste(an$condition, an$main_trial, sep = "_")
item <- as.integer(factor(an$item_key, levels = unique(an$item_key[order(an$condition, an$main_trial)])))
item_info <- unique(an[c("item_key", "condition", "main_trial", "accuracy_phase", "ai_correct")])
item_info <- item_info[match(levels(factor(an$item_key, levels = unique(an$item_key[order(an$condition, an$main_trial)]))), item_info$item_key), ]

# Predictor coding (chosen so the prior is easy to state):
#   Reliability_high : +0.5 = previous puzzle in the 80% phase, -0.5 = 20% phase
#   Feedback_pos     : +0.5 = positive feedback on previous final move, -0.5 = negative
#   SelfConf, AIConf : Likert points away from "neutral" (-2 = very bad ... +2 = very good)
# Binary slopes are log odds ratios (one level vs the other); confidence slopes
# are log odds ratios for a one-point higher rating. The intercept is a typical
# person's log-odds of adopting at neutral confidence, averaged over phase and
# feedback.
y <- an$adopted
X <- cbind(
	Intercept = 1,
	Reliability_high = (an$prev_phase == "high") - 0.5,
	Feedback_pos = (an$prev_feedback == 5) - 0.5,
	SelfConf = (an$prev_selfconf - 0.5) / 0.25,
	AIConf = (an$prev_aiconf - 0.5) / 0.25
)
n <- length(y)
p <- ncol(X)
J <- max(person)
K <- max(item)
coef_labels <- c(
	Intercept = "Intercept (typical person, neutral confidence)",
	Reliability_high = "AI reliability t-1: 80% vs 20%",
	Feedback_pos = "Feedback t-1: positive vs negative",
	SelfConf = "Self-confidence t-1 (+1 Likert point)",
	AIConf = "Confidence in AI t-1 (+1 Likert point)",
	tau = "Between-person SD (tau)",
	omega = "Between-puzzle SD (omega)"
)
cat(sprintf("Analysis data: n = %d decisions, J = %d people, K = %d puzzle items; adoption rate %.3f\n", n, J, K, mean(y)))
head(data.frame(adopted = y, X[, -1], person = person, item = item))

write.csv(data.frame(
	quantity = c(
		"decisions", "people", "puzzle_items", "adoption_rate", "share_prev_high_reliability",
		"share_prev_positive_feedback", "mean_prev_selfconf_likert_1to5", "mean_prev_aiconf_likert_1to5"
	),
	value = c(
		n, J, K, mean(y), mean(X[, "Reliability_high"] > 0), mean(X[, "Feedback_pos"] > 0),
		mean(X[, "SelfConf"] + 3), mean(X[, "AIConf"] + 3)
	)
), file.path(res_dir, "bayes_data_summary.csv"), row.names = FALSE)

# Descriptive look: adoption on t by feedback and self-confidence on t-1.
desc <- aggregate(y ~ fb + self, data = data.frame(y = y, fb = X[, "Feedback_pos"] > 0, self = X[, "SelfConf"] + 3),
	FUN = function(v) c(rate = mean(v), n = length(v))
)
desc <- data.frame(desc[c("fb", "self")], as.data.frame(desc$y))
desc$Feedback <- ifelse(desc$fb, "Positive feedback at t-1", "Negative feedback at t-1")
likert_axis <- scale_x_continuous(breaks = 1:5, labels = c("1\nvery bad", "2", "3\nneutral", "4", "5\nvery good"))
p_desc <- ggplot(desc, aes(self, rate, color = Feedback)) +
	geom_line(linewidth = 0.8) +
	geom_point(aes(size = n)) +
	scale_color_manual(values = c(col_accent, col_main)) +
	scale_y_continuous(labels = pct, limits = c(0, 1)) +
	likert_axis +
	scale_size_continuous(name = "Decisions", range = c(1.5, 5)) +
	labs(
		title = "Raw adoption rate by what happened on the previous puzzle",
		x = "Self-confidence reported after puzzle t-1", y = "Adoption rate on puzzle t", color = NULL
	) +
	bayes_theme
save_png(p_desc, "bayes_01_descriptive.png")

# =============================================================================
# 2. MODEL AND PRIORS
# =============================================================================
# Likelihood (decision i of person j on puzzle item k):
#   Y_i | beta, u, v ~ Bernoulli(pi_i),  logit(pi_i) = x_i' beta + u_j[i] + v_k[i]
#   u_j ~ N(0, tau^2)    person effects: repeated decisions by one person share
#                        u_j; tau measures differences across people
#   v_k ~ N(0, omega^2)  puzzle effects (Model B only): every person facing
#                        puzzle k shares v_k
# Model A = person effects only; Model B = person + puzzle effects.
#
# Prior, in lecture notation:  beta ~ N_p(m0, V0),  m0 = 0,
#   V0 = diag(1.5^2, 1^2, 1^2, 0.5^2, 0.5^2),  tau ~ half-N(0, 1),  omega ~ half-N(0, 1).
# Why these values (a weakly informative prior; reasoning on the probability scale):
#   Intercept sd 1.5: centred on 50% adoption, nearly flat on the probability
#     scale (95% prior range ~5% to ~95%). Advice-taking studies find both
#     under-use of advice (Yaniv & Kleinberger, 2000; Bonaccio & Dalal, 2006)
#     and over-use of algorithmic advice (Logg et al., 2019), so the prior
#     does not pick a direction.
#   Binary slopes sd 1: an odds ratio between ~1/7 and ~7 with 95% prior
#     probability -- large but plausible for one event in a behavioural task.
#     A N(0, 1)-type prior on unit-scale logistic coefficients follows
#     Gelman et al. (2008) and the Stan prior-choice recommendations.
#   Likert slopes sd 0.5 per point: a 2-point move (e.g. neutral -> very good)
#     gets the same N(0, 1) scale as a binary contrast; the full 4-point
#     range gets sd 2.
#   tau, omega ~ half-N(0, 1): people (or puzzles) may differ by a few units of
#     log-odds (e.g. 20% vs 80% adoption) but not by 10+ units.
# We do NOT build the prior from Chong et al.'s logistic regression: it used
# these same decisions, so the data would be counted twice. Their estimates
# (self-confidence -1.00 on the 0-1 scale = -0.25 per Likert point; AI
# confidence +0.15) are only a plausibility reference.
m0 <- rep(0, p)
V0 <- diag(c(1.5, 1, 1, 0.5, 0.5)^2)
dimnames(V0) <- list(colnames(X), colnames(X))

# Alternative priors for section 7 (same N(m0, V0) form, as in the lecture):
#   Broader (lecture's exercise): V0 multiplied by 4, same tau/omega prior.
#   Vague: V0 = 10^2 I, tau/omega ~ half-N(0, 10) ("let the data speak").
#   Skeptical: strong shrinkage toward "no effect" (slope sd 0.25 / 0.1).
diag_named <- function(v) {
	M <- diag(v, p)
	dimnames(M) <- list(colnames(X), colnames(X))
	M
}
priors <- list(
	main = list(label = "Weakly informative (main)", V0 = V0, sd_scale = 1),
	broader = list(label = "Broader: 4 x V0 (lecture)", V0 = 4 * V0, sd_scale = 1),
	vague = list(label = "Vague: V0 = 100 I", V0 = diag_named(rep(100, p)), sd_scale = 10),
	skeptical = list(label = "Skeptical (shrink to 0)", V0 = diag_named(c(1.5, 0.25, 0.25, 0.1, 0.1)^2), sd_scale = 1)
)
write.csv(do.call(rbind, lapply(priors, function(P) {
	data.frame(
		prior = P$label, t(setNames(sqrt(diag(P$V0)), paste0("prior_sd_", colnames(X)))),
		tau_and_omega_prior = sprintf("half-N(0, %g)", P$sd_scale)
	)
})), file.path(res_dir, "bayes_prior_specifications.csv"), row.names = FALSE)

# Prior predictive check: adoption probabilities each prior implies for a new
# person on a new puzzle, at the observed predictor values.
prior_pred <- do.call(rbind, lapply(priors, function(P) {
	S0 <- 20000
	beta0 <- MASS::mvrnorm(S0, mu = m0, Sigma = P$V0)
	rows <- sample.int(n, S0, replace = TRUE)
	eta <- rowSums(beta0 * X[rows, ]) + rnorm(S0, 0, abs(rnorm(S0, 0, P$sd_scale))) + rnorm(S0, 0, abs(rnorm(S0, 0, P$sd_scale)))
	data.frame(prior = P$label, prob = plogis(eta))
}))
prior_pred$prior <- factor(prior_pred$prior, levels = sapply(priors, `[[`, "label"))
pp_sum <- aggregate(prob ~ prior, prior_pred, function(v) c(below_1pct = mean(v < 0.01), above_99pct = mean(v > 0.99), between_10_90pct = mean(v > 0.1 & v < 0.9)))
pp_sum <- data.frame(prior = pp_sum$prior, as.data.frame(pp_sum$prob))
print(pp_sum, digits = 3)
write.csv(pp_sum, file.path(res_dir, "bayes_prior_predictive_summary.csv"), row.names = FALSE)
p_priorpred <- ggplot(prior_pred, aes(prob)) +
	geom_histogram(breaks = seq(0, 1, by = 0.025), fill = col_main, color = "white") +
	facet_wrap(~prior, nrow = 1, scales = "free_y") +
	scale_x_continuous(labels = pct, breaks = c(0, 0.5, 1)) +
	labs(
		title = "Prior predictive check: implied probability of adopting the AI suggestion",
		subtitle = "A vague prior is not 'uninformative': it puts most mass on near-0% or near-100% adoption",
		x = "Prior predictive adoption probability (new person, new puzzle, observed predictors)", y = "Prior draws"
	) +
	bayes_theme +
	theme(axis.text.y = element_blank())
save_png(p_priorpred, "bayes_02_prior_predictive.png", width = 11, height = 4)

# =============================================================================
# 3. POSTERIOR COMPUTATION
# =============================================================================
# No conjugate update exists for a logistic likelihood, so we sample the joint
# posterior with Metropolis-within-Gibbs MCMC. One sweep updates, in turn:
#   (a) slopes beta[-1]: one joint random-walk Metropolis step, proposal drawn
#       with MASS::mvrnorm (proposal covariance tuned during warm-up);
#   (b) person intercepts alpha_j = beta0 + u_j: one random-walk step each; given
#       everything else the people are independent, so all J steps are
#       accepted/rejected at once (vectorised);
#   (c) puzzle effects v_k (Model B): same idea, all K at once;
#   (d) beta0, (e) log tau, (f) log omega: one random-walk step each.
# A Metropolis step accepts a proposal with probability
# min(1, posterior(proposal) / posterior(current)). Warm-up draws are
# discarded, as burn-in. With has_person = FALSE the model has no person
# effects (a single pooled intercept).
log1pexp <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))
bern_ll <- function(yv, eta) yv * eta - log1pexp(eta) # Bernoulli log-likelihood on the logit scale

fit_mlogit <- function(X, y, person = NULL, item = NULL, m0, V0, sd_scale = 1,
                       S = 2500, warm = 1500, chains = 4, seed = 1) {
	set.seed(seed)
	p <- ncol(X)
	P0 <- solve(V0)
	lp_beta <- function(b) -0.5 * sum((b - m0) * (P0 %*% (b - m0))) # log N_p(m0, V0) up to a constant
	lp_sd <- function(s) ifelse(s > 0, dnorm(s, 0, sd_scale, log = TRUE), -Inf) # half-normal
	has_person <- !is.null(person)
	has_item <- !is.null(item)
	J <- if (has_person) max(person) else 0
	K <- if (has_item) max(item) else 0
	blk <- if (has_person) seq_len(p)[-1] else seq_len(p) # coefficients moved in step (a)
	glm_fit <- suppressWarnings(glm(y ~ 0 + X, family = binomial))
	V_prop0 <- vcov(glm_fit)[blk, blk, drop = FALSE]
	# Columns of X that are constant within each puzzle (the intercept and the
	# reliability phase). For these, beta_c and the puzzle effects v_k trade off
	# (raising beta_c and lowering every v_k by the same amount leaves the
	# likelihood unchanged), which makes plain one-at-a-time updates mix slowly.
	# Step (g) proposes exactly that joint shift, so only the prior decides it.
	shift_cols <- integer(0)
	if (has_item) {
		const <- apply(X, 2, function(z) all(tapply(z, item, function(w) length(unique(w))) == 1))
		shift_cols <- which(const)
		Xk <- X[match(seq_len(K), item), , drop = FALSE] # value of each column for each puzzle
	}

	one_chain <- function(chain) {
		b <- unname(coef(glm_fit)) + rnorm(p, 0, 0.1)
		tau <- runif(1, 0.5, 1.5)
		omega <- runif(1, 0.3, 1)
		alpha <- if (has_person) b[1] + rnorm(J, 0, tau) else NULL
		v <- if (has_item) rnorm(K, 0, omega) else NULL
		xb <- drop(X %*% b)
		eta <- xb + (if (has_person) alpha[person] - b[1] else 0) + (if (has_item) v[item] else 0)
		ll <- bern_ll(y, eta)
		V_prop <- V_prop0
		sc <- 2.38^2 / max(length(blk), 1)
		step <- list(alpha = rep(0.6, J), v = rep(0.3, K), b0 = 0.15, tau = 0.2, omega = 0.2, shift = rep(0.3, p))
		acc0 <- list(blk = 0, alpha = rep(0, J), v = rep(0, K), b0 = 0, tau = 0, omega = 0, shift = rep(0, p))
		acc <- acc0
		hist_blk <- matrix(NA_real_, warm, max(length(blk), 1))
		out <- list(
			beta = matrix(NA_real_, S, p, dimnames = list(NULL, colnames(X))),
			tau = rep(NA_real_, S), omega = rep(NA_real_, S),
			alpha = if (has_person) matrix(NA_real_, S, J) else NULL,
			v = if (has_item) matrix(NA_real_, S, K) else NULL
		)
		for (it in seq_len(warm + S)) {
			# (a) slopes (all coefficients when there are no person effects)
			if (length(blk) > 0) {
				b_new <- b
				b_new[blk] <- b[blk] + MASS::mvrnorm(1, rep(0, length(blk)), sc * V_prop)
				xb_new <- drop(X %*% b_new)
				eta_new <- eta - xb + xb_new
				if (has_person) eta_new <- eta_new + b[1] - b_new[1] # b0 enters through alpha only
				ll_new <- bern_ll(y, eta_new)
				if (log(runif(1)) < sum(ll_new) - sum(ll) + lp_beta(b_new) - lp_beta(b)) {
					b <- b_new
					xb <- xb_new
					eta <- eta_new
					ll <- ll_new
					acc$blk <- acc$blk + 1
				}
			}
			# (b) person intercepts alpha_j ~ N(beta0, tau^2)
			if (has_person) {
				a_new <- alpha + step$alpha * rnorm(J)
				eta_new <- eta + (a_new - alpha)[person]
				ll_new <- bern_ll(y, eta_new)
				lr <- drop(rowsum(ll_new - ll, person)) + dnorm(a_new, b[1], tau, log = TRUE) - dnorm(alpha, b[1], tau, log = TRUE)
				ok <- log(runif(J)) < lr
				alpha[ok] <- a_new[ok]
				eta[ok[person]] <- eta_new[ok[person]]
				ll[ok[person]] <- ll_new[ok[person]]
				acc$alpha <- acc$alpha + ok
			}
			# (c) puzzle effects v_k ~ N(0, omega^2)
			if (has_item) {
				v_new <- v + step$v * rnorm(K)
				eta_new <- eta + (v_new - v)[item]
				ll_new <- bern_ll(y, eta_new)
				lr <- drop(rowsum(ll_new - ll, item)) + dnorm(v_new, 0, omega, log = TRUE) - dnorm(v, 0, omega, log = TRUE)
				ok <- log(runif(K)) < lr
				v[ok] <- v_new[ok]
				eta[ok[item]] <- eta_new[ok[item]]
				ll[ok[item]] <- ll_new[ok[item]]
				acc$v <- acc$v + ok
			}
			if (has_person) {
				# (d) beta0: depends on the data only through the alpha_j
				b_new <- b
				b_new[1] <- b[1] + step$b0 * rnorm(1)
				lr <- sum(dnorm(alpha, b_new[1], tau, log = TRUE)) - sum(dnorm(alpha, b[1], tau, log = TRUE)) +
					lp_beta(b_new) - lp_beta(b)
				if (log(runif(1)) < lr) {
					xb <- xb + b_new[1] - b[1]
					b <- b_new
					acc$b0 <- acc$b0 + 1
				}
				# (e) tau, random walk on log(tau) (+ log Jacobian)
				t_new <- exp(log(tau) + step$tau * rnorm(1))
				lr <- sum(dnorm(alpha, b[1], t_new, log = TRUE)) - sum(dnorm(alpha, b[1], tau, log = TRUE)) +
					lp_sd(t_new) - lp_sd(tau) + log(t_new) - log(tau)
				if (log(runif(1)) < lr) {
					tau <- t_new
					acc$tau <- acc$tau + 1
				}
			}
			if (has_item) {
				# (f) omega, random walk on log(omega)
				o_new <- exp(log(omega) + step$omega * rnorm(1))
				lr <- sum(dnorm(v, 0, o_new, log = TRUE)) - sum(dnorm(v, 0, omega, log = TRUE)) +
					lp_sd(o_new) - lp_sd(omega) + log(o_new) - log(omega)
				if (log(runif(1)) < lr) {
					omega <- o_new
					acc$omega <- acc$omega + 1
				}
			}
			# (g) joint shift for puzzle-constant columns: beta_c + delta, v_k - delta * x_kc
			#     (and alpha_j + delta when c is the intercept); the linear predictor
			#     eta is unchanged, so the acceptance ratio involves only the priors.
			for (c in shift_cols) {
				dlt <- step$shift[c] * rnorm(1)
				b_new <- b
				b_new[c] <- b[c] + dlt
				v_new <- v - dlt * Xk[, c]
				lr <- lp_beta(b_new) - lp_beta(b) + sum(dnorm(v_new, 0, omega, log = TRUE)) - sum(dnorm(v, 0, omega, log = TRUE))
				if (log(runif(1)) < lr) {
					b <- b_new
					v <- v_new
					xb <- xb + dlt * X[, c]
					if (has_person && c == 1) alpha <- alpha + dlt
					acc$shift[c] <- acc$shift[c] + 1
				}
			}
			if (it <= warm) {
				# tune step sizes toward standard acceptance rates every 50 sweeps
				if (length(blk) > 0) hist_blk[it, ] <- b[blk]
				if (it %% 50 == 0) {
					if (length(blk) > 0) sc <- sc * exp(acc$blk / 50 - 0.25)
					step$alpha <- step$alpha * exp(acc$alpha / 50 - 0.44)
					step$v <- step$v * exp(acc$v / 50 - 0.44)
					step$b0 <- step$b0 * exp(acc$b0 / 50 - 0.44)
					step$tau <- step$tau * exp(acc$tau / 50 - 0.44)
					step$omega <- step$omega * exp(acc$omega / 50 - 0.44)
					step$shift <- step$shift * exp(acc$shift / 50 - 0.44)
					acc <- acc0
					if (length(blk) > 0 && it >= 400 && it %% 200 == 0) {
						V_prop <- cov(hist_blk[floor(it / 2):it, , drop = FALSE]) + diag(1e-6, length(blk))
						sc <- 2.38^2 / length(blk)
					}
				}
			} else {
				s <- it - warm
				out$beta[s, ] <- b
				if (has_person) {
					out$tau[s] <- tau
					out$alpha[s, ] <- alpha
				}
				if (has_item) {
					out$omega[s] <- omega
					out$v[s, ] <- v
				}
			}
		}
		out
	}
	ch <- lapply(seq_len(chains), one_chain)
	list(
		beta = do.call(rbind, lapply(ch, `[[`, "beta")),
		tau = if (has_person) unlist(lapply(ch, `[[`, "tau")) else NULL,
		omega = if (has_item) unlist(lapply(ch, `[[`, "omega")) else NULL,
		alpha = if (has_person) do.call(rbind, lapply(ch, `[[`, "alpha")) else NULL,
		v = if (has_item) do.call(rbind, lapply(ch, `[[`, "v")) else NULL,
		chain = rep(seq_len(chains), each = S), S = S, chains = chains
	)
}

# Linear predictor for chosen draws and rows (person/puzzle effects included).
eta_draws <- function(fit, X, person, item, draws, rows = seq_len(nrow(X))) {
	e <- fit$beta[draws, , drop = FALSE] %*% t(X[rows, , drop = FALSE])
	if (!is.null(fit$alpha)) e <- e - fit$beta[draws, 1] + fit$alpha[draws, person[rows], drop = FALSE]
	if (!is.null(fit$v)) e <- e + fit$v[draws, item[rows], drop = FALSE]
	e
}
param_draws <- function(fit) cbind(fit$beta, tau = fit$tau, omega = fit$omega)

# MCMC diagnostics (BDA3 ch. 11): split R-hat (want < 1.01) and effective
# sample size (ESS; want several hundred or more).
split_rhat <- function(x, chain) {
	m <- do.call(cbind, split(x, chain))
	h <- floor(nrow(m) / 2)
	m <- cbind(m[1:h, , drop = FALSE], m[(h + 1):(2 * h), , drop = FALSE])
	W <- mean(apply(m, 2, var))
	B <- h * var(colMeans(m))
	sqrt(((h - 1) / h * W + B / h) / W)
}
ess <- function(x, chain) {
	m <- do.call(cbind, split(x, chain))
	nn <- nrow(m)
	W <- mean(apply(m, 2, var))
	varp <- (nn - 1) / nn * W + var(colMeans(m))
	rho <- numeric(0)
	for (t in 1:(nn - 1)) {
		rho[t] <- 1 - mean(colMeans((m[(t + 1):nn, , drop = FALSE] - m[1:(nn - t), , drop = FALSE])^2)) / (2 * varp)
		if (t %% 2 == 0 && rho[t - 1] + rho[t] < 0) {
			rho <- rho[1:(t - 2)]
			break
		}
	}
	ncol(m) * nn / (1 + 2 * sum(rho))
}
diagnose <- function(fit) {
	D <- param_draws(fit)
	data.frame(
		parameter = colnames(D),
		rhat = apply(D, 2, split_rhat, chain = fit$chain),
		ess = apply(D, 2, ess, chain = fit$chain), row.names = NULL
	)
}
summarise_fit <- function(fit) {
	D <- param_draws(fit)
	q <- t(apply(D, 2, quantile, c(.025, .5, .975))) # as in the lecture
	out <- data.frame(
		parameter = colnames(D), mean = colMeans(D), q2.5 = q[, 1], q50 = q[, 2], q97.5 = q[, 3],
		prob_positive = colMeans(D > 0), row.names = NULL
	)
	slope <- out$parameter %in% colnames(X)[-1]
	out$odds_ratio_q50 <- ifelse(slope, exp(out$q50), NA)
	out$odds_ratio_q2.5 <- ifelse(slope, exp(out$q2.5), NA)
	out$odds_ratio_q97.5 <- ifelse(slope, exp(out$q97.5), NA)
	out$label <- coef_labels[out$parameter]
	out
}

model_names <- c(A = "A: person effects", B = "B: person + puzzle effects")
cat("\nFitting Model A (person effects) and Model B (person + puzzle effects), 4 chains x 5,000 draws ...\n")
fits <- list(
	A = fit_mlogit(X, y, person = person, m0 = m0, V0 = V0, S = 5000, warm = 2500, seed = 425),
	B = fit_mlogit(X, y, person = person, item = item, m0 = m0, V0 = V0, S = 5000, warm = 2500, seed = 426)
)
diag_tab <- do.call(rbind, lapply(names(fits), function(m) data.frame(model = model_names[[m]], diagnose(fits[[m]]))))
print(diag_tab, digits = 3)
if (any(diag_tab$rhat > 1.01)) warning("Some R-hat values exceed 1.01: run longer chains.")
write.csv(diag_tab, file.path(res_dir, "bayes_mcmc_diagnostics.csv"), row.names = FALSE)

post_tab <- do.call(rbind, lapply(names(fits), function(m) data.frame(model = model_names[[m]], summarise_fit(fits[[m]]))))
for (m in names(fits)) {
	cat("\n", model_names[[m]], "\n")
	print(round(t(apply(param_draws(fits[[m]]), 2, quantile, c(.025, .5, .975))), 3))
}
write.csv(post_tab, file.path(res_dir, "bayes_posterior_coefficients_both_models.csv"), row.names = FALSE)

# Trace plots for the larger model (overlapping "fuzzy caterpillars" = good mixing).
DB <- param_draws(fits$B)
trace_df <- data.frame(
	parameter = rep(colnames(DB), each = nrow(DB)), value = as.vector(DB),
	chain = factor(rep(fits$B$chain, ncol(DB))), iter = rep(rep(seq_len(fits$B$S), fits$B$chains), ncol(DB))
)
p_trace <- ggplot(trace_df, aes(iter, value, color = chain)) +
	geom_line(linewidth = 0.15, alpha = 0.7) +
	facet_wrap(~parameter, scales = "free_y", ncol = 2) +
	scale_color_manual(values = c(col_main, col_accent, "#5B8E3E", "#7A4E9C")) +
	labs(title = "MCMC trace plots, Model B (post warm-up)", x = "Iteration", y = NULL) +
	bayes_theme
save_png(p_trace, "bayes_03_traceplots.png", width = 9, height = 8)

or_df <- post_tab[post_tab$parameter %in% colnames(X)[-1], ]
or_df$label <- factor(or_df$label, levels = rev(coef_labels[colnames(X)[-1]]))
p_or <- ggplot(or_df, aes(odds_ratio_q50, label, color = model)) +
	geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
	geom_errorbar(aes(xmin = odds_ratio_q2.5, xmax = odds_ratio_q97.5), width = 0.2, orientation = "y", linewidth = 0.9,
		position = position_dodge(width = 0.5)
	) +
	geom_point(size = 2.8, position = position_dodge(width = 0.5)) +
	scale_x_log10() +
	scale_color_manual(values = model_cols) +
	labs(
		title = "Posterior odds ratios for adopting the AI suggestion on puzzle t",
		subtitle = "Posterior median and 95% credible interval",
		x = "Odds ratio (log scale; 1 = no association)", y = NULL, color = NULL
	) +
	bayes_theme +
	theme(legend.position = "bottom")
save_png(p_or, "bayes_04_odds_ratios_both_models.png", width = 9, height = 5)

# =============================================================================
# 4. MEAN RESPONSE vs NEW-OBSERVATION PREDICTION
# =============================================================================
# Logistic analogue of the lecture's x_* calculation:
#   Mean response   mu_star = logistic(x_*' beta): adoption probability for a
#                   TYPICAL person (u = 0) on a TYPICAL puzzle (v = 0).
#   New observation: a NEW person (u ~ N(0, tau^2)) on a NEW puzzle
#                   (v ~ N(0, omega^2), Model B only); its probability p_star,
#                   then the decision y_star ~ Bernoulli(p_star).
# x_*: previous puzzle in the 80% phase, positive feedback, neutral confidence.
xstar <- c(Intercept = 1, Reliability_high = 0.5, Feedback_pos = 0.5, SelfConf = 0, AIConf = 0)
mvn_list <- lapply(names(fits), function(m) {
	f <- fits[[m]]
	S <- nrow(f$beta)
	lin <- drop(f$beta %*% xstar)
	mu_star <- plogis(lin)
	p_star <- plogis(lin + rnorm(S, 0, f$tau) + (if (!is.null(f$omega)) rnorm(S, 0, f$omega) else 0))
	y_star <- rbinom(S, 1, p_star)
	list(
		table = data.frame(
			model = model_names[[m]],
			quantity = c("mean_response (typical person, typical puzzle)", "new_observation probability", "new_observation P(y_star = 1)"),
			q2.5 = c(quantile(mu_star, .025), quantile(p_star, .025), NA),
			q50 = c(median(mu_star), median(p_star), mean(y_star)),
			q97.5 = c(quantile(mu_star, .975), quantile(p_star, .975), NA)
		),
		draws = rbind(
			data.frame(model = model_names[[m]], type = "Mean response", prob = mu_star),
			data.frame(model = model_names[[m]], type = "New observation", prob = p_star)
		)
	)
})
mvn_tab <- do.call(rbind, lapply(mvn_list, `[[`, "table"))
print(mvn_tab, digits = 3)
write.csv(mvn_tab, file.path(res_dir, "bayes_mean_vs_new_observation.csv"), row.names = FALSE)
mvn_draws <- do.call(rbind, lapply(mvn_list, `[[`, "draws"))
mvn_q <- aggregate(prob ~ model + type, mvn_draws, quantile, c(.025, .975))
mvn_q <- data.frame(model = rep(mvn_q$model, 2), type = rep(mvn_q$type, 2), q = c(mvn_q$prob[, 1], mvn_q$prob[, 2]))
p_mvn <- ggplot(mvn_draws, aes(prob)) +
	geom_histogram(bins = 60, fill = col_main, color = "white") +
	geom_vline(data = mvn_q, aes(xintercept = q), color = col_ref, linetype = "dashed", linewidth = 0.9) +
	facet_grid(model ~ type, scales = "free_y") +
	scale_x_continuous(labels = pct) +
	coord_cartesian(xlim = c(0, 1)) +
	labs(
		title = "Mean response vs new-observation prediction",
		subtitle = "Previous puzzle in the 80% phase, positive feedback, neutral self- and AI confidence; dashed = 95% interval",
		x = "Probability of adopting the AI suggestion", y = "Posterior draws"
	) +
	bayes_theme +
	theme(axis.text.y = element_blank())
save_png(p_mvn, "bayes_05_mean_vs_new_observation.png", width = 10, height = 6)

# =============================================================================
# 5. CHECK THE FITTED MODEL
# =============================================================================
# Posterior predictive check, as in the html: for each draw s, simulate a
# replicated dataset y_rep from the SAME draw, and compute a discrepancy on the
# observed and on the replicated data.
#   T1(y, theta) = max over the 58 puzzle items of |observed adoption rate -
#                  model mean probability|  (parameter-dependent, like the
#                  html's max absolute residual; targets puzzle-level misfit)
#   T2(y)        = SD of the 100 person adoption rates (between-person differences)
# p_B = mean(Trep >= Tobs); values near 0 or 1 flag misfit.
Scheck <- 2000
item_rate <- function(v) as.numeric(tapply(v, item, mean))
person_sd <- function(v) sd(tapply(v, person, mean))
ppc <- lapply(names(fits), function(m) {
	f <- fits[[m]]
	draws <- round(seq(1, nrow(f$beta), length.out = Scheck))
	Tobs <- Trep <- T2rep <- numeric(Scheck)
	rep_item <- matrix(NA_real_, Scheck, K)
	p_mean <- numeric(n)
	for (s in seq_len(Scheck)) {
		prob <- plogis(drop(eta_draws(f, X, person, item, draws[s])))
		yrep <- rbinom(n, 1, prob)
		fit_item <- item_rate(prob)
		Tobs[s] <- max(abs(item_rate(y) - fit_item))
		Trep[s] <- max(abs(item_rate(yrep) - fit_item))
		T2rep[s] <- person_sd(yrep)
		rep_item[s, ] <- item_rate(yrep)
		p_mean <- p_mean + prob / Scheck
	}
	list(Tobs = Tobs, Trep = Trep, T2rep = T2rep, rep_item = rep_item, p_mean = p_mean)
})
names(ppc) <- names(fits)
ppc_tab <- do.call(rbind, lapply(names(ppc), function(m) {
	data.frame(
		model = model_names[[m]],
		discrepancy = c("T1: max puzzle-level residual", "T2: SD of person adoption rates"),
		observed_mean = c(mean(ppc[[m]]$Tobs), person_sd(y)),
		replicated_mean = c(mean(ppc[[m]]$Trep), mean(ppc[[m]]$T2rep)),
		p_B = c(mean(ppc[[m]]$Trep >= ppc[[m]]$Tobs), mean(ppc[[m]]$T2rep >= person_sd(y)))
	)
}))
print(ppc_tab, digits = 3)
write.csv(ppc_tab, file.path(res_dir, "bayes_ppc_discrepancies.csv"), row.names = FALSE)

# Figure: adoption over time per condition, observed vs 90% posterior predictive band.
traj <- do.call(rbind, lapply(names(ppc), function(m) {
	data.frame(
		model = model_names[[m]], item_info[c("condition", "main_trial")],
		observed = item_rate(y),
		lo = apply(ppc[[m]]$rep_item, 2, quantile, .05),
		med = apply(ppc[[m]]$rep_item, 2, median),
		hi = apply(ppc[[m]]$rep_item, 2, quantile, .95), row.names = NULL
	)
}))
traj$condition_label <- factor(traj$condition, levels = 1:2, labels = c("High-to-low (80% to 20%)", "Low-to-high (20% to 80%)"))
cover <- aggregate(cbind(inside = observed >= lo & observed <= hi) ~ model, traj, mean)
traj$model_label <- paste0(traj$model, " (", round(100 * cover$inside[match(traj$model, cover$model)]), "% of points inside band)")
write.csv(traj, file.path(res_dir, "bayes_ppc_adoption_by_puzzle.csv"), row.names = FALSE)
p_traj <- ggplot(traj, aes(main_trial)) +
	geom_vline(xintercept = 20.5, linetype = "dashed", color = "grey45") +
	geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_main, alpha = 0.2) +
	geom_line(aes(y = med), color = col_main) +
	geom_point(aes(y = observed), color = col_accent, size = 1.6) +
	facet_grid(model_label ~ condition_label) +
	scale_y_continuous(labels = pct, limits = c(0, 1)) +
	labs(
		title = "Adoption over time: observed (points) vs posterior predictive 90% band",
		subtitle = "Dashed line = AI accuracy switch after puzzle 20",
		x = "Main-task puzzle", y = "Adoption rate"
	) +
	bayes_theme +
	theme(strip.text.y = element_text(size = 8))
save_png(p_traj, "bayes_06_ppc_adoption_over_time.png", width = 11, height = 7)

# Figure: paired discrepancy plot (html style) + binned residuals for both models.
pair_df <- do.call(rbind, lapply(names(ppc), function(m) data.frame(model = model_names[[m]], Tobs = ppc[[m]]$Tobs, Trep = ppc[[m]]$Trep)))
pB_lab <- aggregate(cbind(pB = Trep >= Tobs) ~ model, pair_df, mean)
p_pair <- ggplot(pair_df, aes(Tobs, Trep)) +
	geom_point(alpha = 0.25, size = 0.6, color = col_main) +
	geom_abline(intercept = 0, slope = 1, color = col_ref, linetype = "dashed") +
	geom_text(data = pB_lab, aes(x = -Inf, y = Inf, label = sprintf("p_B = %.3f", pB)), hjust = -0.2, vjust = 1.5, inherit.aes = FALSE) +
	facet_wrap(~model, nrow = 1) +
	labs(title = "T1: max puzzle-level residual, paired by draw", x = "Observed discrepancy", y = "Replicated discrepancy") +
	bayes_theme
binres <- do.call(rbind, lapply(names(ppc), function(m) {
	ph <- ppc[[m]]$p_mean
	bins <- cut(ph, breaks = unique(quantile(ph, seq(0, 1, length.out = 41))), include.lowest = TRUE)
	data.frame(
		model = model_names[[m]], p_hat = as.numeric(tapply(ph, bins, mean)), resid = as.numeric(tapply(y - ph, bins, mean)),
		bound = as.numeric(2 * sqrt(tapply(ph * (1 - ph), bins, mean) / tapply(ph, bins, length)))
	)
}))
p_binres <- ggplot(binres, aes(p_hat, resid)) +
	geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
	geom_line(aes(y = bound), color = col_ref) +
	geom_line(aes(y = -bound), color = col_ref) +
	geom_point(color = col_main, size = 1.6) +
	facet_wrap(~model, nrow = 1) +
	scale_x_continuous(labels = pct) +
	labs(title = "Binned residuals (+/- 2 SE bounds)", x = "Fitted adoption probability", y = "Mean residual") +
	bayes_theme
save_png(p_pair / p_binres, "bayes_07_model_checks.png", width = 10, height = 8)

# =============================================================================
# 6. COMPARE PREDICTIVE MODELS USING HELD-OUT DATA
# =============================================================================
# The html used one fixed split and recommended proper cross-validation for a
# real project, so we use 5-fold cross-validation. Each person's decisions are
# spread over the 5 folds, so the task is "predict a held-out decision of a
# person (and puzzle) seen in training". Scores on held-out decisions:
#   ELPD  = sum_i log( mean_s P(y_i | theta^(s)) )  -- higher is better
#   Brier = mean (y_i - P(adopt))^2                 -- lower is better (like RMSE)
#   accuracy at a 0.5 cut-off.
K_folds <- 5
fold <- integer(n)
for (j in seq_len(J)) {
	rows <- which(person == j)
	fold[rows] <- sample(rep(seq_len(K_folds), length.out = length(rows)))
}
cv_score <- function(cols, use_person = TRUE, use_item = FALSE, V0_use = V0, sd_scale = 1, seed = 1) {
	lpd <- phat <- numeric(n)
	Xc <- X[, cols, drop = FALSE]
	for (k in seq_len(K_folds)) {
		train <- fold != k
		test <- fold == k
		f <- fit_mlogit(Xc[train, , drop = FALSE], y[train],
			person = if (use_person) person[train] else NULL, item = if (use_item) item[train] else NULL,
			m0 = m0[seq_along(cols)], V0 = V0_use[cols, cols, drop = FALSE], sd_scale = sd_scale,
			S = 1500, warm = 1000, chains = 2, seed = seed * 100 + k
		)
		prob <- plogis(eta_draws(f, Xc, person, item, seq_len(nrow(f$beta)), which(test)))
		lik <- prob^matrix(y[test], nrow(prob), sum(test), byrow = TRUE) * (1 - prob)^matrix(1 - y[test], nrow(prob), sum(test), byrow = TRUE)
		lpd[test] <- log(colMeans(lik))
		phat[test] <- colMeans(prob)
	}
	list(lpd = lpd, phat = phat)
}
cv_table <- function(cv_list) {
	elpd <- sapply(cv_list, function(r) sum(r$lpd))
	best <- which.max(elpd)
	data.frame(
		model = names(cv_list), elpd = elpd, elpd_diff_vs_best = elpd - elpd[best],
		se_diff = sapply(cv_list, function(r) sqrt(n * var(r$lpd - cv_list[[best]]$lpd))),
		brier = sapply(cv_list, function(r) mean((y - r$phat)^2)),
		accuracy = sapply(cv_list, function(r) mean((r$phat > 0.5) == y)), row.names = NULL
	)
}
cv_plot <- function(tab, title, file) {
	tab$model <- factor(tab$model, levels = rev(tab$model))
	g <- ggplot(tab, aes(elpd_diff_vs_best, model)) +
		geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
		geom_errorbar(aes(xmin = elpd_diff_vs_best - 2 * se_diff, xmax = elpd_diff_vs_best + 2 * se_diff), width = 0.15, orientation = "y", color = col_main) +
		geom_point(size = 3, color = col_main) +
		scale_x_continuous(expand = expansion(mult = 0.25)) +
		geom_text(aes(label = sprintf("ELPD diff %.1f | Brier %.3f | acc %.1f%%", elpd_diff_vs_best, brier, 100 * accuracy)), vjust = -1.1, size = 3.2) +
		labs(title = title, subtitle = "5-fold CV; difference in expected log predictive density vs best model (+/- 2 SE)", x = "ELPD difference (higher is better; 0 = best)", y = NULL) +
		bayes_theme
	save_png(g, file, width = 10, height = 1.2 + 0.7 * nrow(tab))
}

# 6a. Is the puzzle random effect worth it?  Rule of parsimony: keep the
#     simpler Model A unless Model B predicts held-out decisions clearly better,
#     i.e. its ELPD gain is > 4 AND > 2 standard errors of the difference
#     (a difference below ~4 is treated as negligible; Sivula, Magnusson &
#     Vehtari, 2022).
cat("\nCross-validating Model A vs Model B ...\n")
cv_re <- list(
	"A: person effects" = cv_score(colnames(X), use_item = FALSE, seed = 1),
	"B: person + puzzle effects" = cv_score(colnames(X), use_item = TRUE, seed = 2)
)
gain <- sum(cv_re[[2]]$lpd - cv_re[[1]]$lpd)
gain_se <- sqrt(n * var(cv_re[[2]]$lpd - cv_re[[1]]$lpd))
use_item <- gain > 4 && gain > 2 * gain_se
final <- if (use_item) "B" else "A"
re_tab <- cv_table(cv_re)
re_tab$elpd_gain_B_minus_A <- gain
re_tab$se_gain <- gain_se
re_tab$retained <- re_tab$model == model_names[[final]]
print(re_tab, digits = 4)
cat(sprintf(
	"ELPD gain of B over A = %.1f (SE %.1f). Retained model: %s\n", gain, gain_se, model_names[[final]]
))
write.csv(re_tab, file.path(res_dir, "bayes_cv_random_effect_selection.csv"), row.names = FALSE)
cv_plot(re_tab, sprintf("Is the puzzle random effect worth it? Retained: %s", model_names[[final]]), "bayes_08_cv_puzzle_effect.png")

# 6b. Which predictors matter? Compare predictor sets under the retained structure.
cat("\nCross-validating predictor sets under the retained model ...\n")
cv_models <- list(
	"M0: random effects only" = cv_score("Intercept", use_item = use_item, seed = 3),
	"M1: AI performance (reliability + feedback)" = cv_score(c("Intercept", "Reliability_high", "Feedback_pos"), use_item = use_item, seed = 4),
	"M2: confidence (self + AI)" = cv_score(c("Intercept", "SelfConf", "AIConf"), use_item = use_item, seed = 5),
	"M3: full model (proposed)" = cv_re[[model_names[[final]]]],
	"M4: full model, no person effects" = cv_score(colnames(X), use_person = FALSE, use_item = use_item, seed = 6)
)
cv_tab <- cv_table(cv_models)
print(cv_tab, digits = 4)
write.csv(cv_tab, file.path(res_dir, "bayes_cv_predictor_sets.csv"), row.names = FALSE)
cv_plot(cv_tab, "Which predictors improve held-out prediction?", "bayes_09_cv_predictor_sets.png")

# Final (retained) model: coefficient table and the key interpretation figure.
fit_final <- fits[[final]]
post_final <- summarise_fit(fit_final)
post_final$model <- model_names[[final]]
print(post_final[, c("parameter", "mean", "q2.5", "q97.5", "prob_positive", "odds_ratio_q50")], digits = 3)
write.csv(post_final, file.path(res_dir, "bayes_final_model_coefficients.csv"), row.names = FALSE)

grid <- expand.grid(self = 1:5, fb = c(-0.5, 0.5), rel = c(-0.5, 0.5))
scen <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
	x <- c(1, grid$rel[i], grid$fb[i], grid$self[i] - 3, 0)
	mu <- plogis(drop(fit_final$beta %*% x))
	data.frame(grid[i, ], q2.5 = quantile(mu, .025), q50 = median(mu), q97.5 = quantile(mu, .975), row.names = NULL)
}))
scen$reliability <- ifelse(scen$rel > 0, "Previous puzzle in 80% phase", "Previous puzzle in 20% phase")
scen$feedback <- ifelse(scen$fb > 0, "positive", "negative")
write.csv(scen, file.path(res_dir, "bayes_final_predicted_adoption.csv"), row.names = FALSE)
p_scen <- ggplot(scen, aes(self, q50, color = feedback, fill = feedback)) +
	geom_ribbon(aes(ymin = q2.5, ymax = q97.5), alpha = 0.18, color = NA) +
	geom_line(linewidth = 0.9) +
	geom_point(size = 2) +
	facet_wrap(~reliability) +
	scale_color_manual(values = c(negative = col_accent, positive = col_main)) +
	scale_fill_manual(values = c(negative = col_accent, positive = col_main)) +
	scale_y_continuous(labels = pct, limits = c(0, 1)) +
	likert_axis +
	labs(
		title = sprintf("Posterior adoption probability, typical person (%s)", model_names[[final]]),
		subtitle = "Line = posterior median, band = 95% credible interval; confidence in AI held at neutral",
		x = "Self-confidence reported after puzzle t-1", y = "P(adopt AI suggestion on puzzle t)",
		color = "Feedback at t-1", fill = "Feedback at t-1"
	) +
	bayes_theme +
	theme(panel.spacing = unit(2.5, "lines"))
save_png(p_scen, "bayes_10_final_predicted_adoption.png", width = 10, height = 5)

# Puzzle effects from Model B, against whether the AI was right on that puzzle.
vB <- data.frame(item_info,
	v_mean = colMeans(fits$B$v), v_lo = apply(fits$B$v, 2, quantile, .025), v_hi = apply(fits$B$v, 2, quantile, .975),
	row.names = NULL
)
vB$ai_label <- ifelse(vB$ai_correct == 1, "AI suggestion correct on this puzzle", "AI suggestion wrong on this puzzle")
write.csv(vB, file.path(res_dir, "bayes_puzzle_effects_modelB.csv"), row.names = FALSE)
print(aggregate(v_mean ~ ai_label, vB, mean), digits = 3)
p_v <- ggplot(vB, aes(main_trial, v_mean, color = ai_label)) +
	geom_hline(yintercept = 0, color = "grey45") +
	geom_vline(xintercept = 20.5, linetype = "dashed", color = "grey45") +
	geom_pointrange(aes(ymin = v_lo, ymax = v_hi), size = 0.3) +
	facet_wrap(~ factor(condition, 1:2, c("High-to-low (80% to 20%)", "Low-to-high (20% to 80%)"))) +
	scale_color_manual(values = c(col_main, col_accent)) +
	labs(
		title = "Puzzle effects v_k (Model B): which puzzles pulled adoption up or down",
		subtitle = "Posterior mean and 95% interval on the log-odds scale",
		x = "Main-task puzzle", y = "Puzzle effect (log-odds)", color = NULL
	) +
	bayes_theme +
	theme(legend.position = "bottom")
save_png(p_v, "bayes_11_puzzle_effects.png", width = 10, height = 5)

# =============================================================================
# 7. PRIOR SENSITIVITY AND WHAT TO REPORT
# =============================================================================
# Refit the retained model under each prior, then compare (i) posterior
# locations and intervals (as in the html: cbind(original, broader)) and
# (ii) held-out predictive performance on the same folds.
cat("\nPrior sensitivity ...\n")
fits_prior <- list(main = fit_final)
cv_priors <- list(cv_re[[model_names[[final]]]])
names(cv_priors) <- priors$main$label
for (nm in setdiff(names(priors), "main")) {
	cat("  ", priors[[nm]]$label, "\n")
	fits_prior[[nm]] <- fit_mlogit(X, y,
		person = person, item = if (use_item) item else NULL, m0 = m0, V0 = priors[[nm]]$V0,
		sd_scale = priors[[nm]]$sd_scale, S = 5000, warm = 2500, seed = 425
	)
	cv_priors[[priors[[nm]]$label]] <- cv_score(colnames(X),
		use_item = use_item, V0_use = priors[[nm]]$V0,
		sd_scale = priors[[nm]]$sd_scale, seed = 7
	)
}
print(round(sapply(fits_prior, function(f) colMeans(param_draws(f))), 3)) # posterior means, one column per prior
sens <- do.call(rbind, lapply(names(fits_prior), function(nm) {
	data.frame(prior = priors[[nm]]$label, summarise_fit(fits_prior[[nm]]), max_rhat = max(diagnose(fits_prior[[nm]])$rhat))
}))
write.csv(sens, file.path(res_dir, "bayes_prior_sensitivity_posteriors.csv"), row.names = FALSE)
cv_prior_tab <- cv_table(cv_priors)
names(cv_prior_tab)[1] <- "prior"
print(cv_prior_tab, digits = 4)
write.csv(cv_prior_tab, file.path(res_dir, "bayes_prior_sensitivity_cv.csv"), row.names = FALSE)

sens_plot <- sens[sens$parameter != "Intercept", ]
sens_plot$label <- factor(sens_plot$label, levels = rev(unique(sens_plot$label)))
sens_plot$prior <- factor(sens_plot$prior, levels = sapply(priors, `[[`, "label"))
p_sens <- ggplot(sens_plot, aes(q50, label, color = prior)) +
	geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
	geom_errorbar(aes(xmin = q2.5, xmax = q97.5), width = 0.2, orientation = "y", position = position_dodge(width = 0.6)) +
	geom_point(size = 2.2, position = position_dodge(width = 0.6)) +
	scale_color_manual(values = c(col_main, "#5B8E3E", col_accent, "#7A4E9C")) +
	labs(
		title = sprintf("Prior sensitivity, %s", model_names[[final]]),
		subtitle = sprintf("Posterior medians and 95%% CrIs; held-out ELPD range across priors: %.1f (< 4 = negligible)", diff(range(cv_prior_tab$elpd))),
		x = "Posterior value (log odds ratio; tau/omega = SD)", y = NULL, color = "Prior"
	) +
	bayes_theme +
	theme(legend.position = "bottom") +
	guides(color = guide_legend(nrow = 2))
save_png(p_sens, "bayes_12_prior_sensitivity.png", width = 10, height = 6)

# =============================================================================
# Optional cross-check: the same final model in brms (Stan's NUTS sampler).
# If our hand-written sampler is right, posterior summaries should agree to
# within Monte Carlo error.
# =============================================================================
if (RUN_BRMS_CHECK && requireNamespace("brms", quietly = TRUE)) {
	cat("\nbrms cross-check (compiles a Stan model; takes a few minutes) ...\n")
	res <- tryCatch({
		bd <- data.frame(adopted = y, X[, -1], person = factor(person), item = factor(item))
		form <- if (use_item) {
			adopted ~ 0 + Intercept + Reliability_high + Feedback_pos + SelfConf + AIConf + (1 | person) + (1 | item)
		} else {
			adopted ~ 0 + Intercept + Reliability_high + Feedback_pos + SelfConf + AIConf + (1 | person)
		}
		pri <- c(
			brms::prior(normal(0, 1.5), class = b, coef = Intercept),
			brms::prior(normal(0, 1), class = b, coef = Reliability_high),
			brms::prior(normal(0, 1), class = b, coef = Feedback_pos),
			brms::prior(normal(0, 0.5), class = b, coef = SelfConf),
			brms::prior(normal(0, 0.5), class = b, coef = AIConf),
			brms::prior(normal(0, 1), class = sd) # half-normal: sd is bounded below at 0
		)
		bf <- brms::brm(form, data = bd, family = brms::bernoulli(), prior = pri,
			chains = 4, iter = 2000, cores = 1, seed = 425, refresh = 0,
			backend = if (requireNamespace("cmdstanr", quietly = TRUE)) "cmdstanr" else "rstan"
		)
		fe <- brms::fixef(bf)
		vc <- brms::VarCorr(bf)
		brms_tab <- data.frame(
			parameter = c(rownames(fe), "tau", if (use_item) "omega"),
			brms_mean = c(fe[, "Estimate"], vc$person$sd[1, "Estimate"], if (use_item) vc$item$sd[1, "Estimate"]),
			brms_q2.5 = c(fe[, "Q2.5"], vc$person$sd[1, "Q2.5"], if (use_item) vc$item$sd[1, "Q2.5"]),
			brms_q97.5 = c(fe[, "Q97.5"], vc$person$sd[1, "Q97.5"], if (use_item) vc$item$sd[1, "Q97.5"])
		)
		chk <- merge(post_final[, c("parameter", "mean", "q2.5", "q97.5")], brms_tab, by = "parameter", sort = FALSE)
		print(chk, digits = 3)
		write.csv(chk, file.path(res_dir, "bayes_check_vs_brms.csv"), row.names = FALSE)
		TRUE
	}, error = function(e) {
		message("brms cross-check skipped: ", conditionMessage(e))
		FALSE
	})
}

cat("\nDone. Retained model:", model_names[[final]], "\nFigures in", fig_dir, "and tables in", res_dir, "\n")
