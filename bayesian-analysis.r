# STAT 425 Final Project: Bayesian multilevel logistic regression
if (!requireNamespace("MASS", quietly = TRUE)) stop("Install the recommended R package MASS")

set.seed(42512)
fig_dir <- "Figures"
res_dir <- "Results"
dir.create(fig_dir, showWarnings = FALSE)
dir.create(res_dir, showWarnings = FALSE)
invisible(file.remove(list.files(fig_dir, "^bayes_.*\\.png$", full.names = TRUE)))
invisible(file.remove(list.files(res_dir, "^bayes_.*\\.csv$", full.names = TRUE)))

# Plot style shared by every figure.
bayes_theme <- theme_minimal(base_size = 12) +
	theme(plot.background = element_rect(fill = "white", color = NA), panel.grid.minor = element_blank())
col_main <- "#176B87"
col_accent <- "#D9822B"
save_png <- function(plot, name, width = 8, height = 5) {
	ggsave(file.path(fig_dir, name), plot, width = width, height = height, dpi = 300)
}
pct <- function(x) paste0(round(100 * x), "%")

# =============================================================================
# 1. DATA
# =============================================================================

# Read the data; a person is condition x participant_id because ids restart in each condition.
d <- read.csv(file.path("Data", "cleaned_decisions.csv"), stringsAsFactors = FALSE)
# The data contain 50 participants in each condition and 33 recorded decisions
# per participant-condition file (3 practice and 30 main-task puzzles).
#
# Workflow:
#   1. Prepare lagged predictors and model the data.
#   2. Specify weakly informative priors and check prior predictions.
#   3. Fit person-effect and person-plus-puzzle-effect models.
#   5. Check posterior predictive performance.
#   6. Compare models using held-out decisions.
#   7. Conduct prior sensitivity analysis and report the retained model.
#
# Run from the project root after data-cleaning.r:
#   Rscript bayesian-analysis.r
#
d <- d[order(d$condition, d$participant_id, d$trial_index), ]
d$person_key <- paste(d$condition, d$participant_id, sep = "_")

# Take each predictor from the previous puzzle of the same person (lag 1).
prev <- seq_len(nrow(d)) - 1L
prev[d$trial_index == 1L] <- NA
d$prev_phase <- d$accuracy_phase[prev]
d$prev_feedback <- d$feedback2[prev]
d$prev_selfconf <- d$selfconf[prev]
d$prev_aiconf <- d$aiconf[prev]

# Keep main puzzles 2-30 (main puzzle 1 follows a practice puzzle with no reliability phase).
an <- d[!d$practice & d$main_trial >= 2, ]
person <- as.integer(factor(an$person_key, levels = unique(an$person_key)))

# A puzzle item is puzzle x condition: the AI is consistently right or wrong on it within a condition.
an$item_key <- paste(an$condition, an$main_trial, sep = "_")
item <- as.integer(factor(an$item_key, levels = unique(an$item_key[order(an$condition, an$main_trial)])))
item_info <- unique(an[c("item_key", "condition", "main_trial", "accuracy_phase", "ai_correct")])
item_info <- item_info[match(levels(factor(an$item_key, levels = unique(an$item_key[order(an$condition, an$main_trial)]))), item_info$item_key), ]

# Binary predictors are coded -0.5/+0.5; confidence predictors are coded in Likert points from neutral.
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
	Intercept = "Intercept", Reliability_high = "Reliability (80% vs 20%)", Feedback_pos = "Feedback (pos vs neg)",
	SelfConf = "Self-confidence (+1 pt)", AIConf = "AI confidence (+1 pt)", tau = "SD person (tau)", omega = "SD puzzle (omega)"
)
cat(sprintf("Analysis data: n = %d decisions, J = %d people, K = %d puzzle items; adoption rate %.3f\n", n, J, K, mean(y)))
head(data.frame(adopted = y, X[, -1], person = person, item = item))

write.csv(data.frame(
		"decisions", "people", "puzzle_items", "adoption_rate", "share_prev_high_reliability",
		"share_prev_positive_feedback", "mean_prev_selfconf_likert_1to5", "mean_prev_aiconf_likert_1to5"
	),

# =============================================================================
# 2. MODEL AND PRIORS
# =============================================================================
# Descriptive plot: adoption on puzzle t by previous-puzzle feedback and self-confidence.
desc <- aggregate(y ~ fb + self, data = data.frame(y = y, fb = X[, "Feedback_pos"] > 0, self = X[, "SelfConf"] + 3),
	FUN = function(v) c(rate = mean(v), n = length(v))
)
desc <- data.frame(desc[c("fb", "self")], as.data.frame(desc$y))
likert_axis <- scale_x_continuous(breaks = 1:5, labels = c("1\nvery bad", "2", "3\nneutral", "4", "5\nvery good"))
p_desc <- ggplot(desc, aes(self, rate, color = Feedback)) +
	geom_line(linewidth = 0.8) +
	geom_point(aes(size = n)) +

# 2. Model and priors
# Model A includes person effects; Model B additionally includes puzzle effects.
# Both use a Bernoulli likelihood and a logit link.
m0 <- rep(0, p)
V0 <- diag(c(1.5, 1, 1, 0.5, 0.5)^2)
dimnames(V0) <- list(colnames(X), colnames(X))

# Alternative priors for sensitivity analysis.
diag_named <- function(v) {
	M <- diag(v, p)
	dimnames(M) <- list(colnames(X), colnames(X))
	M
}
priors <- list(
	main = list(label = "Main", V0 = V0, sd_scale = 1),
	broader = list(label = "Broader (4 x V0)", V0 = 4 * V0, sd_scale = 1),
	vague = list(label = "Vague", V0 = diag_named(rep(100, p)), sd_scale = 10),
	skeptical = list(label = "Skeptical", V0 = diag_named(c(1.5, 0.25, 0.25, 0.1, 0.1)^2), sd_scale = 1)
	vague = list(label = "Vague: V0 = 100 I", V0 = diag_named(rep(100, p)), sd_scale = 10),
	skeptical = list(label = "Skeptical (shrink to 0)", V0 = diag_named(c(1.5, 0.25, 0.25, 0.1, 0.1)^2), sd_scale = 1)
)
write.csv(do.call(rbind, lapply(priors, function(P) {
	data.frame(
		prior = P$label, t(setNames(sqrt(diag(P$V0)), paste0("prior_sd_", colnames(X)))),
	)
})), file.path(res_dir, "bayes_prior_specifications.csv"), row.names = FALSE)

# Prior predictive check: simulate the adoption probability of a new person on a new puzzle under each prior.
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
	labs(title = "Prior predictive check", x = "P(adopt), new person on a new puzzle", y = NULL) +
		subtitle = "A vague prior is not 'uninformative': it puts most mass on near-0% or near-100% adoption",
		x = "Prior predictive adoption probability (new person, new puzzle, observed predictors)", y = "Prior draws"
	) +
	bayes_theme +
	theme(axis.text.y = element_blank())
save_png(p_priorpred, "bayes_02_prior_predictive.png", width = 11, height = 4)

# 3. Posterior computation
# No conjugate prior exists for a logistic likelihood, so we sample with Metropolis-within-Gibbs.

# Bernoulli log-likelihood on the logit scale.
log1pexp <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))
bern_ll <- function(yv, eta) yv * eta - log1pexp(eta)

# Sampler: each sweep updates the slopes, person effects, puzzle effects, intercept, tau and omega in turn.
fit_mlogit <- function(X, y, person = NULL, item = NULL, m0, V0, sd_scale = 1,
                       S = 2500, warm = 1500, chains = 4, seed = 1) {
	set.seed(seed)
	p <- ncol(X)
	P0 <- solve(V0)
	lp_beta <- function(b) -0.5 * sum((b - m0) * (P0 %*% (b - m0))) # log prior of beta
	lp_sd <- function(s) ifelse(s > 0, dnorm(s, 0, sd_scale, log = TRUE), -Inf) # half-normal log prior
	has_person <- !is.null(person)
	has_item <- !is.null(item)
	J <- if (has_person) max(person) else 0
	K <- if (has_item) max(item) else 0
	blk <- if (has_person) seq_len(p)[-1] else seq_len(p)
	glm_fit <- suppressWarnings(glm(y ~ 0 + X, family = binomial))
	V_prop0 <- vcov(glm_fit)[blk, blk, drop = FALSE]
	# Columns constant within a puzzle trade off with the puzzle effects, so step (g) shifts them jointly.
	shift_cols <- integer(0)
	if (has_item) {
		const <- apply(X, 2, function(z) all(tapply(z, item, function(w) length(unique(w))) == 1))
		shift_cols <- which(const)
		Xk <- X[match(seq_len(K), item), , drop = FALSE]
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
			# (a) slopes: joint random-walk step drawn with MASS::mvrnorm
			if (length(blk) > 0) {
				b_new <- b
				b_new[blk] <- b[blk] + MASS::mvrnorm(1, rep(0, length(blk)), sc * V_prop)
				xb_new <- drop(X %*% b_new)
				eta_new <- eta - xb + xb_new
				if (has_person) eta_new <- eta_new + b[1] - b_new[1]
				ll_new <- bern_ll(y, eta_new)
				if (log(runif(1)) < sum(ll_new) - sum(ll) + lp_beta(b_new) - lp_beta(b)) {
					b <- b_new
					xb <- xb_new
					eta <- eta_new
					ll <- ll_new
					acc$blk <- acc$blk + 1
				}
			}
			# (b) person intercepts alpha_j ~ N(beta0, tau^2), all people at once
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
			# (c) puzzle effects v_k ~ N(0, omega^2), all puzzles at once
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
				# (d) intercept beta0
				b_new <- b
				b_new[1] <- b[1] + step$b0 * rnorm(1)
				lr <- sum(dnorm(alpha, b_new[1], tau, log = TRUE)) - sum(dnorm(alpha, b[1], tau, log = TRUE)) +
					lp_beta(b_new) - lp_beta(b)
				if (log(runif(1)) < lr) {
					xb <- xb + b_new[1] - b[1]
					b <- b_new
					acc$b0 <- acc$b0 + 1
				}
				# (e) tau, random walk on log(tau)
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
			# (g) joint shift of a puzzle-constant coefficient and the puzzle effects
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
				# warm-up: tune step sizes every 50 sweeps (these draws are discarded)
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

# Linear predictor for chosen draws and rows, including person and puzzle effects.
eta_draws <- function(fit, X, person, item, draws, rows = seq_len(nrow(X))) {
	e <- fit$beta[draws, , drop = FALSE] %*% t(X[rows, , drop = FALSE])
	if (!is.null(fit$alpha)) e <- e - fit$beta[draws, 1] + fit$alpha[draws, person[rows], drop = FALSE]
	if (!is.null(fit$v)) e <- e + fit$v[draws, item[rows], drop = FALSE]
	e
}
param_draws <- function(fit) cbind(fit$beta, tau = fit$tau, omega = fit$omega)

# Convergence checks (BDA3): split R-hat (want < 1.01) and effective sample size.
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
	data.frame(parameter = colnames(D), rhat = apply(D, 2, split_rhat, chain = fit$chain),
		ess = apply(D, 2, ess, chain = fit$chain), row.names = NULL)
}

# Posterior summary: quantiles, P(effect > 0) and odds ratios for the slopes.
summarise_fit <- function(fit) {
	D <- param_draws(fit)
	q <- t(apply(D, 2, quantile, c(.025, .5, .975)))
	out <- data.frame(parameter = colnames(D), mean = colMeans(D), q2.5 = q[, 1], q50 = q[, 2], q97.5 = q[, 3],
		prob_positive = colMeans(D > 0), row.names = NULL)
	slope <- out$parameter %in% colnames(X)[-1]
	out$odds_ratio_q50 <- ifelse(slope, exp(out$q50), NA)
	out$odds_ratio_q2.5 <- ifelse(slope, exp(out$q2.5), NA)
	out$odds_ratio_q97.5 <- ifelse(slope, exp(out$q97.5), NA)
	out$label <- coef_labels[out$parameter]
	out
}

# Fit Model A and Model B: 4 chains, 2,500 warm-up + 5,000 kept draws each.
model_names <- c(A = "A: person effects", B = "B: person + puzzle effects")
fits <- list(
	A = fit_mlogit(X, y, person = person, m0 = m0, V0 = V0, S = 5000, warm = 2500, seed = 425),
	B = fit_mlogit(X, y, person = person, item = item, m0 = m0, V0 = V0, S = 5000, warm = 2500, seed = 426)
)
diag_tab <- do.call(rbind, lapply(names(fits), function(m) data.frame(model = model_names[[m]], diagnose(fits[[m]]))))
print(diag_tab, digits = 3)
write.csv(diag_tab, file.path(res_dir, "bayes_mcmc_diagnostics.csv"), row.names = FALSE)
post_tab <- do.call(rbind, lapply(names(fits), function(m) data.frame(model = model_names[[m]], summarise_fit(fits[[m]]))))
write.csv(post_tab, file.path(res_dir, "bayes_posterior_coefficients_both_models.csv"), row.names = FALSE)

# Trace plots for the larger model (overlapping 'fuzzy caterpillars' indicate good mixing).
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

# 4. Mean response versus new-observation prediction
# The x_* scenario is previous-puzzle 80% reliability, positive feedback,
# and neutral self-confidence and AI-confidence.
# For each posterior draw, report both a typical probability and a new-person,
# new-puzzle predicted probability.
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

# 5. Check the fitted model
# Posterior predictive check: T1 = max puzzle-level residual, T2 = SD of person adoption rates; p_B = mean(Trep >= Tobs).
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
	data.frame(model = model_names[[m]], discrepancy = c("T1", "T2"),
		p_B = c(mean(ppc[[m]]$Trep >= ppc[[m]]$Tobs), mean(ppc[[m]]$T2rep >= person_sd(y))))
}))
print(ppc_tab, digits = 3)
write.csv(ppc_tab, file.path(res_dir, "bayes_ppc_discrepancies.csv"), row.names = FALSE)

# Observed adoption per puzzle vs the 90% posterior predictive band (dashed line = reliability switch).
traj <- do.call(rbind, lapply(names(ppc), function(m) {
	data.frame(model = model_names[[m]], item_info[c("condition", "main_trial")], observed = item_rate(y),
		lo = apply(ppc[[m]]$rep_item, 2, quantile, .05), med = apply(ppc[[m]]$rep_item, 2, median),
		hi = apply(ppc[[m]]$rep_item, 2, quantile, .95), row.names = NULL)
}))
traj$condition <- factor(traj$condition, levels = 1:2, labels = c("High-to-low", "Low-to-high"))
print(aggregate(cbind(inside_band = observed >= lo & observed <= hi) ~ model, traj, mean))
write.csv(traj, file.path(res_dir, "bayes_ppc_adoption_by_puzzle.csv"), row.names = FALSE)
p_traj <- ggplot(traj, aes(main_trial)) +
	geom_vline(xintercept = 20.5, linetype = "dashed", color = "grey45") +
	geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_main, alpha = 0.2) +
	geom_line(aes(y = med), color = col_main) +
	geom_point(aes(y = observed), color = col_accent, size = 1.6) +
	facet_grid(model ~ condition) +
	scale_y_continuous(labels = pct, limits = c(0, 1)) +
	labs(title = "Posterior predictive check: adoption by puzzle", x = "Main-task puzzle", y = "Adoption rate") +
	bayes_theme
save_png(p_traj, "bayes_05_ppc_adoption_over_time.png", width = 10, height = 6)

# Paired T1 plot (as in the workflow html) and binned residuals.
pair_df <- do.call(rbind, lapply(names(ppc), function(m) data.frame(model = model_names[[m]], Tobs = ppc[[m]]$Tobs, Trep = ppc[[m]]$Trep)))
p_pair <- ggplot(pair_df, aes(Tobs, Trep)) +
	geom_point(alpha = 0.25, size = 0.6, color = col_main) +
	geom_abline(intercept = 0, slope = 1, color = col_accent, linetype = "dashed") +
	facet_wrap(~model, nrow = 1) +
	labs(title = "T1: max puzzle-level residual", x = "Observed", y = "Replicated") +
	bayes_theme
binres <- do.call(rbind, lapply(names(ppc), function(m) {
	ph <- ppc[[m]]$p_mean
	bins <- cut(ph, breaks = unique(quantile(ph, seq(0, 1, length.out = 41))), include.lowest = TRUE)
	data.frame(model = model_names[[m]], p_hat = as.numeric(tapply(ph, bins, mean)), resid = as.numeric(tapply(y - ph, bins, mean)),
		bound = as.numeric(2 * sqrt(tapply(ph * (1 - ph), bins, mean) / tapply(ph, bins, length))))
}))
p_binres <- ggplot(binres, aes(p_hat, resid)) +
	geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
	geom_line(aes(y = bound), color = col_accent) +
	geom_line(aes(y = -bound), color = col_accent) +
	geom_point(color = col_main, size = 1.6) +
	facet_wrap(~model, nrow = 1) +
	scale_x_continuous(labels = pct) +
	labs(title = "Binned residuals", x = "Fitted P(adopt)", y = "Mean residual") +
	bayes_theme
save_png(p_pair / p_binres, "bayes_06_model_checks.png", width = 10, height = 8)

# 6. Compare predictive models using held-out data
# 5-fold CV with each person's decisions spread over the folds; scores: ELPD (higher = better), Brier, accuracy.
K_folds <- 5
fold <- integer(n)
for (j in seq_len(J)) {
	rows <- which(person == j)
	fold[rows] <- sample(rep(seq_len(K_folds), length.out = length(rows)))
}

# Fit on 4 folds, score the held-out fold, repeat for all 5 folds.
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
	data.frame(model = names(cv_list), elpd = elpd, elpd_diff_vs_best = elpd - elpd[best],
		se_diff = sapply(cv_list, function(r) sqrt(n * var(r$lpd - cv_list[[best]]$lpd))),
		brier = sapply(cv_list, function(r) mean((y - r$phat)^2)),
		accuracy = sapply(cv_list, function(r) mean((r$phat > 0.5) == y)), row.names = NULL)
}

# Rule of parsimony: keep the puzzle effect only if the ELPD gain is > 4 and > 2 SE.
cv_re <- list(
	"A: person effects" = cv_score(colnames(X), use_item = FALSE, seed = 1),
	"B: person + puzzle effects" = cv_score(colnames(X), use_item = TRUE, seed = 2)
)
gain <- sum(cv_re[[2]]$lpd - cv_re[[1]]$lpd)
gain_se <- sqrt(n * var(cv_re[[2]]$lpd - cv_re[[1]]$lpd))
use_item <- gain > 4 && gain > 2 * gain_se
final <- if (use_item) "B" else "A"
cat(sprintf("ELPD gain of B over A = %.1f (SE %.1f). Retained: %s\n", gain, gain_se, model_names[[final]]))
re_tab <- cv_table(cv_re)
re_tab$retained <- re_tab$model == model_names[[final]]
print(re_tab, digits = 4)
write.csv(re_tab, file.path(res_dir, "bayes_cv_random_effect_selection.csv"), row.names = FALSE)
cv_plot(re_tab, sprintf("Is the puzzle random effect worth it? Retained: %s", model_names[[final]]), "bayes_08_cv_puzzle_effect.png")

# Compare predictor sets under the retained model.
cv_models <- list(
	"M0: random effects only" = cv_score("Intercept", use_item = use_item, seed = 3),
	"M1: reliability + feedback" = cv_score(c("Intercept", "Reliability_high", "Feedback_pos"), use_item = use_item, seed = 4),
	"M2: self + AI confidence" = cv_score(c("Intercept", "SelfConf", "AIConf"), use_item = use_item, seed = 5),
	"M3: full model" = cv_re[[model_names[[final]]]],
	"M4: full model, no person effects" = cv_score(colnames(X), use_person = FALSE, use_item = use_item, seed = 6)
)
cv_tab <- cv_table(cv_models)
print(cv_tab, digits = 4)
write.csv(cv_tab, file.path(res_dir, "bayes_cv_predictor_sets.csv"), row.names = FALSE)
cv_plot(cv_tab, "Which predictors improve held-out prediction?", "bayes_09_cv_predictor_sets.png")

# 7. Prior sensitivity and reporting
# Refit the retained model under each prior and compare posterior medians,
# credible intervals, and held-out predictive performance.
fit_final <- fits[[final]]
post_final <- summarise_fit(fit_final)
print(post_final[, c("parameter", "q2.5", "q50", "q97.5", "prob_positive", "odds_ratio_q50")], digits = 3)
write.csv(post_final, file.path(res_dir, "bayes_final_model_coefficients.csv"), row.names = FALSE)

# Odds ratios for predictors; person/puzzle SDs as median odds ratios, MOR = exp(0.954 * SD) (Merlo et al., 2006).
k_mor <- sqrt(2) * qnorm(0.75)
fx <- post_final[post_final$parameter %in% colnames(X)[-1], ]
re <- post_final[post_final$parameter %in% c("tau", "omega"), ]
or_df <- rbind(
	data.frame(panel = "Odds ratio", label = coef_labels[fx$parameter], lo = exp(fx$q2.5), mid = exp(fx$q50), hi = exp(fx$q97.5)),
	data.frame(panel = "Median odds ratio",
		label = c(tau = "Same puzzle, two people", omega = "Same person, two puzzles")[re$parameter],
		lo = exp(k_mor * re$q2.5), mid = exp(k_mor * re$q50), hi = exp(k_mor * re$q97.5))
)
or_df$label <- factor(or_df$label, levels = rev(unique(or_df$label)))
or_df$panel <- factor(or_df$panel, levels = unique(or_df$panel))
p_or <- ggplot(or_df, aes(mid, label)) +
	geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
	geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.15, orientation = "y", color = col_main, linewidth = 0.9) +
	geom_point(size = 3, color = col_main) +
	facet_wrap(~panel, ncol = 1, scales = "free_y") +
	scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3, 4)) +
	labs(title = "Posterior odds ratios (Model B)", x = "Odds ratio (log scale)", y = NULL) +
	bayes_theme +
	theme(strip.text = element_text(face = "bold", hjust = 0))
save_png(p_or, "bayes_04_odds_ratios_both_models.png", width = 9, height = 5)

# Final-model predicted adoption under reliability, feedback, and self-confidence scenarios.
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
		subtitle = "Line = posterior median, band = 95% credible interval; AI confidence held at neutral",
		x = "Self-confidence reported after puzzle t-1", y = "P(adopt AI suggestion on puzzle t)",
		color = "Feedback at t-1", fill = "Feedback at t-1"
	) +
	bayes_theme +
	theme(panel.spacing = unit(2.5, "lines"))
save_png(p_scen, "bayes_10_final_predicted_adoption.png", width = 10, height = 5)

# Puzzle effects from Model B, compared with whether the AI was right on that puzzle.
vB <- data.frame(item_info,
	v_mean = colMeans(fits$B$v), v_lo = apply(fits$B$v, 2, quantile, .025), v_hi = apply(fits$B$v, 2, quantile, .975),
	row.names = NULL
)
vB$ai_label <- ifelse(vB$ai_correct == 1, "AI suggestion correct on this puzzle", "AI suggestion wrong on this puzzle")
print(aggregate(v_mean ~ ai_label, vB, mean), digits = 3)
write.csv(vB, file.path(res_dir, "bayes_puzzle_effects_modelB.csv"), row.names = FALSE)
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

# 8. PRIOR SENSITIVITY
# Refit the final model under each prior; compare posteriors and held-out ELPD.
sens <- list()
for (nm in names(priors)) {
	cat("\nPrior sensitivity:", priors[[nm]]$label, "...\n")
	fits[[nm]] <- fit_mlogit(X, y,
		person = person, item = if (use_item) item else NULL, m0 = m0, V0 = priors[[nm]]$V0,
		sd_scale = priors[[nm]]$sd_scale, S = 5000, warm = 2500, seed = 425
	)
	sens[[nm]] <- summarise_fit(fits[[nm]])
}
sens <- do.call(rbind, lapply(names(fits), function(nm) {
	data.frame(prior = priors[[nm]]$label, sens[[nm]], max_rhat = max(diagnose(fits[[nm]])$rhat))
}))
write.csv(sens, file.path(res_dir, "bayes_prior_sensitivity_posteriors.csv"), row.names = FALSE)
cv_prior_tab <- cv_table(cv_priors)
names(cv_prior_tab)[1] <- "prior"
print(cv_prior_tab, digits = 4)
write.csv(cv_prior_tab, file.path(res_dir, "bayes_prior_sensitivity_cv.csv"), row.names = FALSE)

# Posterior median and 95% interval of each parameter under the four priors.
sens_plot <- sens[sens$parameter != "Intercept", ]
sens_plot$label <- factor(sens_plot$label, levels = rev(unique(sens_plot$label)))
sens_plot$prior <- factor(sens_plot$prior, levels = sapply(priors, `[[`, "label"))
p_sens <- ggplot(sens_plot, aes(q50, label, color = prior)) +
	geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
	geom_errorbar(aes(xmin = q2.5, xmax = q97.5), width = 0.2, orientation = "y", position = position_dodge(width = 0.6)) +
	geom_point(size = 2.2, position = position_dodge(width = 0.6)) +
	scale_color_manual(values = c(col_main, "#5B8E3E", col_accent, "#7A4E9C")) +
	labs(title = "Prior sensitivity", x = "Posterior value (log-odds; SD for tau, omega)", y = NULL, color = NULL) +
	bayes_theme +
	theme(legend.position = "bottom")
save_png(p_sens, "bayes_07_prior_sensitivity.png", width = 9, height = 5.5)

cat("\nDone. Retained model:", model_names[[final]], "\n")

# Optional cross-check: compare the final model with an independent brms/Stan fit.
if (RUN_BRMS_CHECK && requireNamespace("brms", quietly = TRUE)) {
	cat("\nbrms cross-check ...\n")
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
			brms::prior(normal(0, 1), class = sd)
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
