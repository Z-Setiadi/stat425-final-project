# Descriptive analysis of the cleaned chess-task data.
#
# This script summarizes participant and observation counts, overall AI adoption,
# per-participant adoption, reliability-condition balance, confidence ratings,
# and adoption under high- versus low-reliability AI.

library(ggplot2)

# Load the long-form table produced by data-cleaning.r.
data_path <- file.path("Data", "cleaned_decisions.csv")
if (!file.exists(data_path)) {
	stop("Run data-cleaning.r first to create Data/cleaned_decisions.csv.")
}

decisions <- read.csv(data_path, stringsAsFactors = FALSE)
required_columns <- c(
	"participant_id", "condition", "practice", "main_trial",
	"adopted", "accuracy_phase", "selfconf", "aiconf"
)
missing_columns <- setdiff(required_columns, names(decisions))
if (length(missing_columns) > 0) {
	stop(sprintf("Cleaned data is missing required columns: %s", paste(missing_columns, collapse = ", ")))
}

# Create the figure destination and apply consistent readable publication styling.
figures_dir <- "Figures"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

# Times New Roman, 12-point styling for all visible figure text.
desc_theme <- theme_minimal(base_size = 12) +
	theme(
		text = element_text(family = "Times New Roman", size = 12),
		axis.text = element_text(family = "Times New Roman", size = 12),
		axis.title = element_text(family = "Times New Roman", size = 12),
		plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
		plot.subtitle = element_text(family = "Times New Roman", size = 12),
		legend.text = element_text(family = "Times New Roman", size = 12),
		legend.title = element_text(family = "Times New Roman", size = 12),
		strip.text = element_text(family = "Times New Roman", size = 12),
		plot.background = element_rect(fill = "white", color = NA),
		panel.background = element_rect(fill = "white", color = NA),
		panel.grid.minor = element_blank()
	)

# Practice puzzles are excluded from the main-task experimental descriptives.
main_decisions <- decisions[!decisions$practice, , drop = FALSE]
main_decisions$reliability <- factor(
	main_decisions$accuracy_phase,
	levels = c("high", "low"),
	labels = c("High reliability", "Low reliability")
)

# Compute one adoption proportion per participant to describe between-person variability.
participant_adoption <- aggregate(
	adopted ~ participant_id,
	data = main_decisions,
	FUN = mean
)
names(participant_adoption)[2] <- "adoption_rate"

# Calculate sample-size and adoption descriptives.
n_participants <- length(unique(decisions$participant_id))
n_observations <- nrow(decisions)
n_main_observations <- nrow(main_decisions)
overall_adoption <- mean(main_decisions$adopted)

# Count main-task observations and calculate their proportion by reliability phase.
counts_by_reliability <- aggregate(
	adopted ~ reliability,
	data = main_decisions,
	FUN = length
)
names(counts_by_reliability)[2] <- "n"
counts_by_reliability$proportion <- counts_by_reliability$n / sum(counts_by_reliability$n)

# Calculate mean adoption separately within high- and low-reliability phases.
adoption_by_reliability <- aggregate(
	adopted ~ reliability,
	data = main_decisions,
	FUN = mean
)
names(adoption_by_reliability)[2] <- "adoption_rate"
adoption_by_reliability$n <- counts_by_reliability$n

participant_adoption_table <- participant_adoption
names(participant_adoption_table)[1] <- "participant_id"
participant_adoption_table$adoption_percent <- 100 * participant_adoption_table$adoption_rate

# Print and save the requested descriptive tables.
print(data.frame(
	statistic = c(
		"Number of participants",
		"Total observations (practice plus main)",
		"Main-task observations",
		"Overall main-task AI adoption proportion"
	),
	value = c(n_participants, n_observations, n_main_observations, round(overall_adoption, 4))
))
print(counts_by_reliability)
print(adoption_by_reliability)

write.csv(participant_adoption_table, file.path("Data", "participant_adoption_summary.csv"), row.names = FALSE)
write.csv(counts_by_reliability, file.path("Data", "observations_by_reliability.csv"), row.names = FALSE)
write.csv(adoption_by_reliability, file.path("Data", "adoption_by_reliability.csv"), row.names = FALSE)

# Figure 1: Bar chart showing the overall proportion of AI suggestions adopted.
# (Main-task observations only.)
overall_plot_data <- data.frame(
	category = "Main-task trials",
	adoption_rate = overall_adoption,
	n = n_main_observations
)

overall_adoption_plot <- ggplot(overall_plot_data, aes(x = category, y = adoption_rate)) +
	geom_col(width = 0.55, fill = "#176B87") +
	geom_text(
		aes(label = sprintf("%.1f%% (n = %s)", 100 * adoption_rate, n)),
		vjust = -0.5,
		family = "Times New Roman",
		size = 12 / ggplot2::.pt
	) +
	scale_y_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		limits = c(0, 1),
		expand = expansion(mult = c(0, 0.08))
	) +
	labs(
		title = "Overall Proportion of AI Suggestions Adopted",
		x = NULL,
		y = "Adoption proportion"
	) +
	desc_theme +
	theme(panel.grid.major.x = element_blank())

# Figure 2: Histogram of participant-level adoption proportions.
participant_adoption_plot <- ggplot(participant_adoption, aes(x = adoption_rate)) +
	geom_histogram(
		breaks = seq(0, 1, by = 0.05),
		closed = "right",
		fill = "#176B87",
		color = "white"
	) +
	scale_x_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		breaks = seq(0, 1, by = 0.1),
		limits = c(0, 1)
	) +
	labs(
		title = "Distribution of AI Adoption Across Participants",
		subtitle = "Each observation is one participant's mean main-task adoption",
		x = "Participant adoption proportion",
		y = "Number of participants"
	) +
	desc_theme

# Figure 3: Number and proportion of observations by reliability condition.
reliability_observation_plot <- ggplot(counts_by_reliability, aes(x = reliability, y = n, fill = reliability)) +
	geom_col(width = 0.65, show.legend = FALSE) +
	geom_text(
		aes(label = sprintf("n = %s\n%.1f%%", n, 100 * proportion)),
		vjust = -0.5,
		family = "Times New Roman",
		size = 12 / ggplot2::.pt
	) +
	scale_fill_manual(values = c("#176B87", "#D9822B")) +
	scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
	labs(
		title = "Distribution of Main-Task Observations by Reliability Condition",
		x = "AI reliability condition",
		y = "Number of observations"
	) +
	desc_theme +
	theme(panel.grid.major.x = element_blank())

# Figure 4: Bar-chart distributions of self-confidence and AI-confidence ratings.
confidence_long <- rbind(
	data.frame(rating_type = "Self-confidence", rating = decisions$selfconf),
	data.frame(rating_type = "AI-confidence", rating = decisions$aiconf)
)
confidence_long$rating_type <- factor(
	confidence_long$rating_type,
	levels = c("Self-confidence", "AI-confidence")
)
confidence_long <- confidence_long[!is.na(confidence_long$rating), , drop = FALSE]

confidence_summary <- aggregate(
	rating ~ rating_type,
	data = confidence_long,
	FUN = function(x) c(n = length(x), mean = mean(x), sd = sd(x))
)
confidence_summary <- cbind(
	confidence_summary["rating_type"],
	as.data.frame(confidence_summary$rating)
)
print(confidence_summary)
write.csv(confidence_summary, file.path("Data", "confidence_summary.csv"), row.names = FALSE)

confidence_plot <- ggplot(confidence_long, aes(x = factor(rating), fill = rating_type)) +
	geom_bar(position = "dodge") +
	facet_wrap(~rating_type, ncol = 1) +
	scale_x_discrete(labels = function(x) paste0(round(100 * as.numeric(x)), "%")) +
	scale_fill_manual(values = c("#176B87", "#D9822B"), guide = "none") +
	labs(
		title = "Distribution of Confidence Ratings",
		x = "Reported confidence rating",
		y = "Number of observations"
	) +
	desc_theme

# Figure 5: Adoption proportions compared across high- and low-reliability conditions.
reliability_adoption_plot <- ggplot(adoption_by_reliability, aes(x = reliability, y = adoption_rate, fill = reliability)) +
	geom_col(width = 0.65, show.legend = FALSE) +
	geom_text(
		aes(label = sprintf("%.1f%%\n(n = %s)", 100 * adoption_rate, n)),
		vjust = -0.5,
		family = "Times New Roman",
		size = 12 / ggplot2::.pt
	) +
	scale_fill_manual(values = c("#176B87", "#D98222B")) +
	scale_y_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		limits = c(0, 1),
		expand = expansion(mult = c(0, 0.10))
	) +
	labs(
		title = "AI Adoption by Reliability Condition",
		x = "AI reliability condition",
		y = "Adoption proportion"
	) +
	desc_theme +
	theme(panel.grid.major.x = element_blank())

# Display plots in the R session.
print(overall_adoption_plot)
print(participant_adoption_plot)
print(reliability_observation_plot)
print(confidence_plot)
print(reliability_adoption_plot)

# Save all figures in the project-level Figures/ folder.
ggsave(file.path(figures_dir, "descriptive_overall_adoption.png"), overall_adoption_plot, width = 7, height = 5, dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "descriptive_participant_adoption.png"), participant_adoption_plot, width = 7, height = 5, dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "descriptive_reliability_observations.png"), reliability_observation_plot, width = 7, height = 5, dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "descriptive_confidence_ratings.png"), confidence_plot, width = 7, height = 7, dpi = 300, bg = "white")
ggsave(file.path(figures_dir, "descriptive_adoption_by_reliability.png"), reliability_adoption_plot, width = 7, height = 5, dpi = 300, bg = "white")