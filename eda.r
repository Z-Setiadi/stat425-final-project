library(ggplot2)

data_path <- file.path("Data", "cleaned_decisions.csv")
if (!file.exists(data_path)) {
	stop("Run data-cleaning.r first to create Data/cleaned_decisions.csv.")
}

decisions <- read.csv(data_path, stringsAsFactors = FALSE)
required_columns <- c(
	"participant_id",
	"condition",
	"main_trial",
	"practice",
	"adopted",
	"prior_ai_accuracy"
)
missing_columns <- setdiff(required_columns, names(decisions))
if (length(missing_columns) > 0) {
	stop(sprintf("Cleaned data is missing required columns: %s", paste(missing_columns, collapse = ", ")))
}

main_decisions <- decisions[!decisions$practice, , drop = FALSE]
main_decisions$condition_label <- factor(
	main_decisions$condition,
	levels = c(1, 2),
	labels = c("High-to-low (80% to 20%)", "Low-to-high (20% to 80%)")
)
eda_theme <- theme_minimal(base_size = 12) +
	theme(
		plot.background = element_rect(fill = "white", color = NA),
		panel.background = element_rect(fill = "white", color = NA),
		panel.grid.minor = element_blank()
	)

overall_adoption <- data.frame(
	adoption_rate = mean(main_decisions$adopted),
	n = nrow(main_decisions)
)

overall_plot <- ggplot(overall_adoption, aes(x = "All main-task trials", y = adoption_rate)) +
	geom_col(width = 0.55, fill = "#176B87") +
	geom_text(
		aes(label = sprintf("%.1f%% (n = %s)", adoption_rate * 100, n)),
		vjust = -0.5,
		size = 4
	) +
	scale_y_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		limits = c(0, 1),
		expand = expansion(mult = c(0, 0.08))
	) +
	labs(
		title = "Overall adoption of AI suggestions",
		subtitle = "Pooled across both conditions; practice trials excluded",
		x = NULL,
		y = "Adoption rate"
	) +
	eda_theme +
	theme(panel.grid.major.x = element_blank())

time_summary <- aggregate(
	adopted ~ condition + main_trial,
	data = main_decisions,
	FUN = mean
)
names(time_summary)[names(time_summary) == "adopted"] <- "adoption_rate"
time_summary$condition_label <- factor(
	time_summary$condition,
	levels = c(1, 2),
	labels = c("High-to-low (80% to 20%)", "Low-to-high (20% to 80%)")
)

time_plot <- ggplot(
	time_summary,
	aes(x = main_trial, y = adoption_rate, color = condition_label)
) +
	geom_vline(xintercept = 20.5, linetype = "dashed", color = "grey45") +
	geom_line(linewidth = 0.8) +
	geom_point(size = 1.8) +
	scale_x_continuous(breaks = seq(1, 30, by = 2)) +
	scale_y_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		limits = c(0, 1)
	) +
	scale_color_manual(values = c("#176B87", "#D9822B")) +
	labs(
		title = "Adoption over the 30 main trials",
		subtitle = "Dashed line marks the AI accuracy switch after trial 20",
		x = "Main-task trial",
		y = "Adoption rate",
		color = "Condition"
	) +
	eda_theme

prior_data <- main_decisions[
	!is.na(main_decisions$prior_ai_accuracy),
	,
	drop = FALSE
]
prior_data$prior_accuracy_bin <- pmin(
	9L,
	floor(prior_data$prior_ai_accuracy * 10)
)
prior_data$prior_accuracy_midpoint <- (prior_data$prior_accuracy_bin + 0.5) / 10

prior_summary <- aggregate(
	adopted ~ condition + prior_accuracy_midpoint,
	data = prior_data,
	FUN = function(x) c(adoption_rate = mean(x), n = length(x))
)
prior_summary <- cbind(
	prior_summary[c("condition", "prior_accuracy_midpoint")],
	as.data.frame(prior_summary$adopted)
)
names(prior_summary)[3:4] <- c("adoption_rate", "n")
prior_summary$condition_label <- factor(
	prior_summary$condition,
	levels = c(1, 2),
	labels = c("High-to-low (80% to 20%)", "Low-to-high (20% to 80%)")
)

prior_accuracy_plot <- ggplot(
	prior_summary,
	aes(
		x = prior_accuracy_midpoint,
		y = adoption_rate,
		color = condition_label
	)
) +
	geom_line(linewidth = 0.7) +
	geom_point(aes(size = n), alpha = 0.85) +
	facet_wrap(vars(condition_label)) +
	scale_x_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		breaks = seq(0, 1, by = 0.2),
		limits = c(0, 1)
	) +
	scale_y_continuous(
		labels = function(x) paste0(round(100 * x), "%"),
		limits = c(0, 1)
	) +
	scale_color_manual(values = c("#176B87", "#D9822B"), guide = "none") +
	scale_size_continuous(name = "Decision count", range = c(1.5, 5)) +
	labs(
		title = "Prior AI accuracy and subsequent adoption",
		subtitle = "Prior accuracy is cumulative through the previous decision; points are binned descriptively",
		x = "Cumulative prior AI accuracy",
		y = "Adoption rate"
	) +
	eda_theme

print(overall_plot)
print(time_plot)
print(prior_accuracy_plot)

ggsave(file.path("Figures", "adoption_overall.png"), overall_plot, width = 7, height = 5, dpi = 300)
ggsave(file.path("Figures", "adoption_over_time.png"), time_plot, width = 8, height = 5, dpi = 300)
ggsave(file.path("Figures", "prior_accuracy_vs_adoption.png"), prior_accuracy_plot, width = 9, height = 5, dpi = 300)
