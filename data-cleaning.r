# Data cleaning pipeline for the AI-adoption study.
#
# This script:
#   1. Finds all participant-condition CSV files in Data/.
#   2. Retains only actual decision rows.
#   3. Adds participant, trial, reliability, adoption, and prior-performance variables.
#   4. Combines files into one long-form analysis table.
#   5. Writes cleaned and summary CSV files back to Data/.

# Locate all paired participant-condition CSV files.
data_dir <- "Data"
csv_files <- list.files(
	data_dir,
	pattern = "^data[0-9]+_[12]\\.csv$",
	full.names = TRUE
)

if (length(csv_files) == 0) {
	stop("No participant-condition CSV files found in Data/.")
}

# Return TRUE when a CSV value represents an actual nonmissing move or response.
has_value <- function(x) {
	!is.na(x) & nzchar(trimws(x)) & trimws(x) != "None"
}

# Clean and derive variables for one participant-condition file.
read_decisions <- function(path) {
	file_name <- basename(path)
	participant_id <- as.integer(sub("^data([0-9]+)_[12]\\.csv$", "\\1", file_name))
	condition <- as.integer(sub("^data[0-9]+_([12])\\.csv$", "\\1", file_name))

	data <- read.csv(
		path,
		stringsAsFactors = FALSE,
		check.names = FALSE,
		na.strings = c("", "NA")
	)
	required_columns <- c("wmove", "aisugg", "multiPV", "bmove2")
	missing_columns <- setdiff(required_columns, names(data))
	if (length(missing_columns) > 0) {
		stop(sprintf("%s is missing required columns: %s", file_name, paste(missing_columns, collapse = ", ")))
	}

	# Exclude score-summary rows and blank/baseline rows; keep only decisions.
	is_score_row <- !is.na(data$wmove) & tolower(trimws(data$wmove)) == "score"
	is_decision <- has_value(data$aisugg) & has_value(data$bmove2) & !is_score_row
	data <- data[is_decision, , drop = FALSE]

	# Add file-level identifiers and trial structure.
	data$participant_id <- participant_id
	data$condition <- condition
	data$trial_index <- seq_len(nrow(data))
	data$practice <- data$trial_index <= 3L
	data$main_trial <- ifelse(data$practice, NA_integer_, data$trial_index - 3L)

	# Label the scheduled reliability phase: 80% when high and 20% when low.
	data$accuracy_phase <- ifelse(
		data$practice,
		"practice",
		ifelse(
			(condition == 1L & data$main_trial <= 20L) |
				(condition == 2L & data$main_trial > 20L),
			"high",
			"low"
		)
	)
	data$assigned_ai_accuracy <- ifelse(
		data$accuracy_phase == "high",
		0.8,
		ifelse(data$accuracy_phase == "low", 0.2, NA_real_)
	)

	# Validate the AI-rank encoding before deriving adoption and correctness.
	data$multiPV <- as.integer(data$multiPV)
	if (anyNA(data$multiPV) || any(!data$multiPV %in% c(1L, 7L))) {
		stop(sprintf("Unexpected multiPV values in %s; expected only 1 or 7.", file_name))
	}

	# Adoption means the participant's final move matches the AI suggestion.
	data$adopted <- as.integer(tolower(trimws(data$bmove2)) == tolower(trimws(data$aisugg)))
	# multiPV = 1 is the best move; multiPV = 7 is the intentionally poor move.
	data$ai_correct <- as.integer(data$multiPV == 1L)

	# Only earlier outcomes are used as predictors of the subsequent decision.
	data$prior_ai_correct <- c(NA_integer_, head(data$ai_correct, -1L))
	prior_count <- seq_len(nrow(data)) - 1L
	prior_correct_count <- c(0L, head(cumsum(data$ai_correct), -1L))
	data$prior_ai_accuracy <- ifelse(
		prior_count > 0L,
		prior_correct_count / prior_count,
		NA_real_
	)

	data
}

# Stack the cleaned files into one long-form data frame.
decisions <- do.call(rbind, lapply(csv_files, read_decisions))
rownames(decisions) <- NULL

# Confirm that each participant-condition file contains the expected 33 decisions.
decision_counts <- aggregate(
	trial_index ~ participant_id + condition,
	data = decisions,
	FUN = length
)
if (any(decision_counts$trial_index != 33L)) {
	warning("Some participant-condition files do not contain the expected 33 decisions.")
}

# Produce descriptive summaries of observed AI correctness and adoption.
accuracy_summary <- aggregate(
	ai_correct ~ condition + accuracy_phase,
	data = decisions,
	FUN = mean
)
adoption_summary <- aggregate(
	adopted ~ condition + accuracy_phase,
	data = decisions,
	FUN = mean
)

print(accuracy_summary)
print(adoption_summary)

# Save summary and long-form cleaned datasets for downstream scripts.
write.csv(
	accuracy_summary,
	file.path(data_dir, "accuracy_summary.csv"),
	row.names = FALSE
)
write.csv(
	adoption_summary,
	file.path(data_dir, "adoption_summary.csv"),
	row.names = FALSE
)

write.csv(
	decisions,
	file.path(data_dir, "cleaned_decisions.csv"),
	row.names = FALSE,
	na = ""
)