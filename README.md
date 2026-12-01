### Derived Variables

The cleaning script keeps the original CSV columns and adds the following variables to each decision row:

| Variable | Description |
|---|---|
| `participant_id` | Participant number parsed from the filename. |
| `condition` | Experimental condition: `1` is high-to-low AI accuracy; `2` is low-to-high. |
| `trial_index` | Decision order within a participant-condition file, from 1 to 33. |
| `practice` | `TRUE` for the first three practice decisions; `FALSE` for the 30 main-task decisions. |
| `main_trial` | Main-task trial number, from 1 to 30. Practice trials are `NA`. |
| `accuracy_phase` | AI accuracy phase: `practice`, `high`, or `low`. |
| `assigned_ai_accuracy` | Scheduled AI accuracy for the phase: `0.8` or `0.2`. Practice trials are `NA`. |
| `adopted` | `1` if the participant's final move (`bmove2`) matches the AI suggestion (`aisugg`); otherwise `0`. |
| `ai_correct` | `1` if `multiPV` is `1` (the AI suggested the best move); `0` if `multiPV` is `7`. |
| `prior_ai_correct` | Whether the AI was correct on the immediately preceding decision. The first decision is `NA`. |
| `prior_ai_accuracy` | Proportion of earlier decisions in that participant-condition file where the AI was correct. The first decision is `NA`. |

Lagged prior-performance variables reset for each participant-condition file. Prior accuracy includes practice outcomes because participants receive feedback after each puzzle.

The script also writes `accuracy_summary.csv` and `adoption_summary.csv` to `Data/`. These summarize mean AI correctness and mean adoption by condition and accuracy phase.
