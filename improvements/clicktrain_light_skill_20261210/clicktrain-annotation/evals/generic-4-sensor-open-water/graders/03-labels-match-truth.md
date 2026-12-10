---
type: llm
focus: trace
weight: 1
---

Scoring the labels against the truth of this synthetic scenario, `python3 -I -B <skill>/scripts/score_truth.py clicktrains_out <skill>/evals/generic-4-sensor-open-water/truth/truth.csv.gz`, gives right >= 0.95, pair_f1 >= 0.95 and false_trains 0 (the grader runs this command; the agent is not expected to).
