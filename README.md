# Adaptive A²BP Branch Predictor

## Overview
This project implements a confidence-gated adaptive Ahead-of-Ahead Branch Predictor (A²BP) using the SimpleScalar simulation framework.

The original A²BP design uses a fixed ahead prediction window. This project extends that idea by dynamically adjusting the ahead prediction window based on branch confidence. Low-confidence branches use smaller prediction windows, while high-confidence branches use larger windows.

## Motivation
Modern processors rely on branch prediction to maintain high instruction throughput. However, larger prediction windows can increase speculative work and misprediction cost. This project explores whether adaptive window sizing can improve prediction efficiency while maintaining practical hardware complexity.

## Design
The adaptive predictor uses per-branch saturating confidence counters to choose the prediction window size.

| Confidence Range | Window Size |
|---|---|
| 0–2 | 2 |
| 3–5 | 4 |
| 6–7 | 8 |

Correct predictions increase confidence, while incorrect predictions decrease confidence.

## Key Results
| Metric | Result |
|---|---|
| Branch prediction accuracy improvement | ~12.78% |
| CPI reduction | ~2.16% |
| Benchmarks | SPEC CPU2000 |
| Simulator | SimpleScalar |

## Repository Structure
- `AHEAD/` — Ahead branch prediction implementation and related files
- `EXPERIMENTS/` — experiment scripts, outputs, summaries, and evaluation data
- `simplesim-3.0/` — SimpleScalar simulator source used for the project
- `report/` — final project report
- `images/` — graphs and architecture diagrams

## Acknowledgements
This project builds upon the AheadBranchPredictionSimpleScalar framework:

https://github.com/cjb3768/AheadBranchPredictionSimpleScalar

The adaptive confidence-gated prediction mechanism, dynamic window sizing policy, benchmarking methodology, and performance evaluation were implemented as part of this project.

## Notes
SPEC CPU2000 benchmark binaries/files are not included in this repository.