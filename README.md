# Bayesian Analysis of Player Accuracy in the Chess World Championship (1886–2021)

**CS7DS3 Applied Statistical Modelling — Main Assignment**  
Trinity College Dublin | May 2026  

**Author:** Navina Ganapathy Amuthan (24385061)

---

## Overview

This project applies Bayesian hierarchical modelling to analyse player accuracy across **1,032 games** from the Chess World Championship, spanning **1886 to 2021**. Player performance is measured by **Average Centipawn Loss (ACPL)**, evaluated using the **Stockfish 14 NNUE** chess engine.

### Research Questions

1. Which players demonstrate clearly superior or inferior performance compared to others?  
2. Is there evidence of player improvement over time, and how might it progress over the next ten years?  
3. Has player improvement been influenced by the development of chess engines, using **1996** as a threshold?  

---

## Methods

A sequence of four Bayesian models of increasing complexity was fit using the `brms` package in R (Stan backend), following the *build, compute, critique, repeat* framework:

- **Model 1:** Intercept-only baseline  
- **Model 2:** Linear regression on Year  
- **Model 3:** Hierarchical model with player random intercepts  
- **Model 4:** Hierarchical regression with Year × PostEngine interaction and player random intercepts  

### Model Comparison

Models were compared using **LOO-CV** via Pareto-smoothed importance sampling.  

Two optional extensions were also explored:
- Random slopes  
- Gamma GLM  

---

## Project Structure

```bash
.
├── cs7ds3_bayesian_chess_analysis.R   # Main analysis script
├── chess_analysis.csv                # Dataset (1,032 WCC games)
├── figures/                          # Plots, tables, and outputs
│   ├── central_figure_model4.pdf
│   ├── eda_.png
│   ├── m1_ to m4_*                  # Model diagnostics
│   ├── players_model4.csv           # Player rankings
│   └── model_comparison.csv         # LOO-CV results
├── models/                           # Cached brms model fits (.rds)
├── Assignment Extras/                # Assignment brief
└── Main Assignment.Rproj            # RStudio project