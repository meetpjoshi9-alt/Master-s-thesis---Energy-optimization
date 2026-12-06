# Forecast-Aware Co-optimization of Battery Storage and Generation

## Project Overview

This project was developed as part of my Master's
thesis in Electrical Engineering and Information
Technology at Otto-von-Guericke University
Magdeburg, Germany.

The research focuses on the coordinated operation
of renewable energy generation and battery energy
storage systems under electricity market price
uncertainty, considering technical grid constraints
and economic operating conditions.

## Research Objectives

- Optimize battery charging and discharging schedules.
- Maximize economic returns in electricity markets.
- Investigate electricity market price uncertainty.
- Compare deterministic and stochastic optimization.
- Analyse electrical network constraints.
- Evaluate the impact of battery storage capacity.
- Investigate the sensitivity of optimization results
  to different market and forecast conditions.

## Methodology

- Deterministic optimization
- Two-stage forecast-aware deterministic optimization
- Two-stage stochastic optimization
- Mixed-Integer Linear Programming (MILP)
- DC Optimal Power Flow (DC-OPF)
- Three-bus electrical network modelling
- Scenario and sensitivity analysis

## MATLAB Implementation

The repository contains seven MATLAB models:

1. Deterministic Baseline Model
2. Two-Stage Forecast-Aware Deterministic Model
3. Two-Stage Forecast-Aware Stochastic Model
4. Three-Bus Case Study
5. Forecast Sensitivity Analysis
6. Price Volatility Sensitivity Analysis
7. Storage Sizing Sensitivity Analysis

## System Parameters

| Parameter | Value |
|---|---|
| Battery power rating | 4 MW |
| Battery energy capacity | 20 MWh |
| Charging efficiency | 95% |
| Discharging efficiency | 95% |
| Market power limit | 15 MW |
| Number of stochastic scenarios | 50 |
| Temporal resolution | 15 minutes |

## Software and Tools

- MATLAB R2025b
- YALMIP
- Gurobi Optimizer 12.0.3
- Mixed-Integer Linear Programming (MILP)
- DC Optimal Power Flow (DC-OPF)

## Simulation Results

The simulations investigate battery state of charge,
charging and discharging schedules, renewable
generation, electricity market prices, power flows,
network constraints and economic performance.

Sensitivity analyses evaluate the influence of
forecast accuracy, electricity price volatility
and battery storage sizing.

## Technical Skills Demonstrated

- Electrical Power Systems
- Renewable Energy Integration
- Battery Energy Storage Systems (BESS)
- Electricity Market Optimization
- Power Flow Analysis
- Electrical Network Modelling
- Mathematical Optimization
- MATLAB Programming
- Technical Data Analysis
- Scenario and Sensitivity Analysis

## Execution Requirements

Running the MATLAB scripts requires MATLAB,
YALMIP, a valid Gurobi licence and the
corresponding input datasets.

## Author

**Meet Pankajkumar Joshi**

M.Sc. Electrical Engineering and Information Technology

Otto-von-Guericke University Magdeburg, Germany

## Disclaimer

This project was developed for academic
research purposes.
