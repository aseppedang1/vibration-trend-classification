# Vibration Trend Classification

`main.py` (Python 3.13, standard library only) reads an irregularly sampled
vibration series (`timestamps`, `values`) and classifies its trend as
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change` or
`insufficient_data`, estimating the onset of any change.

Built by an AI agent for make.fun's "Vibration Trend Classification and Onset
Estimation" bounty, $20 in USDC.
