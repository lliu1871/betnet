# Changes to `src/betnet2.1.jl`

Base: `src/betnet2.1.jl` at commit `2cc0bea` (19 May 2026) of github.com/lliu1871/betnet.

The new `betnet2.1.jl` is a drop-in replacement for `src/betnet2.0.jl`. No other file changes (`betnet.jl`, `Project.toml`, data). The likelihood and the model are as before. The changes are in how the acceptance ratios are computed, a new update for the infection times, and the settings that were hard-coded in `Initialization`.

- `betnet2.0.jl.diff`: the change as a patch (`git apply betnet2.0.jl.diff` from the repository root)
- `betnet2.1.jl_changes.html`: the same changes side by side, for reading in a browser

## 1. Infector update (`moveInfector`)

Two terms are added to the acceptance ratio.

- **Normalising constant of the latent-period prior.** The latent period has a Gamma prior truncated to the window that the infector allows, `[max(0, onset_j − removal_i), onset_j − onset_i]`. Its normalising constant depends on the infector, so a change of infector adds `log Z(old) − log Z(new)`. This is the new function `latentLogMass`. When the infector does not change, the term is zero.
- **Proposal ratio for the infection time.** The new infection time is drawn uniformly on the window of the proposed infector, so `q(old|new)/q(new|old) = W(new)/W(old)`. Here `W` is `InfectionPeriod[infector, j]`. The probabilities of choosing the individual and the infector cancel.

## 2. Proposal ratio for θ, μ and the infection rate

The window proposal is uniform on an interval of width `W(x)` centred at the current value `x` and truncated at the bounds. So `q(old|new)/q(new|old) = W(old)/W(new)`. The previous expression was the reciprocal. The code now negates it (`diff_logproposal = -( … )`).

The two expressions agree when `W(old) = W(new)`, i.e. away from the bounds. They differ only near the bounds. This matters for the infection rate, whose window is 1/100 of the range near its lower bound 0. It also matters for θ and μ when the window is narrower than the range.

## 3. Initial `logPrior`

- The offspring-number term uses the same Geometric parameter as the moves, `removalRate/(infectionRate + removalRate)`. It previously used `4.0/(infectionRate + 4.0)`.
- The latent-period term is normalised on the same window as in item 1 (`latentLogMass`). It was previously normalised on `[0, InfectionPeriod]`.

The moves use differences of `logPrior`, so these two changes do not affect acceptance. They make the saved `logPrior` column consistent across iterations and chains.

## 4. New update for one infection time (`moveInfTime`)

Without this move, an infection time changes only inside `moveInfector`, by a uniform draw over the whole window. When the SNP information is high, such a draw is rarely accepted. The infection times then stay fixed for long stretches, and the log-likelihood does not mix across chains.

`moveInfTime` is a random walk on the infection time of one individual, with its infector held fixed:

- The individual is chosen with the same probabilities as in `moveInfector`.
- Step = `s · W · U(−1, 1)`, with `s` drawn with equal probability from {0.5, 0.05, 0.005}. `W` and `s` do not depend on the current time, so the proposal is symmetric. A proposal outside `[onset_i, onset_i + W]` is rejected.
- Acceptance uses the single-pair likelihood and the latent-period Gamma density. The normalising constant, the contact term and the offspring-number term cancel because the infector does not change.

Share of iterations: θ, μ and the infection rate keep 10% each. A share `infTime_move_prob` of the remaining 70% goes to `moveInfTime`. The default 0.3 gives 21% time moves and 49% infector moves. `infTime_move_prob = 0` turns the move off.

## 5. Infection time of case 2

Case 2's infector is always case 1, and no move updates its infection time (as before). It was a random draw in the window. It is now set to the midpoint of the window, so independent chains share the same value.

## 6. Settings as keyword arguments of `transNetworkInference`

These were fixed in `Initialization`. They are now optional arguments. The defaults are the earlier values.

| Argument | Default | Meaning |
|---|---|---|
| `theta_lb`, `theta_ub`, `theta_priorMean` | 0.0, 1E-3, 5E-6 | range and prior mean of θ |
| `fix_theta` | false | hold θ at 0 (no within-host diversity); θ is then not updated and its prior is left out |
| `muRate_lb`, `muRate_ub`, `muRate_priorMean` | 3E-7, 1E-6, 5E-7 | range and prior mean of the mutation rate |
| `window_frac` | 0.1 | proposal window of θ and μ as a fraction of their range (previously `/10`) |
| `init_infector` | "snp" | initial infectors: "snp" (minimum SNP difference, as before) or "random" |
| `infTime_move_prob` | 0.3 | item 4 |

An existing call such as the README example runs unchanged. It differs from the earlier code only by items 1–5. The README note on the mutation-rate bounds can now point to `muRate_lb` / `muRate_ub` instead of editing the source.

Example:

```julia
transNetworkInference(tempfile="./data/TemporalData1_100.csv", SNPfile="./data/SNP1_100.csv", Contactfile="",
                      genomeSize=1000000, itr_MCMC=1000000, burn_in=0, subsample=1000,
                      outputfile="parameter_betnet_nonet.csv",
                      muRate_lb=3E-7, muRate_ub=1E-6, infTime_move_prob=0.3)
```

The output file has the same columns as before.

## Settings used in our simulations

- θ and μ bounded to the true value ±1%, with that true value as the prior mean
- `window_frac = 0.1`
- `fix_theta = true` when r = 0
- `infTime_move_prob = 0.3`
- four chains per data set: two with `init_infector = "snp"`, two with `"random"`

## Not in this file

- The counters of proposed and accepted moves and the alternative infector proposals from the pilot file are not included.
- The command-line program `betnet2.0.jl` in the release (ArgParse) is a separate file and does not have these changes.

## Open points

1. Case 2's infection time is never updated (item 5). Should `moveInfTime` include case 2?
2. The step sizes in `moveInfTime` are a fixed set of three. Is that acceptable, or would you prefer a single tuned step?
