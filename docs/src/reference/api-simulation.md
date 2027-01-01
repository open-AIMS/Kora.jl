# Simulation API

```@docs
run_model
run_model!
run_ensemble!
set_population!
assign_scalers!
```

## Incremental stepping

`step!` advances a reef one timestep at a time from a pre-initialised
`StepState`, the incremental equivalent of `run_model!` for callers that drive
the simulation themselves (game loops, scenario servers, WASM bridges). One
`step!` call processes one year of DHS and writes that year's results into the
reef state.

```@docs
StepState
init_step_state!
step!
```

## Deployment (Internal)

`deploy_corals!` is called internally by `run_model!` when coral outplanting is
active. It is documented here for completeness; deployment should be configured through the `run_model!` interface rather than by calling `deploy_corals!` directly.

```@docs
deploy_corals!
```
