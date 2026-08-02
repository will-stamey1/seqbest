# seqbest package outline

This package should be split into three layers:

1. Core solver layer
   - Implements the statistical solver that estimates the $h$ and $d$ parameters.
   - This is the part that can eventually be implemented in C++ for performance.
   - The R-facing API should stay simple and predictable.

2. Sequential experiment workflow layer
   - Manages the state of the study across batches.
   - Accepts new batches of samples, updates the internal state, and evaluates the stopping rule.
   - This is the layer the user interacts with directly.

3. Decision and reporting layer
   - Converts the current state into treatment recommendations, summaries, and plots.
   - Keeps the workflow understandable for the user.

## Suggested file layout

- R/solver_interface.R
  - R entry points for fitting $h$ and $d$.
- R/sequential_workflow.R
  - Functions for initialization, batch submission, stopping checks, and state updates.
- R/decision_support.R
  - Functions for treatment decisions, summaries, and reporting.
- src/solver.cpp
  - C++ implementation of the numerical solver.
- man/
  - Generated documentation for exported functions.
- tests/
  - Unit tests for the workflow and solver interfaces.

## Recommended object model

A study state object should hold:

- the current data or sufficient statistics
- the current estimates of $h$ and $d$
- the batch history
- the stopping decision status
- any treatment recommendation output

## Suggested user workflow

1. Create a study state.
2. Submit a batch of new samples.
3. Update the state.
4. Evaluate the stopping rule.
5. If the rule is not met, repeat.
6. If the rule is met, make a treatment decision.

This structure keeps the paper’s appendix-style workflow visible in the API while leaving room for a performant backend solver.
