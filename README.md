
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# seqbest: Fast Sequential Sampling for Best Treatment Selection

seqbest helps you identify the best of several candidate treatments and
test whether it beats a known standard, while keeping sample sizes
small. It implements the two-phase sequential procedure of [Stamey et
al. (2026)](https://doi.org/10.1287/isre.2024.1537), which targets a
type I error rate and a probability of correct selection that you
choose.

- **Phase 1** samples every treatment until its stopping rule is met,
  then selects the treatment with the highest weighted mean. If the
  selected treatment’s mean is higher than a critical value, we proceed
  to Phase 2. If that mean is too low, the experiment ends without
  rejecting the null hypothesis.
- **Phase 2** if Phase 1 does not conclude the experiment with a failure
  to reject the null, Phase 2 collects new data on the selected
  treatment only, then tests it against the standard. It concludes with
  either a rejection of the null hypothesis (and final selection of the
  selected arm over the standard) or a failure to reject which results
  in retaining the standard.

## Installation

Install seqbest from GitHub:

``` r
# install.packages("pak")
pak::pak("will-stamey1/seqbest")
```

You can also use `remotes::install_github("will-stamey1/seqbest")`. On
Linux, you may need to install [CMake](https://cmake.org/) first,
because the nloptr dependency is often built from source there.

## Example

Here arm C is the true best treatment, with a mean 0.6 above the
standard of 0. The outcomes are simulated, so `draw()` stands in for
collecting real data.

``` r
library(seqbest)
set.seed(1)

# specify the true state of the world
means <- c(A = 0, B = 0.1, C = 0.6)

# build data-generating process function
draw <- function(arms, n) {
  data.frame(
    arm = rep(arms, each = n),
    outcome = rnorm(n * length(arms), mean = rep(means[arms], each = n), sd = 2)
  )
}

# start with a pilot of 30 observations per arm
pilot <- draw(c("A", "B", "C"), 30)
start <- seqbest_start(pilot, alpha = 0.05, beta = 0.2, psi1 = 0, psi2 = 0.5, mu0 = 0)

# sample 5 at a time (i.e., n' = 5) from each active arm until there is a decision
result <- seqbest_run(start, function(state, arms, round) draw(arms, 5))
result
#> seqbest experiment: done 
#> Design: alpha 0.05, beta 0.2, psi1 0, psi2 0.5, mu0 0, n0 30, m0 30
#>         h1 0.106, d1 20, h2 1.58, d2 1.54 (solver converged)
#> 
#>  arm n1 mean1 weighted_mean1  sd1  n2 mean2 weighted_mean2   status
#>    A 80 0.367          0.328 2.06   0    NA             NA  stopped
#>    B 45 0.103          0.162 1.57   0    NA             NA  stopped
#>    C 60 0.422          0.514 1.79 105 0.573          0.599 selected
#> 
#> Done: reject H0 for arm C. (Xbar 0.5139 + Ybar 0.5991) / 2 = 0.5565 >= mu0 + psi2/d2 = 0.3254.
```

The experimenter-provided parameters are:

- `mu0`: the known mean of the standard.
- `psi2`: the smallest improvement over `mu0` that you want to be able
  to detect, in the units of your outcome. Always set this yourself,
  because the right value depends on your outcome.
- `psi1`: an improvement over `mu0` that is too small to matter, below
  `psi2`. The design assumes the inferior treatments are no better than
  `mu0 + psi1`. In the language of the Ranking and Selection literature,
  `psi2` - `psi1` is the indifference zone (IZ) that is used to
  distinguish the best treatment from inferior treatments at a rate of
  1 - `beta`.
- `alpha` and `beta`: the type I error rate, and one minus the
  probability of correct selection when the best treatment is `psi2`
  above `mu0`.

## Manually updating, batch by batch

In a real experiment, outcomes usually arrive in batches. Add each batch
with `seqbest_add()`, and use `next_arms()` to see which arms to sample
next.

``` r
# check whether the pilot is already enough
state <- seqbest_add(start)

# "next_arms()" reports which arms still need to be sampled. 
next_arms(state)
#> [1] "A" "B" "C"

# Collect outcomes for those arms, then add them
new_batch <- draw(next_arms(state), 5)
head(new_batch, 3)
#>   arm    outcome
#> 1   A -0.7802373
#> 2   A  0.7527406
#> 3   A  0.4883298

# update "state" with the newest batch
state <- seqbest_add(state, new_batch)
state$message
#> [1] "Phase 1: sample arm(s) A, B, C."
```

Repeat until `next_arms(state)` is empty. The result is then in
`state$decision`, and `summary(state)` gives the numbers for each arm. A
batch needs only the columns `arm` and `outcome`. You can save the
experiment between batches with `saveRDS(state, "experiment.rds")`.

## Differences from the paper

**Design weights.** The procedure’s constants (h1, h2, d1 and d2) are
chosen to minimize the expected sample size. In Eq. 10 of the paper,
each arm’s phase 2 cost is weighted by its probability of being
selected, estimated from the pilot data. seqbest gives every arm the
same weight, 1/K for K arms. Pilot means are noisy, so estimated weights
can make the design change a lot from one pilot to the next. The error
rate constraints are the same as in the paper.

**Function names.** Some functions in the example in Online Appendix D.2
have been renamed:

| In the paper              | In seqbest        |
|---------------------------|-------------------|
| `initialize_experiment()` | `seqbest_start()` |
| `update_and_check()`      | `seqbest_add()`   |

`seqbest_add()` returns the updated state itself, so use
`state <- seqbest_add(state, new_batch)` where the paper has
`out <- update_and_check(...)` and `state <- out$state`.

## Citation

If you use seqbest, please cite the paper:

> Stamey W, Kelley K, Chattopadhyay B, Bandyopadhyay T (2026). Fast
> Selection from Multiple Treatments: A Sequential Method for Principled
> Digital Experimentation. *Information Systems Research*, Articles in
> Advance. <https://doi.org/10.1287/isre.2024.1537>

## Acknowledgments

Much of the code was written with Claude (Anthropic), under the
direction and review of the package author.

## License

MIT. See [LICENSE](LICENSE).
