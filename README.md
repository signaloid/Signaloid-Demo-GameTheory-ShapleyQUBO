[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-GameTheory-ShapleyQUBO#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-GameTheory-ShapleyQUBO#gh-light-mode-only)

# QUBO-Based Shapley Values

Shapley values of a quadratic cooperative game, by permutation sampling and by a QUBO closed form, and the game's energy over all coalitions as an Ising Hamiltonian over distributional spins.

## Overview

The Shapley value splits the value of a cooperative game among its players by what each one adds [1]. For a game with $N$ players, the exact value averages each player's marginal contribution over all $N!$ orderings, so in practice it is estimated. When the game's value function is quadratic in the coalition membership, it is a QUBO (quadratic unconstrained binary optimization) function, and both the Shapley value and the game's optimum have a closed form or a direct search.

This application generates a random quadratic cooperative game from a seed and computes:

- the Shapley value of one player by permutation sampling [3],
- the same Shapley value from a least-squares quadratic fit and its closed form [2],
- the game's Ising Hamiltonian [4, 5] evaluated over spins that are each a distribution over $\{-1, +1\}$, which gives the distribution of the energy over all $2^N$ spin configurations in one pass.

When running on the Signaloid UxHw acceleration platform, each spin is a distribution, and a single evaluation of the Hamiltonian gives the full energy distribution with no sampling loop. The same source code also runs natively as a Monte Carlo simulation, using the UxHw® compatibility layer with the GNU Scientific Library (GSL), where each evaluation sees one random spin configuration.

### Features

This application calculates:
- **Hamiltonian energy**: The distribution of the Ising energy when every spin configuration is equally likely.
- **Ground state energy**: The minimum of the Ising energy over all spin configurations, which belongs to the coalition of greatest value.
- **Shapley value**: The Shapley value of player 0, by permutation sampling and by the QUBO closed form.
- **Hamiltonian energy with uncertain weights**: The energy distribution when every Ising coefficient is also uncertain, by ±5 percent or ±20 percent.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-GameTheory-ShapleyQUBO.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

### Choosing a core

The default core, a C0Pro Mercury core at precision 64, gives accurate results for every output. These results were checked against native Monte Carlo and against exact values from an exhaustive search over all spin configurations:

| Core type | Outputs it supports |
|---|---|
| Mercury | All. `-S 1` uses `UxHwDoubleArgmin` and gives the exact ground state. At precision 64 the variance of each energy output (`-S 0`, `-S 4`, `-S 5`) is within 0.2 percent of the exact value, and the distributions converge as the precision grows. |
| Athens, Rome | `-S 2` and `-S 3` only. `-S 1`, and therefore the default all-outputs run, stops with an error, because these cores do not support `UxHwDoubleArgmin`. The energy distributions are wrong: Athens gives a symmetric distribution, while the exact one is skewed, and it does not improve with precision. Rome gives about 3 to 10 times the exact variance. |
| Jupiter | Not suitable. The energy outputs exceed the memory of a Jupiter core. |
| Europa | Not suitable. The energy distribution collapses to a single point at 0. |

The energy is a sum of products of the same spins, so a core must track how each spin's terms depend on each other. Mercury does so with `DependencyTracking: Advanced`.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using GSL to generate samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw compatibility shim in `submodules/compat`. Run `make clean` to remove the build artifacts.

### Execution

Run in Monte Carlo mode with 100,000 iterations for the Hamiltonian energy:
```bash
./demo-native-mc -M 100000 -S 0
```

The results are in `data.out`.
The first line has the execution time in microseconds.
The next lines have the 100,000 output samples.
Monte Carlo mode needs a single output (`-S 0` to `-S 5`).

> **Note:** Without `-M`, the native build evaluates each output once, with a *single sample* from the compatibility layer, so a distribution output prints the energy of one random spin configuration. The distributional result comes from running on the Signaloid platform. Use Monte Carlo mode (`-M N`) for a representative native result.

## Command-line options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-S` | `--select-output` | int | all outputs | Select an output, 0 to 5, or 6 for all outputs. See [Outputs](#outputs) |
| `-n` | `--source-count` | int | 12 | Number of players (spins), 2 to 21 |
| `-P` | `--mc-permutations` | int | 2000 | Number of permutations for the permutation-sampling Shapley value (`-S 2`), 1 to 2000 |
| `-r` | `--stratified` | flag | false | Use stratified permutation sampling for `-S 2` |
| `-d` | `--seed` | int | 42 | Seed of the generated game |
| `-o` | `--output` | string | - | Write the outputs to a CSV file. Not supported with `-M` |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo iterations (only needed for local execution) |
| `-T` | `--time` | flag | false | Print the execution time of the kernel |
| `-j` | `--json` | flag | false | Print the outputs in JSON format |
| `-h` | `--help` | flag | false | Display the help message |

**Note**: When running on Signaloid's platform, do not set `-M`. The platform's distribution arithmetic gives the output distributions in a single execution, and `-M` selects the sample-statistics path, which would report a variance of zero.

## Outputs

| `-S` | Output | Type | Description |
|------|--------|------|-------------|
| 0 | `hamiltonianEnergy` | Distribution | Ising energy of the game with every spin uniform over $\{-1, +1\}$. |
| 1 | `groundStateEnergy` | Scalar | Minimum Ising energy over all $2^N$ spin configurations, by `UxHwDoubleArgmin` on the Signaloid platform and by exhaustive search in the native build. |
| 2 | `shapleyMC` | Scalar | Shapley value of player 0, by permutation sampling. |
| 3 | `shapleyQUBO` | Scalar | Shapley value of player 0, by a least-squares quadratic fit and the closed form. |
| 4 | `weightsEnergy5pct` | Distribution | As `-S 0`, with every Ising coefficient uniform within ±5 percent of its value. |
| 5 | `weightsEnergy20pct` | Distribution | As `-S 0`, with every Ising coefficient uniform within ±20 percent of its value. |
| 6 | All outputs (default) | | |

The program prints each output with a longer description, for example "Distributional Hamiltonian energy" for `-S 0`. For `-S 1` the description names the method of the build: "Ground state energy (UxHwDoubleArgmin)" on the Signaloid platform and "Ground state energy (exhaustive search)" in the native build.

## Model

### The game

The game has $N$ players (default 12). The value of a coalition $S$ is

$$v(S) = \sum_{i \in S} a_i + \sum_{i < j,\ i, j \in S} b_{ij}$$

with linear terms $a_i$ in $[-1, 1]$ and pairwise terms $b_{ij}$ in $[-0.5, 0.5]$, drawn from a xorshift generator seeded by `-d`. The same seed always gives the same game.

### Shapley value

The Shapley value of player $i$ is its marginal contribution $v(S \cup \{i\}) - v(S)$, averaged over all orderings of the players, where $S$ is the set of players before $i$ [1].

- **Permutation sampling** (`-S 2`) averages the marginal contributions over `-P` random orderings [3]. With `-r`, the orderings are stratified by the position of each player.
- **QUBO closed form** (`-S 3`) samples $5N^2$ coalitions, fits the quadratic model above to their values by least squares, and evaluates the closed form for a quadratic game [2]:

$$\phi_i = a_i + \tfrac{1}{2} \sum_{j \neq i} b_{ij}$$

The generated game is quadratic, so the fit recovers it and `-S 3` is exact. `-S 2` has the error of a sample of 2000 orderings.

### Ising model

Maximizing $v$ is minimizing $-v$. Substituting $x_i = (s_i + 1)/2$ for the membership $x_i \in \{0, 1\}$ turns $-v$ into an Ising model over spins $s_i \in \{-1, +1\}$ [4, 5]:

$$H(s) = -\sum_i h_i s_i - \sum_{i < j} J_{ij} s_i s_j$$

with $h_i = \tfrac{1}{2} a_i + \tfrac{1}{4} \sum_{j \neq i} b_{ij}$ and $J_{ij} = \tfrac{1}{4} b_{ij}$. Then $H(s) = C - v(S)$ for the coalition $S$ of players with spin $+1$, where $C = \tfrac{1}{2} \sum_i a_i + \tfrac{1}{4} \sum_{i<j} b_{ij}$ is a constant (6.3828 for the default game) that is left out.

- **Hamiltonian energy** (`-S 0`): every spin is a distribution with mass 1/2 at $-1$ and at $+1$, so $H$ is the distribution of the energy over all $2^N$ configurations, equally weighted. Its mean is 0 and its variance is $\sum_i h_i^2 + \sum_{i<j} J_{ij}^2$.
- **Ground state energy** (`-S 1`): the minimum of $H$ over all configurations, the lower end of the support of `-S 0`. It is $C - v_{\max}$, where $v_{\max}$ is the value of the coalition of greatest value. For the default game, $v_{\max} = 24.8403$ and the ground state energy is −18.4575.
- **Uncertain weights** (`-S 4`, `-S 5`): every $h_i$ and $J_{ij}$ is also uniform on $[c - u|c|, c + u|c|]$ around its value $c$, with $u = 0.05$ or $0.20$. Each coefficient's half-width is taken from its magnitude, so the bounds stay ordered for negative coefficients.

## Implementation details

### One model, two backends

The Hamiltonian in `kernel.c` is written once, against the UxHw API, and both kernels call it:

- **Monte Carlo** (native build, GSL compatibility layer): `UxHwDoubleDistFromSamples` and `UxHwDoubleUniformDist` return one random sample, so each iteration evaluates the energy of one random configuration.
- **Distributional** (Signaloid platform): the same calls create distributions, so a single evaluation gives the distribution of the energy.

The energy is accumulated row by row, $-s_i (h_i + \sum_{j > i} J_{ij} s_j)$, so that each spin is factored out of its row of couplings.

`-S 1` to `-S 3` are deterministic. On the Signaloid platform, the UxHw kernel builds the energy over distributional spins and calls `UxHwDoubleArgmin`, which returns the minimum energy and the spins that reach it. The compatibility layer has no meaningful `UxHwDoubleArgmin`, so the native build searches all $2^N$ configurations instead. The choice is made at compile time on `__SIGNALOID_STDIO__`, which every Signaloid platform build defines.

The values that carry a distribution are declared `uncertain double`, with `ENABLE_UNCERTAIN_TYPE_MODIFIER = ON` in `src/config.mk`, so the Signaloid platform tracks only those. In the native build the modifier expands to nothing.

## Expected results

Native Monte Carlo, 100,000 iterations, `GSL_RNG_SEED=1`, default arguments (12 players, seed 42):

| `-S` | Output | Mean | Variance | Exact |
|------|--------|------|----------|-------|
| 0 | `hamiltonianEnergy` | −0.0055 | 18.64 | mean 0, variance 18.783 |
| 1 | `groundStateEnergy` | −18.457535 | | −18.457535 |
| 2 | `shapleyMC` | 0.862072 | | 0.886703 |
| 3 | `shapleyQUBO` | 0.886703 | | 0.886703 |
| 4 | `weightsEnergy5pct` | 0.0086 | 18.65 | mean 0, variance 18.798 |
| 5 | `weightsEnergy20pct` | 0.0104 | 18.88 | mean 0, variance 19.033 |

The Monte Carlo means are within the standard error of about 0.014 of zero.

**The closed form is exact, and sampling is not.** The generated game is quadratic, so the QUBO closed form gives the exact Shapley value, 0.886703. Permutation sampling with 2000 orderings is 2.8 percent low.

**The energy distribution contains the ground state.** The minimum of the 100,000 energy samples of `-S 0` is −18.457535, the ground state energy of `-S 1`. With 12 spins there are only 4096 configurations, so the samples reach all of them.

**Uncertain weights widen the energy only slightly.** Uniform coefficients within ±20 percent raise the variance of the energy by $u^2/3$, about 1.3 percent. The spins dominate the spread.

## Repository structure

```
.
├── README.md                        # This file
├── Makefile                         # Native Monte Carlo build (make local-build)
├── signaloid.yaml                   # Signaloid platform configuration
├── src/
│   ├── main.c                       # Entry point and output handling
│   ├── kernel.c                     # Game, Ising conversion, Hamiltonian, kernel entry points
│   ├── shapley-qubo-uxhw.c          # UxHw ground-state kernel
│   ├── shapley-qubo-monte-carlo.c   # Ground-state search, permutation sampling, quadratic fit
│   ├── utilities.c                  # Command-line parsing
│   └── config.mk                    # Source list for the Signaloid build
└── submodules/
    ├── common/                      # Command-line parsing and output routines
    └── compat/                      # UxHw compatibility layer for native builds
```

## References

1. L. S. Shapley, "A value for n-person games," in *Contributions to the Theory of Games*, vol. II, Annals of Mathematics Studies 28, pp. 307–317, Princeton University Press, 1953.
2. P. L. Hammer and R. Holzman, "Approximations of pseudo-Boolean functions; applications to game theory," *ZOR – Methods and Models of Operations Research*, vol. 36, pp. 3–21, 1992.
3. J. Castro, D. Gómez and J. Tejada, "Polynomial calculation of the Shapley value based on sampling," *Computers and Operations Research*, vol. 36, no. 5, pp. 1726–1730, 2009.
4. E. Boros and P. L. Hammer, "Pseudo-Boolean optimization," *Discrete Applied Mathematics*, vol. 123, pp. 155–225, 2002.
5. A. Lucas, "Ising formulations of many NP problems," *Frontiers in Physics*, vol. 2, 2014. [DOI: 10.3389/fphy.2014.00005](https://doi.org/10.3389/fphy.2014.00005)
6. [Signaloid Developer Documentation](https://docs.signaloid.io)
7. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)

## License

See [LICENSE](LICENSE).
