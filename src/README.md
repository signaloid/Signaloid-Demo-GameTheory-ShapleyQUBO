# Source code

## main.c
Entry point. It parses the command-line arguments, calls the UxHw or the
Monte Carlo kernel, and prints the results.

## kernel.c/h
These define the output layout (`OutputVariableIndex`), the kernel inputs
(`KernelParameters`) and the game (`GameContext`). They contain the shared
steps: the game generated from the seed, its conversion to an Ising model, the
value function, and the Hamiltonian over distributional spins. They also
contain the kernel entry points `calculateOutputUxHw()` and
`calculateOutputMonteCarlo()`, which compute the selected outputs.

## shapley-qubo-uxhw.c/h
These contain the UxHw ground-state kernel. On the Signaloid platform, where
`__SIGNALOID_STDIO__` is defined, it uses `UxHwDoubleArgmin`. The native build
calls the exhaustive search in `shapley-qubo-monte-carlo.c` instead.

## shapley-qubo-monte-carlo.c/h
These contain the exhaustive ground-state search over all 2^N spin
configurations, the permutation-sampling Shapley estimator, and the
least-squares quadratic fit behind the closed-form Shapley value.

## utilities.c/h
These contain utility methods for parsing, setting, and reporting
the usage of demo-specific command-line arguments of C/C++ demo applications.
These methods call similar methods from `common.c` for handling
command-line arguments common to all of our C/C++ demo applications.

## common.c/h
These contain utility methods for parsing, setting, and reporting
the usage of command-line arguments common to all of our C/C++ demo applications,
as well as other methods that we commonly use across our
C/C++ demo applications, e.g., standard methods for I/O handling. These
source files are symlinks to the original files contained in the repository
[Signaloid-Demo-CommonUtilityRoutines](https://github.com/signaloid/Signaloid-Demo-CommonUtilityRoutines)
which is included as a submodule in `submodules/common`.

## uxhw.c/h
These contain methods that implement the probabilistic versions of the methods
in the UxHw API (e.g., `UxHwDoubleGaussDist`) and uses the GNU Scientific Library (GSL)
random number generators to achieve that. This allows building our C/C++ demo applications
natively (i.e., on conventional architectures) and running native Monte Carlo evaluations
of our C/C++ demo applications without modifying the source code.
These source files are symlinks to the original files and are contained in the repository
[Signaloid-Demo-UxHwCompatibilityForNativeExecution](https://github.com/signaloid/Signaloid-Demo-UxHwCompatibilityForNativeExecution)
which is included as a submodule in `submodules/compat`.

## config.mk
Signaloid cores use this file to identify the source codes they will use when
building the C/C++ demo application.

# To Build Natively on Non-Signaloid Platforms
From the repository root, run:
```
make local-build
```
This builds the executable `demo-native-mc`. See the top-level `README.md`
for the prerequisites on Linux and macOS.
