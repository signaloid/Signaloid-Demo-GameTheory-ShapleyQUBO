/*
 *	Copyright (c) 2024-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#pragma once

#include <stdlib.h>
#include <stdint.h>
#include <uxhw.h>

/**
 *	@brief	Output distribution indices for the -S / --select-output flag.
 *		Each index selects a different output to trace.
 */
typedef enum
{
	kOutputVariableIndexHamiltonianEnergy = 0,
	kOutputVariableIndexGroundStateEnergy,
	kOutputVariableIndexShapleyMC,
	kOutputVariableIndexShapleyQUBO,
	kOutputVariableIndexWeights5pct,
	kOutputVariableIndexWeights20pct,
	kOutputVariableIndexMax,
} OutputVariableIndex;

/*
 *	Capacity constants.
 *	kMaxSources bounds the maximum number of spins/players.
 *	kQuadraticParams = 1 + 21 + 21*20/2 = 232 for the maximum quadratic model size.
 */
typedef enum
{
	kMaxSources             = 21,
	kMaxCoalitionSamples    = 2500,
	kQuadraticParams        = 232,
} CapacityLimit;

/*
 *	Game context for the value function callback.
 *	Stores the coefficients of the cooperative game.
 */
typedef struct
{
	uint8_t sourceCount;
	double  aLinear[kMaxSources];
	double  bQuadratic[kMaxSources][kMaxSources];
} GameContext;

/**
 *	@brief	Parameters consumed by the kernels. The caller populates it
 *		from the command-line arguments, so the kernels do not depend on
 *		the demo's `CommandLineArguments`.
 */
typedef struct
{
	uint8_t     sourceCount;
	uint32_t    mcPermutations;
	uint8_t     useStratified;
	uint32_t    seed;
} KernelParameters;

/**
 *	@brief	Evaluate the cooperative game value function v(S).
 *
 *		v(S) = SUM_{i in S} a_i + SUM_{i<j, both in S} b_{ij}
 *
 *		Ref: Boros & Hammer (2002), "Pseudo-Boolean Optimization."
 *
 *	@param	coalition	: Bitmask of the coalition.
 *	@param	ctx		: Pointer to GameContext.
 *	@return	double		: The value v(S).
 */
double
evaluateValueFunction(uint32_t coalition, void *  ctx);

/**
 *	@brief	Evaluate the Ising Hamiltonian using distributional spins.
 *		In UxHw mode this returns the full energy distribution. In Monte
 *		Carlo mode every `UxHw` call returns a single sample, so this
 *		returns one Monte Carlo sample of the energy.
 *
 *	@param	mm			: Number of spins.
 *	@param	hIsing			: External field h[N].
 *	@param	jIsing			: Coupling matrix J[N][N].
 *	@param	uncertaintyLevel	: Coefficient uncertainty (0.0 = none).
 *	@return	double			: The Hamiltonian energy.
 */
uncertain double
evaluateDistributionalHamiltonian(
	uint8_t         mm,
	const double *  hIsing,
	const double    jIsing[][kMaxSources],
	double          uncertaintyLevel);

/**
 *	@brief	UxHw-mode calculation kernel. Computes the selected output(s) once,
 *		using the distributional API where the output needs it.
 *
 *	@param	parameters		: Kernel parameters.
 *	@param	outputSelect		: Output to compute, or `kOutputVariableIndexMax` for all outputs.
 *	@param	outputVariables		: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples	: Single-element array that receives the selected output.
 */
void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples);

/**
 *	@brief	Monte Carlo calculation kernel. Runs
 *		`numberOfMonteCarloIterations` independent
 *		executions of the selected output and stores one sample per
 *		execution.
 *
 *	@param	parameters			: Kernel parameters.
 *	@param	outputSelect			: Output to compute. Must be a single output.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@param	outputVariables			: Array of size `kOutputVariableIndexMax` to fill.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles to fill.
 */
void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples);
