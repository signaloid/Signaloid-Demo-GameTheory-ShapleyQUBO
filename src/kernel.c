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

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <uxhw.h>
#include "kernel.h"
#include "shapley-qubo-uxhw.h"
#include "shapley-qubo-monte-carlo.h"

/**
 *	@brief	Evaluate the cooperative game value function v(S).
 *		Dispatches based on game type.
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
evaluateValueFunction(uint32_t coalition, void *  ctx)
{
	const GameContext * game    = (const GameContext *) ctx;
	double              value   = 0.0;

	for (uint8_t ii = 0; ii < game->sourceCount; ii++)
	{
		if (!(coalition & (1u << ii)))
		{
			continue;
		}

		value += game->aLinear[ii];

		for (uint8_t jj = ii + 1; jj < game->sourceCount; jj++)
		{
			if (coalition & (1u << jj))
			{
				value += game->bQuadratic[ii][jj];
			}
		}
	}

	return value;
}

/**
 *	@brief	Generate a random quadratic cooperative game from a seed.
 *
 *		v(S) = SUM_{i in S} a_i + SUM_{i<j, both in S} b_{ij}
 *
 *		Linear terms a_i in [-1, 1], quadratic terms b_{ij} in [-0.5, 0.5].
 *		Uses xorshift32 PRNG for deterministic generation.
 *
 *		Ref: Hammer & Holzman (1992), "Approximations of pseudo-Boolean functions."
 *
 *	@param	sourceCount	: Number of players m.
 *	@param	seed		: RNG seed.
 *	@param	game		: Output game context.
 */
static void
generateGameFromSeed(
	uint8_t         sourceCount,
	uint32_t        seed,
	GameContext *   game)
{
	uint32_t rng = seed;

	memset(game, 0, sizeof(GameContext));
	game->sourceCount = sourceCount;

	/*
	 *	Generate random linear terms a_i in [-1, 1].
	 */
	for (uint8_t ii = 0; ii < sourceCount; ii++)
	{
		rng                 ^= rng << 13;
		rng                 ^= rng >> 17;
		rng                 ^= rng << 5;
		game->aLinear[ii]   = ((double) (rng & 0xFFFF) / 32768.0) - 1.0;
	}

	/*
	 *	Generate random quadratic terms b_{ij} in [-0.5, 0.5].
	 *	Store symmetrically: b[i][j] = b[j][i].
	 */
	for (uint8_t ii = 0; ii < sourceCount; ii++)
	{
		for (uint8_t jj = ii + 1; jj < sourceCount; jj++)
		{
			rng ^= rng << 13;
			rng ^= rng >> 17;
			rng ^= rng << 5;
			game->bQuadratic[ii][jj]    = ((double) (rng & 0xFFFF) / 32768.0) - 0.5;
			game->bQuadratic[jj][ii]    = game->bQuadratic[ii][jj];
		}
	}

	return;
}

/**
 *	@brief	Convert a quadratic cooperative game to Ising parameters.
 *
 *		The game v(S) = SUM_i a_i x_i + SUM_{i<j} b_{ij} x_i x_j
 *		is converted to an Ising model H(s) = -SUM_i h_i s_i - SUM_{i<j} J_{ij} s_i s_j
 *		via x_i = (s_i + 1) / 2.
 *
 *		We negate the QUBO to turn maximization (v) into Ising minimization (H).
 *
 *		Ref: Boros & Hammer (2002); Lucas (2014), "Ising formulations of many NP problems."
 *
 *	@param	game		: Pointer to the game context.
 *	@param	hIsing		: Output external field h[N].
 *	@param	jIsing		: Output coupling matrix J[N][N] (upper triangular, i < j).
 *	@param	offset		: Output energy offset.
 */
static void
gameToIsing(
	const GameContext * game,
	double *            hIsing,
	double              jIsing[][kMaxSources],
	double *            offset)
{
	const uint8_t mm = game->sourceCount;

	/*
	 *	Negate for minimization: QUBO wants to maximize v(S),
	 *	Ising wants to minimize H(s).
	 *
	 *	qDiag[i] = -a_i, qOff[i][j] = -b_{ij}
	 */
	double  qDiag[kMaxSources];
	double  qOff[kMaxSources][kMaxSources];

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		qDiag[ii] = -game->aLinear[ii];
	}

	memset(qOff, 0, sizeof(qOff));

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		for (uint8_t jj = ii + 1; jj < mm; jj++)
		{
			qOff[ii][jj] = -game->bQuadratic[ii][jj];
		}
	}

	/*
	 *	QUBO -> Ising conversion. Substituting x_i = (s_i + 1) / 2 gives
	 *
	 *	  SUM_i q_{ii} x_i + SUM_{i<j} q_{ij} x_i x_j
	 *	    = SUM_i (q_{ii} / 2 + SUM_{j != i} q_{ij} / 4) s_i
	 *	      + SUM_{i<j} (q_{ij} / 4) s_i s_j + offset
	 *
	 *	H(s) carries a minus sign on both sums, so
	 *	  h_i = -(1/2) * q_{ii} - (1/4) * SUM_{j != i} q_{ij}
	 *	  J_{ij} = -(1/4) * q_{ij}
	 *	  offset = (1/2) * SUM_i q_{ii} + (1/4) * SUM_{i<j} q_{ij}
	 *	and H(s) + offset = -v(S). The minimum of H is the coalition of
	 *	greatest value.
	 */
	*offset = 0.0;

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		hIsing[ii] = -0.5 * qDiag[ii];

		for (uint8_t jj = 0; jj < mm; jj++)
		{
			if (jj != ii)
			{
				const double qij = (ii < jj) ? qOff[ii][jj] : qOff[jj][ii];

				hIsing[ii] -= 0.25 * qij;
			}
		}

		*offset += 0.5 * qDiag[ii];
	}

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		for (uint8_t jj = ii + 1; jj < mm; jj++)
		{
			jIsing[ii][jj]  = -0.25 * qOff[ii][jj];
			*offset         += 0.25 * qOff[ii][jj];
		}
	}

	return;
}

/**
 *	@brief	Evaluate the Ising Hamiltonian using distributional spins.
 *
 *		Each spin is a distributional variable over {-1, +1}, created
 *		via UxHwDoubleDistFromSamples. If uncertaintyLevel > 0, the Ising
 *		coefficients are also made distributional via UxHwDoubleUniformDist.
 *
 *		H(s) = -SUM_i h_i * s_i - SUM_{i<j} J_{ij} * s_i * s_j
 *
 *		On the Signaloid platform, UxHw propagates all distributions transparently.
 *		On local builds, the compat library returns scalar fallbacks.
 *
 *		Ref: Signaloid UxHw API documentation.
 *
 *	@param	mm		: Number of spins.
 *	@param	hIsing		: External field h[N].
 *	@param	jIsing		: Coupling matrix J[N][N].
 *	@param	uncertaintyLevel: Coefficient uncertainty (0.0 = none).
 *	@return	double		: The distributional Hamiltonian energy.
 */
uncertain double
evaluateDistributionalHamiltonian(
	uint8_t         mm,
	const double *  hIsing,
	const double    jIsing[][kMaxSources],
	double          uncertaintyLevel)
{
	/*
	 *	Copy Ising parameters to working arrays
	 *	(will be made distributional if uncertainty > 0).
	 */
	uncertain double    hWork[kMaxSources];
	uncertain double    jWork[kMaxSources][kMaxSources];

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		hWork[ii] = hIsing[ii];
	}

	memset(jWork, 0, sizeof(jWork));

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		for (uint8_t jj = ii + 1; jj < mm; jj++)
		{
			jWork[ii][jj] = jIsing[ii][jj];
		}
	}

	/*
	 *	Apply distributional uncertainty to coefficients.
	 *	Each coefficient gets a Uniform distribution centered at its
	 *	point estimate, with half-width proportional to uncertaintyLevel.
	 *
	 *	The bounds are computed from a non-negative half-width so that
	 *	min <= max holds for negative nominal values too. Passing min > max
	 *	to UxHwDoubleUniformDist yields a degenerate (NaN) distribution on
	 *	the Signaloid platform. The Ising coefficients here are signed, so
	 *	the naive nominal * (1 +/- uncertaintyLevel) form inverts the bounds
	 *	whenever nominal < 0.
	 *
	 *	UxHwDoubleUniformDist is available in both the compat library
	 *	(returns a random scalar in [min, max]) and the Signaloid platform
	 *	(creates a proper distributional variable). No #ifdef guard needed.
	 */
	if (uncertaintyLevel > 0.0)
	{
		for (uint8_t ii = 0; ii < mm; ii++)
		{
			const double    nominal     = hIsing[ii];
			const double    halfWidth   = fabs(nominal) * uncertaintyLevel;

			hWork[ii] = UxHwDoubleUniformDist(nominal - halfWidth, nominal + halfWidth);
		}

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			for (uint8_t jj = ii + 1; jj < mm; jj++)
			{
				const double    nominal     = jIsing[ii][jj];
				const double    halfWidth   = fabs(nominal) * uncertaintyLevel;

				jWork[ii][jj] = UxHwDoubleUniformDist(nominal - halfWidth, nominal + halfWidth);
			}
		}
	}

	/*
	 *	Create distributional spins.
	 *	Each spin is a discrete distribution over {-1, +1}.
	 *	UxHwDoubleDistFromSamples is available in both the compat library
	 *	(returns a random sample) and the Signaloid platform (creates a
	 *	distributional variable).
	 */
	uncertain double    spins[kMaxSources];
	double              spinSamples[2] = { -1.0, 1.0 };

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		spins[ii] = UxHwDoubleDistFromSamples(spinSamples, 2);
	}

	/*
	 *	Evaluate Hamiltonian using standard C arithmetic.
	 *	On the Signaloid platform, UxHw propagates all distributions
	 *	transparently, and the advanced dependency tracking (see
	 *	signaloid.yaml) accounts for each spin appearing in multiple terms,
	 *	so the accumulator is summed directly without breaking those
	 *	correlations.
	 */
	uncertain double energy = 0.0;

	/*
	 *	Factor each spin out of its row of terms: one multiply per
	 *	coupling instead of two.
	 */
	for (uint8_t ii = 0; ii < mm; ii++)
	{
		uncertain double rowField = hWork[ii];

		for (uint8_t jj = ii + 1; jj < mm; jj++)
		{
			rowField += jWork[ii][jj] * spins[jj];
		}

		energy -= spins[ii] * rowField;
	}

	return energy;
}


/**
 *	@brief	Calculate the selected output variables once.
 *
 *		Generates a synthetic quadratic game from the seed, converts
 *		to Ising model, and computes the selected outputs.
 *
 *		Output indices:
 *		  0: Distributional Hamiltonian energy (UxHw spins)
 *		  1: Ground state energy
 *		  2: Shapley value of source 0 (MC permutation sampling)
 *		  3: Shapley value of source 0 (QUBO closed-form)
 *		  4: Hamiltonian with 5% distributional weights
 *		  5: Hamiltonian with 20% distributional weights
 *		  6 (kOutputVariableIndexMax): All of the above
 *
 *	@param	parameters		: Kernel parameters.
 *	@param	outputSelect		: Output to compute, or `kOutputVariableIndexMax` for all outputs.
 *	@param	outputVariables		: The output variables array.
 *	@param	isMonteCarlo		: Use the Monte Carlo ground state kernel instead of the UxHw one.
 */
static void
calculateOutputsOnce(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	uncertain double *          outputVariables,
	bool                        isMonteCarlo)
{
	const bool      calculateAllOutputs = (outputSelect == kOutputVariableIndexMax);
	const uint8_t   mm = parameters->sourceCount;

	/*
	 *	Generate synthetic quadratic game (deterministic from seed).
	 */
	GameContext game;

	generateGameFromSeed(mm, parameters->seed, &game);

	/*
	 *	Convert game to Ising model for the UxHw paths.
	 *	Ref: Boros & Hammer (2002), Ising-QUBO equivalence.
	 */
	double  hIsing[kMaxSources];
	double  jIsing[kMaxSources][kMaxSources];
	double  isingOffset = 0.0;

	memset(jIsing, 0, sizeof(jIsing));
	gameToIsing(&game, hIsing, jIsing, &isingOffset);

	/*
	 *	Output 0: Distributional Hamiltonian energy.
	 *	UxHw distributional spins with scalar coefficients.
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexHamiltonianEnergy))
	{
		outputVariables[kOutputVariableIndexHamiltonianEnergy] = evaluateDistributionalHamiltonian(mm, hIsing, jIsing, 0.0);
	}

	/*
	 *	Output 1: Ground state energy.
	 *	UxHwDoubleArgmin in UxHw mode, brute-force enumeration in Monte Carlo mode.
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexGroundStateEnergy))
	{
		outputVariables[kOutputVariableIndexGroundStateEnergy] = isMonteCarlo
		    ? calculateGroundStateEnergyMonteCarlo(mm, hIsing, jIsing)
		    : calculateGroundStateEnergyUxHw(mm, hIsing, jIsing);
	}

	/*
	 *	Output 2: Shapley value of source 0 via MC permutation sampling.
	 *	Ref: Castro et al. (2009).
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexShapleyMC))
	{
		outputVariables[kOutputVariableIndexShapleyMC] = calculateShapleyMC(parameters, &game);
	}

	/*
	 *	Output 3: Shapley value of source 0 via QUBO closed-form.
	 *	Ref: Hammer & Holzman (1992).
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexShapleyQUBO))
	{
		outputVariables[kOutputVariableIndexShapleyQUBO] = calculateShapleyQUBO(parameters, &game);
	}

	/*
	 *	Output 4: Hamiltonian with 5% distributional weights.
	 *	Each coefficient c is Uniform(c - 0.05 |c|, c + 0.05 |c|).
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexWeights5pct))
	{
		outputVariables[kOutputVariableIndexWeights5pct] = evaluateDistributionalHamiltonian(mm, hIsing, jIsing, 0.05);
	}

	/*
	 *	Output 5: Hamiltonian with 20% distributional weights.
	 *	Each coefficient c is Uniform(c - 0.20 |c|, c + 0.20 |c|).
	 */
	if (calculateAllOutputs || (outputSelect == kOutputVariableIndexWeights20pct))
	{
		outputVariables[kOutputVariableIndexWeights20pct] = evaluateDistributionalHamiltonian(mm, hIsing, jIsing, 0.20);
	}

	return;
}

void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples)
{
	calculateOutputsOnce(parameters, outputSelect, outputVariables, false);

	if (outputSelect != kOutputVariableIndexMax)
	{
		monteCarloOutputSamples[0] = (double) outputVariables[outputSelect];
	}

	return;
}

void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples)
{
	for (size_t ii = 0; ii < numberOfMonteCarloIterations; ++ii)
	{
		calculateOutputsOnce(parameters, outputSelect, outputVariables, true);
		monteCarloOutputSamples[ii] = (double) outputVariables[outputSelect];
	}

	return;
}
