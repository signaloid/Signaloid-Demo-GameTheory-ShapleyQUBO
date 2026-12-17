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

#include <stdint.h>
#include <string.h>
#include <math.h>
#include "shapley-qubo-monte-carlo.h"
#include "kernel.h"

/**
 *	@brief	Generate a random permutation using the Fisher-Yates shuffle.
 *		Uses xorshift32 PRNG seeded from the permutation index.
 *
 *		Ref: Fisher & Yates (1938); Knuth (1969), TAOCP Vol. 2.
 *
 *	@param	perm		: Output permutation array.
 *	@param	sourceCount	: Number of elements.
 *	@param	seed		: RNG seed (typically the permutation index).
 */
static void
generateRandomPermutation(
	uint8_t *   perm,
	uint8_t     sourceCount,
	uint32_t    seed)
{
	/*
	 *	Initialize identity permutation.
	 */
	for (uint8_t ii = 0; ii < sourceCount; ii++)
	{
		perm[ii] = ii;
	}

	/*
	 *	Fisher-Yates shuffle using xorshift32.
	 */
	uint32_t rng = seed ^ 0xDEADBEEF;

	for (uint8_t ii = sourceCount; ii-- > 1; )
	{
		rng ^= rng << 13;
		rng ^= rng >> 17;
		rng ^= rng << 5;
		const uint8_t jj = (uint8_t) (rng % (ii + 1));

		const uint8_t tmp = perm[ii];

		perm[ii]    = perm[jj];
		perm[jj]    = tmp;
	}

	return;
}


/**
 *	@brief	Generate a stratified permutation for variance reduction.
 *
 *		Player 'fixedPlayer' is placed at position (seed % sourceCount);
 *		the remaining players are shuffled into the other positions.
 *
 *		Ref: Maleki et al. (2013), "Bounding the Estimation Error of
 *		Sampling-based Shapley Value Approximation."
 *
 *	@param	perm		: Output permutation array.
 *	@param	sourceCount	: Number of elements.
 *	@param	fixedPlayer	: Player to fix at a specific position.
 *	@param	seed		: RNG seed.
 */
static void
generateStratifiedPermutation(
	uint8_t *   perm,
	uint8_t     sourceCount,
	uint8_t     fixedPlayer,
	uint32_t    seed)
{
	const uint8_t fixedPos = (uint8_t) (seed % sourceCount);

	uint8_t others[kMaxSources];
	uint8_t otherCount = 0;

	for (uint8_t ii = 0; ii < sourceCount; ii++)
	{
		if (ii != fixedPlayer)
		{
			others[otherCount]  = ii;
			otherCount          += 1;
		}
	}

	/*
	 *	Fisher-Yates shuffle of 'others'.
	 */
	uint32_t rng = seed ^ 0x5A5A5A5A;

	for (uint8_t ii = otherCount; ii-- > 1; )
	{
		rng ^= rng << 13;
		rng ^= rng >> 17;
		rng ^= rng << 5;
		const uint8_t jj = (uint8_t) (rng % (ii + 1));

		const uint8_t tmp = others[ii];

		others[ii]  = others[jj];
		others[jj]  = tmp;
	}

	/*
	 *	Assemble the permutation with fixedPlayer at fixedPos.
	 */
	uint8_t otherIdx = 0;

	for (uint8_t ii = 0; ii < sourceCount; ii++)
	{
		if (ii == fixedPos)
		{
			perm[ii] = fixedPlayer;
		}
		else
		{
			perm[ii]    = others[otherIdx];
			otherIdx    += 1;
		}
	}

	return;
}

/**
 *	@brief	Fit a quadratic pseudo-Boolean model via least squares.
 *
 *		Uses the normal equations: (X^T X) beta = X^T y.
 *		Solves via Gaussian elimination with partial pivoting.
 *
 *		The design matrix X has k rows (sampled coalitions) and
 *		p = 1 + m + m*(m-1)/2 columns (constant + linear + quadratic).
 *
 *		Ref: Hammer & Holzman (1992), "Approximations of pseudo-Boolean functions."
 *
 *	@param	sourceCount	: Number of sources m.
 *	@param	coalitions	: Array of k coalition bitmasks.
 *	@param	values		: Array of k coalition values v(S).
 *	@param	sampleCount	: Number of sampled coalitions k.
 *	@param	constant	: Output constant term c.
 *	@param	aLinear		: Output linear coefficients a_i.
 *	@param	bQuadratic	: Output quadratic coefficients b_{ij}.
 *	@param	rSquared	: Output R-squared goodness of fit.
 */
static void
fitQuadraticLeastSquares(
	uint8_t     sourceCount,
	uint32_t *  coalitions,
	double *    values,
	uint32_t    sampleCount,
	double *    constant,
	double *    aLinear,
	double      bQuadratic[][kMaxSources],
	double *    rSquared)
{
	const uint16_t  mm  = sourceCount;
	const uint16_t  pp  = 1 + mm + mm * (mm - 1) / 2;

	/*
	 *	Build X^T X (pp x pp) and X^T y (pp x 1) incrementally.
	 *	Avoids storing the full k x pp design matrix.
	 */
	double  xtx[kQuadraticParams][kQuadraticParams];
	double  xty[kQuadraticParams];

	for (uint16_t ii = 0; ii < pp; ii++)
	{
		xty[ii] = 0.0;

		for (uint16_t jj = 0; jj < pp; jj++)
		{
			xtx[ii][jj] = 0.0;
		}
	}

	for (uint32_t tt = 0; tt < sampleCount; tt++)
	{
		/*
		 *	Build feature vector for coalition tt.
		 *	Column 0: constant (1.0)
		 *	Columns 1..m: indicator x_i
		 *	Columns m+1..p-1: interaction x_i * x_j for i < j
		 */
		double feats[kQuadraticParams];

		feats[0] = 1.0;

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			feats[1 + ii] = (coalitions[tt] & (1u << ii)) ? 1.0 : 0.0;
		}

		uint16_t idx = 1 + mm;

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			for (uint8_t jj = ii + 1; jj < mm; jj++)
			{
				feats[idx]  = feats[1 + ii] * feats[1 + jj];
				idx         += 1;
			}
		}

		/*
		 *	Accumulate X^T X and X^T y (upper triangle only for X^T X).
		 */
		for (uint16_t ii = 0; ii < pp; ii++)
		{
			xty[ii] += feats[ii] * values[tt];

			for (uint16_t jj = ii; jj < pp; jj++)
			{
				xtx[ii][jj] += feats[ii] * feats[jj];
			}
		}
	}

	/*
	 *	Symmetrize X^T X.
	 */
	for (uint16_t ii = 0; ii < pp; ii++)
	{
		for (uint16_t jj = 0; jj < ii; jj++)
		{
			xtx[ii][jj] = xtx[jj][ii];
		}
	}

	/*
	 *	Gaussian elimination with partial pivoting.
	 */
	double augmented[kQuadraticParams][kQuadraticParams + 1];

	for (uint16_t ii = 0; ii < pp; ii++)
	{
		for (uint16_t jj = 0; jj < pp; jj++)
		{
			augmented[ii][jj] = xtx[ii][jj];
		}

		augmented[ii][pp] = xty[ii];
	}

	for (uint16_t col = 0; col < pp; col++)
	{
		/*
		 *	Partial pivoting: find row with largest absolute value in column.
		 */
		uint16_t    maxRow  = col;
		double      maxVal  = fabs(augmented[col][col]);

		for (uint16_t row = col + 1; row < pp; row++)
		{
			if (fabs(augmented[row][col]) > maxVal)
			{
				maxVal  = fabs(augmented[row][col]);
				maxRow  = row;
			}
		}

		if (maxRow != col)
		{
			for (uint16_t jj = 0; jj <= pp; jj++)
			{
				const double tmp = augmented[col][jj];

				augmented[col][jj]      = augmented[maxRow][jj];
				augmented[maxRow][jj]   = tmp;
			}
		}

		if (fabs(augmented[col][col]) < 1e-12)
		{
			continue;
		}

		/*
		 *	Eliminate below pivot.
		 */
		for (uint16_t row = col + 1; row < pp; row++)
		{
			const double factor = augmented[row][col] / augmented[col][col];

			for (uint16_t jj = col; jj <= pp; jj++)
			{
				augmented[row][jj] -= factor * augmented[col][jj];
			}
		}
	}

	/*
	 *	Back substitution.
	 */
	double beta[kQuadraticParams];

	for (int16_t ii = (int16_t) pp - 1; ii >= 0; ii--)
	{
		beta[ii] = augmented[ii][pp];

		for (uint16_t jj = (uint16_t) ii + 1; jj < pp; jj++)
		{
			beta[ii] -= augmented[ii][jj] * beta[jj];
		}

		if (fabs(augmented[ii][ii]) > 1e-12)
		{
			beta[ii] /= augmented[ii][ii];
		}
		else
		{
			beta[ii] = 0.0;
		}
	}

	/*
	 *	Extract coefficients from beta vector.
	 */
	*constant = beta[0];

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		aLinear[ii] = beta[1 + ii];
	}

	uint16_t idx2 = 1 + mm;

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		for (uint8_t jj = ii + 1; jj < mm; jj++)
		{
			bQuadratic[ii][jj]  = beta[idx2];
			bQuadratic[jj][ii]  = beta[idx2];
			idx2                += 1;
		}
	}

	/*
	 *	Compute R-squared goodness of fit.
	 *	R^2 = 1 - SS_res / SS_tot
	 */
	double  ssRes   = 0.0;
	double  ssTot   = 0.0;
	double  yMean   = 0.0;

	for (uint32_t tt = 0; tt < sampleCount; tt++)
	{
		yMean += values[tt];
	}

	yMean /= (double) sampleCount;

	for (uint32_t tt = 0; tt < sampleCount; tt++)
	{
		double feats[kQuadraticParams];

		feats[0] = 1.0;

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			feats[1 + ii] = (coalitions[tt] & (1u << ii)) ? 1.0 : 0.0;
		}

		uint16_t fidx = 1 + mm;

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			for (uint8_t jj = ii + 1; jj < mm; jj++)
			{
				feats[fidx] = feats[1 + ii] * feats[1 + jj];
				fidx        += 1;
			}
		}

		double predicted = 0.0;

		for (uint16_t jj = 0; jj < pp; jj++)
		{
			predicted += beta[jj] * feats[jj];
		}

		ssRes   += (values[tt] - predicted) * (values[tt] - predicted);
		ssTot   += (values[tt] - yMean) * (values[tt] - yMean);
	}

	*rSquared = (ssTot > 1e-12) ? (1.0 - ssRes / ssTot) : 0.0;

	return;
}


double
calculateGroundStateEnergyMonteCarlo(
	uint8_t         mm,
	const double *  hIsing,
	const double    jIsing[][kMaxSources])
{
	double minEnergy = 1e30;

	const uint32_t configCount = 1u << mm;

	for (uint32_t config = 0; config < configCount; config++)
	{
		double  testEnergy = 0.0;
		int8_t  testSpins[kMaxSources];

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			testSpins[ii] = (config & (1u << ii)) ? 1 : -1;
		}

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			testEnergy -= hIsing[ii] * testSpins[ii];
		}

		for (uint8_t ii = 0; ii < mm; ii++)
		{
			for (uint8_t jj = ii + 1; jj < mm; jj++)
			{
				testEnergy -= jIsing[ii][jj] * testSpins[ii] * testSpins[jj];
			}
		}

		if (testEnergy < minEnergy)
		{
			minEnergy = testEnergy;
		}
	}

	return minEnergy;
}


/**
 *	@brief	Calculate Shapley value of source 0 via MC permutation sampling (output -S 2).
 *
 *		Estimates Shapley values by averaging marginal contributions
 *		over random (or stratified) orderings of players.
 *
 *		Ref: Castro et al. (2009), "Polynomial calculation of the Shapley value
 *		based on sampling."
 *		Ref: Maleki et al. (2013), for stratified sampling.
 *
 *	@param	parameters		: Kernel parameters.
 *	@param	game			: Pointer to game context.
 *	@return	double			: Shapley value of source 0.
 */
double
calculateShapleyMC(
	const KernelParameters *    parameters,
	GameContext *               game)
{
	const uint8_t   mm          = parameters->sourceCount;
	const uint32_t  permCount   = parameters->mcPermutations;

	double      shapleyAccum[kMaxSources];
	uint32_t    totalPerms = 0;

	memset(shapleyAccum, 0, sizeof(shapleyAccum));

	/*
	 *	Stratified sampling: for each stratum (player), fix that player
	 *	at a random position and shuffle the rest.
	 *	Ref: Maleki et al. (2013).
	 */
	if (parameters->useStratified)
	{
		const uint32_t permPerStratum = permCount / (uint32_t) mm;

		for (uint8_t stratum = 0; stratum < mm; stratum++)
		{
			for (uint32_t pp = 0; pp < permPerStratum; pp++)
			{
				uint8_t perm[kMaxSources];

				generateStratifiedPermutation(perm, mm, stratum, totalPerms + pp);

				uint32_t    coalition   = 0;
				double      prevQ       = evaluateValueFunction(0, game);

				for (uint8_t pos = 0; pos < mm; pos++)
				{
					const uint8_t idx = perm[pos];

					coalition |= (1u << idx);

					const double currQ = evaluateValueFunction(coalition, game);

					shapleyAccum[idx]   += currQ - prevQ;
					prevQ               = currQ;
				}

				totalPerms += 1;
			}
		}
	}

	/*
	 *	Remaining permutations (or all, if not stratified).
	 */
	while (totalPerms < permCount)
	{
		uint8_t perm[kMaxSources];

		generateRandomPermutation(perm, mm, totalPerms);

		uint32_t    coalition   = 0;
		double      prevQ       = evaluateValueFunction(0, game);

		for (uint8_t pos = 0; pos < mm; pos++)
		{
			const uint8_t idx = perm[pos];

			coalition |= (1u << idx);

			const double currQ = evaluateValueFunction(coalition, game);

			shapleyAccum[idx]   += currQ - prevQ;
			prevQ               = currQ;
		}

		totalPerms += 1;
	}

	/*
	 *	Return Shapley value for source 0.
	 */
	return shapleyAccum[0] / (double) permCount;
}


/**
 *	@brief	Calculate Shapley value of source 0 via QUBO closed-form (output -S 3).
 *
 *		Samples coalitions, fits a quadratic pseudo-Boolean approximation
 *		via least squares, and extracts Shapley values using the closed-form:
 *		  phi_i = a_i + (1/2) * SUM_{j != i} b_{ij}
 *
 *		Ref: Hammer & Holzman (1992), Theorem 1.
 *
 *	@param	parameters		: Kernel parameters.
 *	@param	game			: Pointer to game context.
 *	@return	double			: Shapley value of source 0.
 */
double
calculateShapleyQUBO(
	const KernelParameters *    parameters,
	GameContext *               game)
{
	const uint8_t mm = parameters->sourceCount;

	/*
	 *	Sample coalitions uniformly at random.
	 *	Required samples: k >= 5 * m^2 (heuristic for overdetermined system).
	 */
	const uint32_t  kSamples        = (uint32_t) (5 * (uint32_t) mm * (uint32_t) mm);
	const uint32_t  actualSamples   = (kSamples < kMaxCoalitionSamples) ? kSamples : kMaxCoalitionSamples;

	uint32_t    sampleCoalitions[kMaxCoalitionSamples];
	double      sampleValues[kMaxCoalitionSamples];

	uint32_t sampleRng = parameters->seed ^ 0xABCDEF01;

	for (uint32_t tt = 0; tt < actualSamples; tt++)
	{
		sampleRng   ^= sampleRng << 13;
		sampleRng   ^= sampleRng >> 17;
		sampleRng   ^= sampleRng << 5;

		sampleCoalitions[tt]    = sampleRng & ((1u << mm) - 1);
		sampleValues[tt]        = evaluateValueFunction(sampleCoalitions[tt], game);
	}

	/*
	 *	Fit quadratic model via least squares.
	 */
	double  fitConstant = 0.0;
	double  fitLinear[kMaxSources];
	double  fitQuad[kMaxSources][kMaxSources];
	double  rSquared = 0.0;

	memset(fitLinear, 0, sizeof(fitLinear));
	memset(fitQuad, 0, sizeof(fitQuad));

	fitQuadraticLeastSquares(
		mm,
		sampleCoalitions,
		sampleValues,
		actualSamples,
		&fitConstant,
		fitLinear,
		fitQuad,
		&rSquared
	);

	/*
	 *	Extract the closed-form Shapley value of source 0:
	 *	  phi_0 = a_0 + (1/2) * SUM_{j != 0} b_{0j}
	 *
	 *	Ref: Hammer & Holzman (1992), Theorem 1.
	 */
	double phi = fitLinear[0];

	for (uint8_t jj = 1; jj < mm; jj++)
	{
		phi += 0.5 * fitQuad[0][jj];
	}

	(void) fitConstant;

	return phi;
}
