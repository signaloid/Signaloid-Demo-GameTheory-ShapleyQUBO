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

#include <stdint.h>
#include "kernel.h"

/**
 *	@brief	Calculate the ground state energy by enumerating all 2^N spin
 *		configurations. Feasible for N <= 21.
 *
 *	@param	mm		: Number of spins.
 *	@param	hIsing		: External field.
 *	@param	jIsing		: Coupling matrix.
 *	@return	double		: Ground state (minimum) energy.
 */
double
calculateGroundStateEnergyMonteCarlo(
	uint8_t         mm,
	const double *  hIsing,
	const double    jIsing[][kMaxSources]);

/**
 *	@brief	Calculate the Shapley value of source 0 via MC permutation sampling.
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
	GameContext *               game);

/**
 *	@brief	Calculate the Shapley value of source 0 via QUBO closed-form.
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
	GameContext *               game);
