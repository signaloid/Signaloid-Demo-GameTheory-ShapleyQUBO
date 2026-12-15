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

#include <stddef.h>
#include <stdint.h>
#include <uxhw.h>
#include "shapley-qubo-uxhw.h"
#include "shapley-qubo-monte-carlo.h"

double
calculateGroundStateEnergyUxHw(
	uint8_t         mm,
	const double *  hIsing,
	const double    jIsing[][kMaxSources])
{
/*
 *	`__SIGNALOID_STDIO__` is defined by every Signaloid platform build: the
 *	platform's C library defines it in <stddef.h>, included above, and the
 *	other build variants pass it on the compiler command line. Native builds
 *	do not define it.
 */
#ifdef __SIGNALOID_STDIO__
	double minEnergy;

	/*
	 *	Signaloid platform path: create distributional spins, evaluate Hamiltonian,
	 *	and use UxHwDoubleArgmin to extract the exact ground state.
	 */
	uncertain double    spins[kMaxSources];
	double              spinSamples[2] = { -1.0, 1.0 };
	uncertain double    optimalSpins[kMaxSources];

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		spins[ii] = UxHwDoubleDistFromSamples(spinSamples, 2);
	}

	uncertain double energy = 0.0;

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		energy -= hIsing[ii] * spins[ii];
	}

	for (uint8_t ii = 0; ii < mm; ii++)
	{
		for (uint8_t jj = ii + 1; jj < mm; jj++)
		{
			energy -= jIsing[ii][jj] * spins[ii] * spins[jj];
		}
	}

	minEnergy = UxHwDoubleArgmin(energy, spins, (size_t) mm, optimalSpins);

	return minEnergy;

#else

	/*
	 *	Native build. `UxHwDoubleArgmin` is only meaningful on the Signaloid
	 *	platform: the compatibility library just returns the input energy.
	 *	Use the exhaustive search over all 2^N configurations instead.
	 */
	return calculateGroundStateEnergyMonteCarlo(mm, hIsing, jIsing);

#endif
}
