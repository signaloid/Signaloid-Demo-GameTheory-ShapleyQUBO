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

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>
#include <stdbool.h>
#include <uxhw.h>
#include "utilities.h"
#include "kernel.h"
#include "common.h"


int
main(int argc, char *  argv[])
{
	CommandLineArguments        arguments = (CommandLineArguments) { 0 };
	uncertain double            outputVariables[kOutputVariableIndexMax]        = { 0 };
	const char *                outputVariableNames[kOutputVariableIndexMax]    = {
		[kOutputVariableIndexHamiltonianEnergy] = "hamiltonianEnergy",
		[kOutputVariableIndexGroundStateEnergy] = "groundStateEnergy",
		[kOutputVariableIndexShapleyMC]         = "shapleyMC",
		[kOutputVariableIndexShapleyQUBO]       = "shapleyQUBO",
		[kOutputVariableIndexWeights5pct]       = "weightsEnergy5pct",
		[kOutputVariableIndexWeights20pct]      = "weightsEnergy20pct",
	};
	const char *                outputVariableDescriptions[kOutputVariableIndexMax] = {
		[kOutputVariableIndexHamiltonianEnergy] = "Distributional Hamiltonian energy",
#ifdef __SIGNALOID_STDIO__
		[kOutputVariableIndexGroundStateEnergy] = "Ground state energy (UxHwDoubleArgmin)",
#else
		[kOutputVariableIndexGroundStateEnergy] = "Ground state energy (exhaustive search)",
#endif
		[kOutputVariableIndexShapleyMC]         = "Shapley value source 0 (MC permutation)",
		[kOutputVariableIndexShapleyQUBO]       = "Shapley value source 0 (QUBO closed-form)",
		[kOutputVariableIndexWeights5pct]       = "Hamiltonian with 5% distributional weights",
		[kOutputVariableIndexWeights20pct]      = "Hamiltonian with 20% distributional weights",
	};
	kOutputVariableTypeIndex    outputVariableTypes[kOutputVariableIndexMax] = {
		[kOutputVariableIndexHamiltonianEnergy] = kOutputVariableTypeDistribution,
		[kOutputVariableIndexGroundStateEnergy] = kOutputVariableTypeScalar,
		[kOutputVariableIndexShapleyMC]         = kOutputVariableTypeScalar,
		[kOutputVariableIndexShapleyQUBO]       = kOutputVariableTypeScalar,
		[kOutputVariableIndexWeights5pct]       = kOutputVariableTypeDistribution,
		[kOutputVariableIndexWeights20pct]      = kOutputVariableTypeDistribution,
	};
	const char *                applicationDescription          = "QUBO-Based Shapley Value Computation";
	double *                    monteCarloOutputSamples         = NULL;
	MeanAndVariance             monteCarloOutputMeanAndVariance = { 0 };
	clock_t                     start = 0;
	clock_t                     end;
	clock_t                     cpuTimeInClockTicks = 0;

	/*
	 *	Get command line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	MonteCarlo output samples are used even in the UxHw use case to store
	 *	the selected output.
	 */
	monteCarloOutputSamples = (double *) checkedMalloc(
		arguments.common.numberOfMonteCarloIterations * sizeof(double),
		__FILE__,
		__LINE__
	);

	/*
	 *	Start timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		start = clock();
	}

	/*
	 *	Dispatch to the mode-specific kernel. The Monte Carlo loop lives inside
	 *	`calculateOutputMonteCarlo`. UxHw mode runs a single distributional
	 *	execution inside `calculateOutputUxHw`. The kernel generates its own
	 *	synthetic game from the seed, so no input distributions are needed.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			arguments.common.numberOfMonteCarloIterations,
			outputVariables,
			monteCarloOutputSamples
		);

		/*
		 *	If not doing UxHw version, then approximate the cost of the third phase of
		 *	Monte Carlo (post-processing), by calculating the mean and variance.
		 */
		monteCarloOutputMeanAndVariance = calculateMeanAndVarianceOfDoubleSamples(
			monteCarloOutputSamples,
			arguments.common.numberOfMonteCarloIterations
		);
		outputVariables[arguments.common.outputSelect] = monteCarloOutputMeanAndVariance.mean;
	}
	else
	{
		calculateOutputUxHw(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			outputVariables,
			monteCarloOutputSamples
		);
	}

	/*
	 *	Stop timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		end                 = clock();
		cpuTimeInClockTicks = end - start;
	}

	/*
	 *	Print json outputs if in JSON output mode.
	 */
	if (arguments.common.isOutputJSONMode)
	{
		printJSONFormattedOutput(
			&arguments.common,
			monteCarloOutputSamples,
			(double *) outputVariables,
			outputVariableDescriptions,
			kOutputVariableIndexMax,
			applicationDescription,
			outputVariableTypes
		);
	}
	/*
	 *	Print human-consumable output if not in JSON output mode.
	 */
	else
	{
#ifdef ENABLE_UNCERTAIN_TYPE_MODIFIER

		if (!arguments.common.isMonteCarloMode)
		{
			/*
			 *	The shared printer takes `double *`, which strips the distribution
			 *	of an `uncertain double`. Print the Ux strings locally, in the same
			 *	format and order as the shared printer.
			 */
			size_t  lowerBound;
			size_t  upperBound;

			determineIndexRangeOfSelectedOutputs(&arguments.common, kOutputVariableIndexMax, &lowerBound, &upperBound);

			for (size_t ii = lowerBound; ii < upperBound; ii++)
			{
				printf("%s: %" SignaloidUncertainModifier "lf\n", outputVariableDescriptions[ii], outputVariables[ii]);
			}
		}
		else
#endif
		{
			printHumanConsumableOutput(
				&arguments.common,
				kOutputVariableIndexMax,
				(double *) outputVariables,
				outputVariableNames,
				outputVariableDescriptions,
				monteCarloOutputSamples,
				outputVariableTypes
			);
		}
	}

	/*
	 *	Print timing result.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %" SignaloidParticleModifier "lf seconds\n", ((double) cpuTimeInClockTicks) / CLOCKS_PER_SEC);
	}

	/*
	 *	Write output data.
	 */
	if (arguments.common.isWriteToFileEnabled)
	{
		if (writeOutputDoubleDistributionsToCSV(
				arguments.common.outputFilePath,
				(double *) outputVariables,
				outputVariableNames,
				kOutputVariableIndexMax
		))
		{
			fprintf(stderr, "Error: Could not write to output CSV file \"%s\".\n", arguments.common.outputFilePath);

			return EXIT_FAILURE;
		}
	}

	/*
	 *	Save Monte Carlo outputs in an output file.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			((uint64_t) cpuTimeInClockTicks) * 1000000 / CLOCKS_PER_SEC,
			arguments.common.numberOfMonteCarloIterations
		);
	}

	/*
	 *	Free dynamically-allocated memory.
	 */
	free(monteCarloOutputSamples);

	return EXIT_SUCCESS;
}
