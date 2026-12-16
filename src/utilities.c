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
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdbool.h>
#include "utilities.h"
#include "common.h"

/**
 *	@brief	Check that only whitespace is left in a parsed argument.
 *
 *	@param	rest	: The text after the parsed number.
 *	@return		: `true` if `rest` is empty or whitespace, else `false`.
 */
static bool
isOnlyWhitespace(const char *  rest)
{
	while (isspace((unsigned char) *rest))
	{
		rest++;
	}

	return (*rest == '\0');
}

/**
 *	@brief	Parse a whole command-line argument as an `int`.
 *
 *		`parseIntChecked()` from the common routines reads the integer at
 *		the start of its argument and ignores the rest. A command-line
 *		value must be one integer, so here "2.5" and "10oops" are errors.
 *		Surrounding whitespace is allowed.
 *
 *	@param	argument	: The argument.
 *	@param	value		: Receives the value. Left unchanged on error.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
parseCommandLineInt(const char *  argument, int *  value)
{
	char *  end     = NULL;
	long    parsed  = 0;

	errno   = 0;
	parsed  = strtol(argument, &end, 10);

	if ((end == argument) || (errno == ERANGE) || (parsed < INT_MIN) || (parsed > INT_MAX) || !isOnlyWhitespace(end))
	{
		return kCommonConstantReturnTypeError;
	}

	*value = (int) parsed;

	return kCommonConstantReturnTypeSuccess;
}

static const uint8_t    kDefaultSourceCount     = 12;
static const uint32_t   kDefaultMCPermutations  = 2000;
static const uint8_t    kDefaultUseStratified   = 0;
static const uint32_t   kDefaultSeed            = 42;

void
printUsage(void)
{
	fprintf(stderr, "QUBO-Based Shapley Value Computation\n");
	fprintf(stderr, "Compares MC permutation sampling, QUBO closed-form, and UxHw distributional spins.\n");
	fprintf(stderr, "\n");
	printCommonUsage();
	fprintf(
		stderr,
		"	[-n, --source-count <number of spins/players: uint8 (Default: %u, Max: 21)>]\n"
		"	[-P, --mc-permutations <MC permutation count: uint32 (Default: %u, Max: 2000)>]\n"
		"	[-r, --stratified] (Use stratified permutation sampling for variance reduction.)\n"
		"	[-d, --seed <RNG seed: uint32 (Default: %u)>]\n",
		kDefaultSourceCount,
		kDefaultMCPermutations,
		kDefaultSeed
	);
	fprintf(stderr, "\n");
	fprintf(stderr, "Output indices (-S):\n");
	fprintf(stderr, "	0: Distributional Hamiltonian energy (UxHw spins)\n");
	fprintf(stderr, "	1: Ground state energy (minimum of the Ising Hamiltonian)\n");
	fprintf(stderr, "	2: Shapley value of source 0 (MC permutation sampling)\n");
	fprintf(stderr, "	3: Shapley value of source 0 (QUBO closed-form)\n");
	fprintf(stderr, "	4: Hamiltonian with 5%% distributional weights\n");
	fprintf(stderr, "	5: Hamiltonian with 20%% distributional weights\n");
	fprintf(stderr, "\n");

	return;
}

/**
 *	@brief	Set the default values for the command line arguments.
 *
 *	@param	arguments	: command line arguments pointer.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Older GCC versions have a bug which gives a spurious warning for the C universal zero
	 *	initializer `{0}`. Any workaround makes the code less portable or prevents the common code
	 *	from adding new fields to the `CommonCommandLineArguments` struct. Therefore, we surpress
	 *	this warning.
	 *
	 *	See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=53119.
	 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) {
			.sourceCount    = kDefaultSourceCount,
			.mcPermutations = kDefaultMCPermutations,
			.useStratified  = kDefaultUseStratified,
			.seed           = kDefaultSeed,
		},
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
	const char *    sourceCountArg      = NULL;
	const char *    mcPermutationsArg   = NULL;
	const char *    seedArg             = NULL;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	DemoOption options[] = {
		{ .opt = "n", .optAlternative = "source-count",    .hasArg = true,  .foundArg = &sourceCountArg,    .foundOpt = NULL                                                },
		{ .opt = "P", .optAlternative = "mc-permutations", .hasArg = true,  .foundArg = &mcPermutationsArg, .foundOpt = NULL                                                },
		{ .opt = "r", .optAlternative = "stratified",      .hasArg = false, .foundArg = NULL,               .foundOpt = (bool *) &arguments->kernelParameters.useStratified },
		{ .opt = "d", .optAlternative = "seed",            .hasArg = true,  .foundArg = &seedArg,           .foundOpt = NULL                                                },
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();

		exit(EXIT_SUCCESS);
	}

	if (arguments->common.isInputFromFileEnabled)
	{
		fprintf(stderr, "Reading inputs from CSV file is not currently supported\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Write to output file is not supported in MonteCarlo Mode.
	 */
	if (arguments->common.isWriteToFileEnabled && arguments->common.isMonteCarloMode)
	{
		fprintf(stderr, "Writing to output file is not supported in MonteCarlo Mode.\n");

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isVerbose)
	{
		fprintf(stderr, "Warning: Verbose mode not supported. Continuing in non-verbose mode.\n");
	}

	/*
	 *	If no output selected from CLA, set the print all value as default.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputVariableIndexMax;
	}

	/*
	 *	Selected output can never be greater than `kOutputVariableIndexMax`.
	 */
	if (arguments->common.outputSelect > kOutputVariableIndexMax)
	{
		fprintf(
			stderr,
			"Output select value (-S option) is greater than the possible number of outputs: Provided %zd. Max: %d\n",
			arguments->common.outputSelect,
			kOutputVariableIndexMax
		);

		return kCommonConstantReturnTypeError;
	}
	/*
	 *	When all outputs are selected, we cannot be in Monte Carlo mode.
	 */
	else if (arguments->common.outputSelect == kOutputVariableIndexMax)
	{
		if (arguments->common.isMonteCarloMode)
		{
			fprintf(stderr, "Error: Please select a single output when in Monte Carlo mode.\n");

			return kCommonConstantReturnTypeError;
		}
	}

	/*
	 *	Parse demo-specific options.
	 */
	if (sourceCountArg != NULL)
	{
		int sourceCount;

		if (parseCommandLineInt(sourceCountArg, &sourceCount) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: The source count must be an integer.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if ((sourceCount < 2) || (sourceCount > 21))
		{
			fprintf(stderr, "Error: The source count must be between 2 and 21.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.sourceCount = (uint8_t) sourceCount;
	}

	if (mcPermutationsArg != NULL)
	{
		int mcPermutations;

		if (parseCommandLineInt(mcPermutationsArg, &mcPermutations) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: The MC permutation count must be an integer.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if ((mcPermutations < 1) || (mcPermutations > 2000))
		{
			fprintf(stderr, "Error: The MC permutation count must be between 1 and 2000.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.mcPermutations = (uint32_t) mcPermutations;
	}

	if (seedArg != NULL)
	{
		int seed;

		if (parseCommandLineInt(seedArg, &seed) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: The seed must be an integer.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if (seed < 0)
		{
			fprintf(stderr, "Error: The seed must be non-negative.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.seed = (uint32_t) seed;
	}

	return kCommonConstantReturnTypeSuccess;
}
