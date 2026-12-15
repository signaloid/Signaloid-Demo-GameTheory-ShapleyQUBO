SOURCES =\
	main.c\
	utilities.c\
	common.c\
	kernel.c\
	shapley-qubo-uxhw.c\
	shapley-qubo-monte-carlo.c

# Uncertain type modifier: only values declared `uncertain double` are tracked.
# Measured 2.8x fewer instructions (Mercury 64, -S 6), outputs bit-identical.
ENABLE_UNCERTAIN_TYPE_MODIFIER = ON
