SOURCES =\
	main.c\
	utilities.c\
	common.c\
	kernel.c\
	shapley-qubo-uxhw.c\
	shapley-qubo-monte-carlo.c

# Uncertain type modifier: only values declared `uncertain double` are tracked.
# Measured 2.8x fewer instructions (Mercury 64, -S 6), outputs bit-identical.
# The modifier exists only on the UxHw cores. The build sets REFERENCE_CORE=ON
# on the Reference core, so it is left off there.
ifeq ($(strip $(REFERENCE_CORE)),)
ENABLE_UNCERTAIN_TYPE_MODIFIER = ON
endif
