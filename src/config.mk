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
# on the Reference core and BYPASS_CORE=ON on the bypass core, so it is left
# off when either is ON. Unset, empty or OFF leaves the modifier on.
ifeq ($(filter ON,$(strip $(REFERENCE_CORE)) $(strip $(BYPASS_CORE))),)
ENABLE_UNCERTAIN_TYPE_MODIFIER = ON
endif
