# Develop Solvers {#dev_solvers}

The [solver factory](../../../../../src/nad/solvers/src/SolverFactory.cpp) selects the implementation named in the input. For the fixed-step NAD solver, follow the [kernel assembly](../../../../../src/nad/solvers/src/NAD_Kernel.cpp) to see where propagation and forces are evaluated. The [FMO regression](../../../../../tests/nad/resume_mode/fmo/run.sh) exercises a trajectory and its restart.
