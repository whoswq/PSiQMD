pimd_test(water_modes pimd_electrostatics)
set_tests_properties(pimd_water_modes PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" PROCESSORS 2)
