pimd_test(qm pimd_models)
target_compile_definitions(test_pimd_qm PRIVATE QM_FIXTURE="${CMAKE_CURRENT_SOURCE_DIR}/fixtures")
