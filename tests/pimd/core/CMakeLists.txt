foreach(case IN ITEMS evaluation data restart math element)
    pimd_test(${case} pimd_core)
endforeach()
pimd_test(control pimd_core pimd_ring_input)
