include(${DISCAMB_MODULES_DIR}/add_example_exec.cmake)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/build/examples)

ADD_SUBDIRECTORY(assign_atom_types)
ADD_SUBDIRECTORY(cif_res)
ADD_SUBDIRECTORY(compare_adps)
ADD_SUBDIRECTORY(compare_tsc)
ADD_SUBDIRECTORY(example_02_form_factors)
ADD_SUBDIRECTORY(extract_res_from_cif)
#ADD_SUBDIRECTORY(fast_scattering_calculator)
ADD_SUBDIRECTORY(fragHarMacromol)
ADD_SUBDIRECTORY(harBankMaker)
ADD_SUBDIRECTORY(harFF)
ADD_SUBDIRECTORY(lab)
ADD_SUBDIRECTORY(discamb_ff)
ADD_SUBDIRECTORY(pre_lsq)
ADD_SUBDIRECTORY(sf_calculator)
ADD_SUBDIRECTORY(tsc_mixer)
ADD_SUBDIRECTORY(taam_symmetry)
ADD_SUBDIRECTORY(typeStat)
ADD_SUBDIRECTORY(typeStatParallel)
ADD_SUBDIRECTORY(typeSubtype)







