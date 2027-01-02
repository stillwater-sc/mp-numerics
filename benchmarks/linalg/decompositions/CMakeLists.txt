# mp-numerics#14: orthogonal decompositions across number systems.
find_package(Threads REQUIRED)
add_executable(decompositions_study
	main.cpp study_ieee.cpp study_cfloat_narrow.cpp study_cfloat_mid.cpp study_cfloat_wide.cpp study_posit.cpp
	study_lns.cpp study_fixpnt.cpp study_takum.cpp study_dd_qd.cpp)
target_link_libraries(decompositions_study PRIVATE sw::mp_numerics Threads::Threads)
target_include_directories(decompositions_study PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
mpn_study_provenance(decompositions_study)
