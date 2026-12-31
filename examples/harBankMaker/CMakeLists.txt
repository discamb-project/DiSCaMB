add_example_exec(harBankMaker
                 harBankMaker.cpp
                 FilterStructures.h
                 FilterStructures.cpp
				 AnalyseAssignment.cpp
				 AnalyseAssignment.h
                 AssignAtomTypes.h
                 AssignAtomTypes.cpp
                 CalcDensities.cpp
                 CalcDensities.h 
                 ChooseStructures.h
                 ChooseStructures.cpp
                 LcsCheck.cpp 
                 LcsCheck.h 
                 RunAll.h
                 RunAll.cpp
                 Program.h
                 Program.cpp
                 RadialFit.cpp
                 RadialFit.h
				 ReduceBank.cpp 
				 ReduceBank.h 
                 WfnCalc.cpp
                 WfnCalc.h)

if(OpenMP_FOUND)
	target_link_libraries(harBankMaker OpenMP::OpenMP_CXX)
endif()
