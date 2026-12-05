#pragma once
#include "Program.h"

#include "discamb/AtomTyping/AtomType.h"
#include "discamb/AtomTyping/StructureWithDescriptors.h"
#include <filesystem>
#include <string>
#include <vector>
#include <set>


class ReduceBank : public Program
{
public:
    ReduceBank();
    virtual ~ReduceBank();
    virtual void set();
    virtual void run();
private:
    std::string mBankFile = std::string("bank.json");
    std::string mAssignementFile = std::string("assignment.log");
    int mMinNumberOfInstances = 1;
    std::map<std::string, int> mTypeSpecificMinNumberOfInstances;

    int mMinNumberOfContainingStructures = 1;
    std::map<std::string, int> mTypeSpecificMinNumberOfContainingStructures;


    int mMinNumberOfContainingFormulas = 1;
    std::vector<std::pair<int, int> > mMinNumberOfContainingStructuresAndFormulas;
    std::map<std::string, int> mTypeSpecificMinNumberOfContainingFormulas;
    
    int mMaxNumberOfTypes = 1000000;
};

