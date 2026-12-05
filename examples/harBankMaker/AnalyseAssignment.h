#pragma once
#include "Program.h"

#include "discamb/AtomTyping/AtomType.h"
#include "discamb/AtomTyping/StructureWithDescriptors.h"
#include <filesystem>
#include <string>
#include <vector>
#include <set>


class AnalyseAssignment : public Program
{
public:
    AnalyseAssignment();
    virtual ~AnalyseAssignment();
    virtual void set();
    virtual void run();
private:
    std::string mBankFile = std::string("bank.json");
    std::string mSelectedAtomIdsFile;
    std::string mAssignementFile = std::string("assignment.log");

    void readAssignment(
        const std::vector<std::string> &typeLabels,
        /*[structure][substructure][atom][type]*/
        std::vector< std::vector<std::vector<std::vector<int> > > > &typesAssigned);

    std::vector<std::string> getLowestLevelTypes();
};

