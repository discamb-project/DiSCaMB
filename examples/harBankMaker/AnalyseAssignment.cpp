#include "AnalyseAssignment.h"
#include "AssignAtomTypes.h"
#include "discamb/AtomTyping/atom_typing_utilities.h"
#include "discamb/BasicUtilities/on_error.h"
#include "discamb/BasicUtilities/string_utilities.h"
#include "AssignAtomTypes.h"

#include <fstream>

using namespace std;
using namespace discamb;

AnalyseAssignment::AnalyseAssignment()
{

}

AnalyseAssignment::~AnalyseAssignment()
{
}   

void AnalyseAssignment::set()
{
    nlohmann::json data;
    readSettings(data);

    mAssignementFile = data.value("type assignment log file", mAssignementFile);

    mBankFile = data.value("bank file", mBankFile);
    if (mBankFile.empty())
        on_error::throwException("expected \"bank file\" field in setting.json", __FILE__, __LINE__);

    mSelectedAtomIdsFile = data.value("selected atom type ids file", mSelectedAtomIdsFile);
    

}

std::vector<std::string> AnalyseAssignment::getLowestLevelTypes()
{
    vector<AtomType> atomTypes;
    DescriptorsSettings descriptorsSettings;
    AssignAtomTypes::readBank(mBankFile, mSelectedAtomIdsFile, atomTypes, descriptorsSettings);

    
    vector<vector<int> > typesGeneralized;
    vector<vector<int> > hierarchyLevel;

    atom_typing_utilities::typeGeneralization(atomTypes, typesGeneralized, hierarchyLevel);

    vector<string> lowestLevelTypes;
    for(int i=0;i< hierarchyLevel[0].size(); i++)
        lowestLevelTypes.push_back(atomTypes[hierarchyLevel[0][i]].id);
    return lowestLevelTypes;
}

void AnalyseAssignment::run()
{
    vector<AssignAtomTypes::TypeStatistics> stats, statsMultitype;
    AssignAtomTypes::readAssignemtStats(mAssignementFile, stats, statsMultitype);

    std::vector<std::string> typeLabels;
    for (const auto& stat : stats)
        typeLabels.push_back(stat.typeLabel);
    vector< vector< vector< vector<int> > > > typesAssigned;
    readAssignment(typeLabels, typesAssigned);

    vector<string> lowestLevelTypeLabels = getLowestLevelTypes();
    std::set<int> lowestLevelTypeIdx;

    map<string, int> type2Idx;
    for (auto& typeLabel : typeLabels)
        type2Idx[typeLabel] = type2Idx.size();

    for (const auto& typeLabel : lowestLevelTypeLabels)
        lowestLevelTypeIdx.insert(type2Idx[typeLabel]);

    ofstream out("subbank_assignment_level.txt");

    /* sort types by n occurences */

    vector<pair<int, int> > nOccurencesAndTypeIdx;

    for (int i = 0; i < stats.size(); i++)
        nOccurencesAndTypeIdx.push_back({ stats[i].nOccurences, i });
    //for (int i = 0; i < stats.size(); i++)
      //  if (lowestLevelTypeIdx.find(i) != lowestLevelTypeIdx.end())
        //    nOccurencesAndTypeIdx.push_back({ stats[i].nOccurences, i });

    std::sort(nOccurencesAndTypeIdx.begin(), nOccurencesAndTypeIdx.end(), std::greater<pair<int, int>>());

    vector<int> sortedTypeIdx;
    for (const auto& p : nOccurencesAndTypeIdx)
        sortedTypeIdx.push_back(p.second);

    out << "types  structures substructures atoms\n";

    int nAtoms = 0;
    int nSubstructures = 0;
    int nStructures = typesAssigned.size();
    out << "nStructures " << nStructures << "\n";
    for (const auto& structure : typesAssigned)
    {
        nSubstructures += structure.size();
        for (const auto& substructure : structure)
            nAtoms += substructure.size();
    }
    
    for(int nTypes = 1; nTypes <= sortedTypeIdx.size(); nTypes++)
    {
        std::set<int> selectedTypeIdx(sortedTypeIdx.begin(), sortedTypeIdx.begin() + nTypes);
        int nStructuresAssigned = 0;
        int nSubstructuresAssigned = 0;
        int nAtomsWithSelectedTypes = 0;
        for (const auto& structure : typesAssigned)
        {
            bool structureAssigned = true;
            for (const auto& substructure : structure)
            {
                bool substructureAssigned = true;
                for (const auto& atomTypes : substructure)
                {
                    bool atomAssigned = false;
                    for (int typeIdx : atomTypes)
                        if (selectedTypeIdx.find(typeIdx) != selectedTypeIdx.end())
                        {
                            atomAssigned = true;
                            break;
                        }
                    if (atomAssigned)
                        nAtomsWithSelectedTypes++;
                    else
                        substructureAssigned = false;
                }
                if (substructureAssigned)
                    nSubstructuresAssigned++;
                else
                    structureAssigned = false;
            }

            if (structureAssigned)
                nStructuresAssigned++;
        }

        out << nTypes << " " << double(nStructuresAssigned)/double(nStructures) << " " << double(nSubstructuresAssigned)/double(nSubstructures)
            << " " << double(nAtomsWithSelectedTypes) / double(nAtoms)
            << " " << nStructuresAssigned << " " << nSubstructuresAssigned << " " << nAtomsWithSelectedTypes
            << "\n";
    }
    out.close();
}   

void AnalyseAssignment::readAssignment(
    const std::vector<string>& typeLabels,
    /*[structure][substructure][atom][type]*/
    vector< vector< vector< vector<int> > > >& typesAssigned)
{
    typesAssigned.clear();

    map<string, int> type2Idx;
    for(auto& typeLabel : typeLabels)
        type2Idx[typeLabel] = type2Idx.size();

    ifstream in(mAssignementFile);

    if (!in.good())
        on_error::throwException("cannot read atom types assignment log file: '" + mAssignementFile + "'", __FILE__, __LINE__);

    string s, line, atomLabel, typeId;
    vector<string> words;
    int nStructures, nAtoms, structureIdx, atomIdx, z, substructureIdx, nSubstructures;

    in >> s >> s >> nStructures;

    int nAssigned = 0;

    for (structureIdx = 0; structureIdx < nStructures; structureIdx++)
    {
        bool unassignedAtom = false;
        int substructureIdxLast = 0;
        vector< vector< vector<int> > > substructuresData;
        in >> s >> s
            >> s >> s >> s >> nAtoms
            >> s >> s >> s >> nSubstructures;
        
        getline(in, line);
        getline(in, line);
        vector<string> substructureFormulaString(nSubstructures);
        vector<int> substructureStructuralFormulaIdx(nSubstructures);
        for (substructureIdx = 0; substructureIdx < nSubstructures; substructureIdx++)
            getline(in, line); 

        getline(in, line);
        

        for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            vector<int> atomTypes;
            getline(in, line);
            vector<string> lineWords;
            string_utilities::split(line, lineWords);
            if (lineWords.size() < 4)
                on_error::throwException("unexpected format of atom type assignment log file", __FILE__, __LINE__);
            atomLabel = lineWords[0];
            z = stoi(lineWords[1]);
            typeId = lineWords[2];
            substructureIdx = stoi(lineWords[3]);

            if (lineWords.size() > 4)
            {
                //[ H_in_CH3C H_in_CX3 H_in_HC ]
                for(int i = 5; i < lineWords.size() - 1; i++)
                    atomTypes.push_back(type2Idx[lineWords[i]]);
            }
            else
            {
                if(typeId != "----")
                    atomTypes.push_back(type2Idx[typeId]);
                else
                    unassignedAtom = true;
            }

            if(substructureIdx!= substructureIdxLast)
            {
                substructuresData.resize(substructuresData.size() + 1);
                substructureIdxLast = substructureIdx;
            }
            substructuresData.back().push_back(atomTypes);
        }
        typesAssigned.push_back(substructuresData);
        if(!unassignedAtom)
            nAssigned++;
    }

    cout << "nStructures = " << nStructures << ", nAssigned = " << nAssigned << "\n";
    cout << "nStructures assigned = " << double(nAssigned) / double(nStructures) * 100.0 << "%\n";
}