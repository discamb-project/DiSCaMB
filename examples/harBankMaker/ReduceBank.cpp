#include "ReduceBank.h"
#include "AssignAtomTypes.h"

#include "discamb/BasicUtilities/on_error.h"
#include "discamb/BasicUtilities/string_utilities.h"

#include <fstream>
#include <map>

using namespace std;
using namespace discamb;


ReduceBank::ReduceBank()
{
}   

ReduceBank::~ReduceBank()
{
}   

void ReduceBank::set()
{
    nlohmann::json data;
    readSettings(data);

    mAssignementFile = data.value("type assignment log file", mAssignementFile);

    mBankFile = data.value("bank file", mBankFile);
    if (mBankFile.empty())
        on_error::throwException("expected \"bank file\" field in setting.json", __FILE__, __LINE__);

    mMinNumberOfInstances = data.value("reduce: min instances", mMinNumberOfInstances);
    mMinNumberOfContainingStructures = data.value("reduce: min containing structures", mMinNumberOfContainingStructures);
    mMinNumberOfContainingFormulas = data.value("reduce: min containing formulas", mMinNumberOfContainingFormulas);
    mMaxNumberOfTypes = data.value("reduce: max number of types", mMaxNumberOfTypes);
    // Type specific settings can be read similarly if needed   

    if(data.find("reduce: min structures and formulas") != data.end())
    {
        for (const auto& pair : data["reduce: min structures and formulas"])
        {
            if (pair.size() == 2)
            {
                mMinNumberOfContainingStructuresAndFormulas.emplace_back(pair[0].get<int>(), pair[1].get<int>());
            }
            else
            {
                on_error::throwException("expected pairs of integers in \"min structures and formulas\"", __FILE__, __LINE__);
            }
        }
    }
    if(data.find("reduce: type specific min containing structures") != data.end())
    {
        for (const auto& item : data["reduce: type specific min containing structures"].items())
        {
            mTypeSpecificMinNumberOfContainingStructures[item.key()] = item.value().get<int>();
        }
    }
    if(data.find("reduce: type specific min containing formulas") != data.end())
    {
        for (const auto& item : data["reduce: type specific min containing formulas"].items())
        {
            mTypeSpecificMinNumberOfContainingFormulas[item.key()] = item.value().get<int>();
        }
    }
    if(data.find("reduce: type specific min instances") != data.end())
    {
        for (const auto& item : data["reduce: type specific min instances"].items())
        {
            mTypeSpecificMinNumberOfInstances[item.key()] = item.value().get<int>();
        }
    }



}

void ReduceBank::run()
{
    
    vector<AssignAtomTypes::TypeStatistics> stats, statsMultitype, statsSingletype;
    AssignAtomTypes::readAssignemtStats(mAssignementFile, stats, statsMultitype);
    statsSingletype = stats;
    stats = statsMultitype;
    int nTypesOriginal = stats.size();
    vector<string> typesToKeep;

    auto bankData = nlohmann::json();

    if (!filesystem::exists(filesystem::path(mBankFile)))
        discamb::on_error::throwException("cannot read file " + mBankFile, __FILE__, __LINE__);

    std::ifstream input(mBankFile);
    bankData = nlohmann::json::parse(input);
    input.close();
    if (bankData.find("types") == bankData.end())
        on_error::throwException("not atom types in the databank", __FILE__, __LINE__);

    auto removedTypesBank = bankData;
    auto savedTypesBank = bankData;

    if(mMaxNumberOfTypes<stats.size())
    {
        std::sort(stats.begin(), stats.end(), [](const AssignAtomTypes::TypeStatistics& a, const AssignAtomTypes::TypeStatistics& b) {
            return a.nContainingStructures > b.nContainingStructures;
        });
        stats.resize(mMaxNumberOfTypes);
    }

    //// replace entries in stats by entries from statsMultitype with the same label
    //{
    //    map<string, const AssignAtomTypes::TypeStatistics*> multitypeByLabel;
    //    for (const auto& item : statsMultitype)
    //        multitypeByLabel[item.typeLabel] = &item;

    //    for (auto& item : stats)
    //    {
    //        auto it = multitypeByLabel.find(item.typeLabel);
    //        if (it != multitypeByLabel.end())
    //            item = *it->second;
    //    }
    //}

    for (auto& typeStats : stats)
    {
        string label = typeStats.typeLabel;

        int minCount = mTypeSpecificMinNumberOfInstances.count(label) != 0 ?
            mTypeSpecificMinNumberOfInstances[label] : mMinNumberOfInstances;

        if (minCount > typeStats.nOccurences)
                continue;

        minCount = mTypeSpecificMinNumberOfContainingStructures.count(label) != 0 ?
            mTypeSpecificMinNumberOfContainingStructures[label] : mMinNumberOfContainingStructures;
        if (minCount > typeStats.nContainingStructures)
            continue;

        minCount = mTypeSpecificMinNumberOfContainingFormulas.count(label) != 0 ?
            mTypeSpecificMinNumberOfContainingFormulas[label] : mMinNumberOfContainingFormulas;
        
        if (minCount > typeStats.nOccurencesInMoleculesWithDiffrentFormula)
        {
            bool accepted = false;
            for (auto& item : mMinNumberOfContainingStructuresAndFormulas)
                if (item.first <= typeStats.nContainingStructures)
                    if (item.second <= typeStats.nOccurencesInMoleculesWithDiffrentFormula)
                        accepted = true;
            if (!accepted)
                continue;
        }
        //if (bankData["types"].find(typeStats.typeLabel) != bankData["types"].end())
        //    bankData["types"].erase(typeStats.typeLabel);
        typesToKeep.push_back(typeStats.typeLabel);
    }

    vector<string> typeIds;
    for (auto& item : removedTypesBank["types"].items())
        if (item.key() != "comment")
            typeIds.push_back(item.key());

    for (auto& id: typeIds)
    {
        if(std::find(typesToKeep.begin(), typesToKeep.end(), id) != typesToKeep.end())
            removedTypesBank["types"].erase(id);
        else
            savedTypesBank["types"].erase(id); 
    }

    ofstream out("reduced_bank.json");
    out << std::setw(4) << savedTypesBank << std::endl;
    out.close();
    out.open("removed_types_bank.json");
    out << std::setw(4) << removedTypesBank << std::endl;
    out.close();

    cout << "original number of types: " << nTypesOriginal << "\n";
    cout << "number of types after reduction: " << typesToKeep.size() << "\n";
    cout << "number of types removed: " << nTypesOriginal - typesToKeep.size() << "\n";
}


