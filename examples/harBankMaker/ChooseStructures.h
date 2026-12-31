#pragma once
#include "Program.h"
#include "AssignAtomTypes.h"

#include <filesystem>
#include <string>
#include <vector>
#include <set>


class ChooseStructures : public Program
{
public:
    ChooseStructures();
    virtual ~ChooseStructures();
    virtual void set();
    virtual void run();
    // reads chosen_mol file, mol_idx starts from 1
    static void readChosenMol(std::vector<std::string>& structureName, std::vector<int> &mol_idx);

    // Occurences of subtype in given substructure, which should be used also as occurences of
    // (more general) type, since the type had too few containing substructures.
    struct SubtypeOccurence {
        std::string type;
        std::string subtype;
        std::string structureName;
        // starts from 1
        int idxInStructure = 1;
    };
    // reads chosen_mol_subtypes file, returns false if there is no such file
    static bool readSubtypeOccurences(std::vector<SubtypeOccurence>& occurences);
private:
    std::filesystem::path mMolFolder = std::filesystem::current_path() / std::string("mol");
    std::string mAtomTypesLog = std::string("assignment.log");
    std::string mBankFile;
    void readAtomTypeAssignement();
    std::set<std::string> readAtomTypeLabelsFromBank(const std::string& filePath);
    std::vector<std::string> mParentStructureNames;
    std::vector<std::string> mStructuresToExclude;
    struct Substructure {
        int parentStructure;
        std::vector<std::string> atomLabels;
        std::vector<int> z;
        std::vector<std::string> types;
        int idxInMol2;
        std::map<int, int> formula;
        int formulaIdx;
        std::string formulaString;
    };
    std::vector<Substructure> mSubstructures;
//    struct TypeStatistics {
//        std::string typeLabel="----";
//        int nOccurences = 0;
//        int nContainingStructures = 0;
//        int nOccurencesInMoleculesWithDiffrentFormula = 0;
//    };



    std::vector<AssignAtomTypes::TypeStatistics> mTypeStatistics;
    int mTargetNumberOfContainingMolecules=1;
    bool mAllowLessThanTarget = false;
    bool search_further(const std::vector<int>& nContainingStructures) const;
    
    double calcScore(
        int structureIdx, 
        const std::vector<std::vector<int> >& containingMolecules, 
        const std::set<int> &typesInStructure,
        const std::vector<bool>& typeInstancesFound,
        const std::vector<bool>& formulaUsed) const;

    // For types which generalize other types and have typeInstancesFound == false adds
    // substructures containing their subtypes, up to mTargetNumberOfContainingMolecules.
    // subtypeOccurences - the added substructures
    void addSubstructuresContainingSubtypes(
        const std::vector<bool>& typeInstancesFound,
        std::vector<int>& nContainingMolecules,
        std::vector<std::vector<int> >& containingMolecules,
        std::vector<SubtypeOccurence>& subtypeOccurences) const;

    static void writeSubtypeOccurences(const std::vector<SubtypeOccurence>& occurences);

    static double formulaSimilarity(const std::map<int, int>& formula1, const std::map<int, int>& formula2);
    
};

