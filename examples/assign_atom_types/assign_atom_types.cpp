#include "discamb/AtomTyping/atom_typing_utilities.h"
#include "discamb/AtomTyping/CrystalAtomTypeAssigner.h"
#include "discamb/AtomTyping/LocalCoordinateSystemAssigner.h"
#include "discamb/BasicUtilities/on_error.h"
#include "discamb/IO/structure_io.h"
#include "discamb/IO/atom_type_io.h"

#include <fstream>

using namespace std;
using namespace discamb;

int main(int argc, char *argv[])
{
    if(argc!=4)
    {
        cerr << "Usage: assign_atom_types <structure_file> <bank_path> <output_file>" << endl;
        return 1;
    }
    string structureFile = argv[1];
    string bankPath = argv[2];
    string outputFile = argv[3];

    // structure

    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);

    // atom types

    vector<AtomType> atomTypes;
    DescriptorsSettings descriptorsSettings;
    atom_type_io::readAtomTypes(bankPath, atomTypes, descriptorsSettings);
    // less general types first, so they are tried before more general ones
    atom_typing_utilities::sortTypesByGenarality_LevelsBelow(atomTypes);

    // assign atom types
    CrystalAtomTypeAssigner assigner;
    assigner.setAtomTypes(atomTypes);
    assigner.setDescriptorsSettings(descriptorsSettings);
    vector<int> typeIds;
    vector < vector <Vector3d> > lcs;
    
    assigner.assign(crystal, typeIds, lcs);
    vector<LocalCoordinateSystem<AtomInCrystalID>> lcsDef;
    StructureWithDescriptors structureWithDescriptors;
    assigner.assign(crystal, typeIds, lcsDef);

    // print assignement

    ofstream out(outputFile);
    if (!out.good())
        on_error::throwException("cannot write output file", __FILE__, __LINE__);

    for(int i=0; i<crystal.atoms.size(); i++)
    {
        out << setw(25) << left << crystal.atoms[i].label;
        if(typeIds[i]<0)
            out << "---";
        else
            out << atomTypes[typeIds[i]].id;
        out << "\n";
    }

    out << "\n LCS\n";

    LocalCoordinateSystemAssigner lcs_assigner;
    vector<string> labels;
    for (auto& atom : crystal.atoms)
        labels.push_back(atom.label);
    for (int i = 0; i < crystal.atoms.size(); i++)
    {
        out << setw(25) << left << crystal.atoms[i].label << "\n";
        if (typeIds[i] < 0)
            out << "---";
        else
        {
            
            out << "   definition: " << ubdbLcsAsString(lcsDef[i], labels) << "\n";
            out << "   X  : " << lcs[i][0] << "\n";
            out << "   Y  : " << lcs[i][1] << "\n";
            out << "   Z  : " << lcs[i][2] << "\n";
        }
        out << "\n";
    }


    out.close();


}

