#define _CRTDBG_MAP_ALLOC

#include "discamb/discamb_config.h"


#ifdef HAS_EIGEN
#include <Eigen/Eigenvalues> 
#endif

#include "discamb/AtomTyping/atom_types_library.h"
#include "discamb/AtomTyping/atom_typing_utilities.h"
#include "discamb/AtomTyping/CrystalAtomTypeAssigner.h"
#include "discamb/AtomTyping/LocalCoordinateSystemCalculator.h"
#include "discamb/BasicChemistry/basic_chemistry_utilities.h"
#include "discamb/BasicChemistry/periodic_table.h"
#include "discamb/BasicUtilities/on_error.h"
#include "discamb/BasicUtilities/file_system_utilities.h"
#include "discamb/BasicUtilities/parse_cmd.h"
#include "discamb/CrystalStructure/crystal_structure_utilities.h"
#include "discamb/CrystalStructure/crystallographic_point_group_tables.h"
#include "discamb/CrystalStructure/ReciprocalLatticeUnitCell.h"
#include "discamb/CrystalStructure/structure_library.h"
#include "discamb/IO/atom_type_io.h"
#include "discamb/IO/cif_io.h"
#include "discamb/IO/csv_io.h"
#include "discamb/IO/discamb_io.h"
#include "discamb/IO/NativeIAM_Reader.h"
#include "discamb/IO/fragmentation_io.h"
#include "discamb/IO/hkl_io.h"
#include "discamb/IO/structure_io.h"
#include "discamb/IO/MATTS_BankReader.h"
#include "discamb/IO/shelx_io.h"
#include "discamb/IO/tsc_io.h"
#include "discamb/IO/xyz_io.h"
#include "discamb/MathUtilities/algebra3d.h"
#include "discamb/MathUtilities/statistics.h"
#include "discamb/MathUtilities/SphConverter.h"
#include "discamb/QuantumChemistry/fragmentation.h"
#include "discamb/Scattering/agreement_factors.h"
#include "discamb/Scattering/AnyIamCalculator.h"
#include "discamb/Scattering/AnyScattererStructureFactorCalculator.h"
#include "discamb/Scattering/AnyScattererStructureFactorCalculator2.h"
#include "discamb/Scattering/ConstFormFactorCalculationsManager.h"
#include "discamb/Scattering/gar_utilities.h"
#include "discamb/Scattering/HcAtomBankStructureFactorCalculator.h"
#include "discamb/Scattering/HcAtomBankStructureFactorCalculator2.h"
#include "discamb/Scattering/HcFormFactorCalculationsManager.h"
#include "discamb/Scattering/HirshfeldAtomModelSettings.h"
#include "discamb/Scattering/IamFormFactorCalculationsManager.h"
#include "discamb/Scattering/IamSfCalculator.h"
#include "discamb/Scattering/NGaussianFormFactor.h"
#include "discamb/Scattering/scattering_utilities.h"
#include "discamb/Scattering/SfCalculator.h"
#include "discamb/Scattering/taam_utilities.h"
#include "discamb/Scattering/TaamSfCalculatorMultiOrderedImpl.h"
#include "discamb/Scattering/TscFileBasedSfCalculator.h"
#include "discamb/StructuralProperties/structural_properties.h"
#include "discamb/Test/test_crystal_structures.h"
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>

using namespace std;
using namespace discamb;

void test_taam_disorder(int argc, char *argv[])
{
    if (argc != 6)
    {
        cout<< "expected 5 arguments:\n"
            " (1) cif/res file\n"
            " (2) bank path\n"
            " (3) fragment definitions\n"
            " (4) representatives file\n"
            " (5) output file\n";
        exit(0);
    }
    string structureFile = argv[1];
    string bankPath = argv[2];
    string fragmentDefinitionsFile = argv[3];
    string representativesFile = argv[4];
    string outputFile = argv[5];

    // structure

    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);

    // atom types

    MATTS_BankReader bankReader;
    vector<AtomType> atomTypes;
    vector<AtomTypeHC_Parameters> typeParameters;
    BankSettings bankSettings;

    bankReader.read(bankPath, atomTypes, typeParameters, bankSettings);

    // read fragments
    vector<FragmentConstructionData> fragmentConstructionData;
    fragmentation_io::readPlainText(fragmentDefinitionsFile, fragmentConstructionData);
    vector<QmFragmentInCrystal> qmFragments;

    fragmentation::make_qm_fragments(crystal, fragmentConstructionData, qmFragments);

    // convert atoms representation

    vector< vector<AtomInCrystalID> > fragments(qmFragments.size());
    vector<vector<pair<string, string> > > fragmentsStrStr;
    for (int i = 0; i < fragments.size(); i++)
    {
        crystal_structure_utilities::convertAtomList(crystal, qmFragments[i].atoms.atomList, fragments[i]);
        fragmentsStrStr.push_back(qmFragments[i].atoms.atomList);
    }

    // read representatives
    
    vector<vector<AtomRepresentativeInfo> > representatives;
    vector<string> fragmentLabels;
    for (auto& fragment : qmFragments)
        fragmentLabels.push_back(fragment.label);
    discamb_io::read_representatives(representativesFile, crystal, fragmentLabels, fragmentsStrStr, representatives);

     
    // assign atom types
    CrystalAtomTypeAssigner assigner;
    assigner.setAtomTypes(atomTypes);
    assigner.setDescriptorsSettings(bankSettings.descriptorsSettings);
    vector<vector<int> > typeIds;
    vector < vector <LocalCoordinateSystem<AtomInCrystalID> > > lcs;
    assigner.assign(crystal, fragments, representatives, typeIds, lcs);

    // print assignement

    ofstream out(outputFile);
    if (!out.good())
        on_error::throwException("cannot write output file", __FILE__, __LINE__);

    int atomIdx, fragmentIdx, nFragments = fragments.size();
    for (fragmentIdx = 0; fragmentIdx < nFragments; fragmentIdx++)
    {
        int nAtoms = fragments[fragmentIdx].size();
        out << "\nFragment " << fragmentLabels[fragmentIdx] << "\n\n";
        for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            out << setw(25) << left << fragmentsStrStr[fragmentIdx][atomIdx].first + " " + fragmentsStrStr[fragmentIdx][atomIdx].second;
            if (typeIds[fragmentIdx][atomIdx] < 0)
                out << "---";
            else
                out << atomTypes[typeIds[fragmentIdx][atomIdx]].id;
            out << "\n";
        }
        
    }
    out.close();
}

double agreementFactorAbs(
    const vector<complex<double> >& data1,
    const vector<complex<double> >& data2)
{
    vector<double> abs_sf1, abs_sf2;

    double s12 = 0, s22 = 0;
    int n = data1.size();
    
    for (int i = 0; i < n; i++)
    {
        abs_sf1.push_back(abs(data1[i]));
        abs_sf2.push_back(abs(data2[i]));
        s12 += abs_sf1[i] * abs_sf2[i];
        s22 += abs_sf2[i] * abs_sf2[i];
    }

    double scale = s12 / s22;
    double num = 0, den = 0;

    for (int i = 0; i < n; i++)
    {
        num += abs(abs_sf1[i] - scale * abs_sf2[i]);
        den += abs(abs_sf1[i] + scale * abs_sf2[i]);
    }

    return 200 * num / den;

}

/*

    f_calc_a = flex.abs(f_calc_a)
    f_calc_b = flex.abs(f_calc_b)
    scale = flex.sum(f_calc_a * f_calc_b) / flex.sum(f_calc_b * f_calc_b)
    num = flex.sum(flex.abs(f_calc_a - scale * f_calc_b))
    den = flex.sum(flex.abs(f_calc_a + scale * f_calc_b))
    diff = flex.abs(f_calc_a - f_calc_b)
*/

double agreementFactor(
    const vector<complex<double> >& data1,
    const vector<complex<double> >& data2)
{
    double abs_sf1, abs_sf2;

    double s12 = 0, s22 = 0;
    int n = data1.size();

    for (int i = 0; i < n; i++)
    {
        abs_sf1 = abs(data1[i]);
        abs_sf2 = abs(data2[i]);
        s12 += abs_sf1 * abs_sf2;
        s22 += abs_sf2 * abs_sf2;
    }

    double scale = s12 / s22;
    //cout << "scale = " << scale << "\n";
    double num = 0, den = 0;

    for (int i = 0; i < n; i++)
    {
        num += abs(data1[i] - scale * data2[i]);
        den += abs(data2[i] + scale * data2[i]);
    }

    return 200 * num / den;

}



//######

bool read_bank_and_assign_atoms(
    const string bank_filepath,
    const Crystal& crystal,
    vector<AtomType>& atomTypes,
    vector<AtomTypeHC_Parameters>& hcParameters,
    BankSettings& bankSettings,
    CrystalAtomTypeAssigner& crystalAssigner,
    int& nAtomsInAsymmetricUnit,
    StructureWithDescriptors& structure,
    vector<int>& typeIds,
    vector < LocalCoordinateSystem<AtomInCrystalID> >& lcs,
    vector<string>& lcs_strings
) {

    // read bank parameters
    MATTS_BankReader bankReader;

    ifstream bankStream{ bank_filepath };
    bankReader.read(bankStream, atomTypes, hcParameters, bankSettings, true);

    crystalAssigner.setDescriptorsSettings(bankSettings.descriptorsSettings);
    crystalAssigner.setAtomTypes(atomTypes);

    vector<int> atomicNumbers;
    vector<string> labels;
    bool processingCrystalStructure = true;

    nAtomsInAsymmetricUnit = crystal.atoms.size();

    crystalAssigner.assign(crystal, typeIds, lcs, structure);

    for (auto& atom : crystal.atoms)
        labels.push_back(atom.label);

    for (auto& coordinateSystem : lcs)
        lcs_strings.push_back(ubdbLcsAsString(coordinateSystem, labels));

    return true;
}


void TAAM_types(
    Crystal& crystal,
    string bank_filepath) {

    // read bank parameters
    vector<AtomType> atomTypes;
    vector<AtomTypeHC_Parameters> hcParameters;
    BankSettings bankSettings;
    CrystalAtomTypeAssigner crystalAssigner;
    vector < LocalCoordinateSystem<AtomInCrystalID> > lcs;
    vector<int> typeIds;
    int n_atoms;
    StructureWithDescriptors structure;
    vector<string> lcs_strings;

    //
    MATTS_BankReader bankReader;

    ifstream bankStream{ bank_filepath };
    bankReader.read(bankStream, atomTypes, hcParameters, bankSettings, true);

    crystalAssigner.setDescriptorsSettings(bankSettings.descriptorsSettings);
    crystalAssigner.setAtomTypes(atomTypes);

    vector<int> atomicNumbers;
    vector<string> labels;
    bool processingCrystalStructure = true;

    int nAtomsInAsymmetricUnit = crystal.atoms.size();

    crystalAssigner.assign(crystal, typeIds, lcs, structure);

    for (auto& atom : crystal.atoms)
        labels.push_back(atom.label);

    for (auto& coordinateSystem : lcs)
        lcs_strings.push_back(ubdbLcsAsString(coordinateSystem, labels));

    //

    //read_bank_and_assign_atoms(
    //    bank_filepath,
    //    crystal,
    //    atomTypes,
    //    hcParameters,
    //    bankSettings,
    //    crystalAssigner,
    //    n_atoms,
    //    structure,
    //    typeIds,
    //    lcs,
    //    lcs_strings
    //);

    //if (log_assignment) {
    //    write_assignment_logs(
    //        crystal,
    //        atomTypes,
    //        hcParameters,
    //        bankSettings,
    //        crystalAssigner,
    //        n_atoms,
    //        structure,
    //        typeIds,
    //        lcs,
    //        lcs_strings
    //    );
    //}

    // get TAAM parameters with unit cell charge scaled/shifted to 0
    HC_ModelParameters multipoleModelPalameters;

    
    vector<int> nonMultipolarAtoms;
    crystal_structure_utilities::atomicNumbers(crystal, atomicNumbers);

    vector<double> multiplicityTimesOccupancy;
    for (auto& atom : crystal.atoms)
        multiplicityTimesOccupancy.push_back(atom.multiplicity * atom.occupancy);
    double unitCellCharge = 0.0;
    taam_utilities::TaamAtomicChargeInfo chargeInfo;
    taam_utilities::type_assignment_to_HC_parameters(
        hcParameters,
        typeIds,
        multiplicityTimesOccupancy,
        atomicNumbers,
        bankSettings.wfn_databank,
        unitCellCharge,
        multipoleModelPalameters,
        true,
        nonMultipolarAtoms,
        chargeInfo
    );

    for (int i = 0; i < crystal.atoms.size(); i++)
        cout << crystal.atoms[i].label << " " << chargeInfo.atomicChargesBeforeScaling[i] << " " << chargeInfo.atomicChargesAfterScaling[i] << endl;
    vector<shared_ptr<LocalCoordinateSystemInCrystal> > lcaCalculators;
    for (auto coordinateSystem : lcs)
        lcaCalculators.push_back(
            shared_ptr<LocalCoordinateSystemInCrystal>(
                new LocalCoordinateSystemCalculator(coordinateSystem, crystal)));

    shared_ptr<AtomicFormFactorCalculationsManager> formfactorCalculator =
        shared_ptr<AtomicFormFactorCalculationsManager>(
            new HcFormFactorCalculationsManager(crystal, multipoleModelPalameters, lcaCalculators));

    ////calculate electron structure factors 
    //if (is_electron) {
    //    vector<double> nuclearCharge;
    //    for (int z : atomicNumbers)
    //        nuclearCharge.push_back(z);
    //    formfactorCalculator = shared_ptr<AtomicFormFactorCalculationsManager>(
    //        new ElectronFromXrayFormFactorCalculationManager(
    //            crystal.unitCell,
    //            nuclearCharge,
    //            formfactorCalculator));
    //}

    
}

//######

void compare_sf_taam_qm(
    int argc, char* argv[])
{
    vector<string> arguments, options;
    map<string, string> optionsWithValues;
    parse_cmd::get_args_and_options(argc, argv, arguments, options, optionsWithValues);


    if (arguments.size() != 3)
    {
        cout << "expected 3 arguments:\n"
            " (1) crystal structure cif/res file\n"
            " (2) tsc file for model 1\n"
            " (3) tsc file for model 2\n";
        exit(0);
    }

    string crystalFile = arguments[0];
    string tscFile1 = arguments[1];
    string tscFile2 = arguments[2];
    bool electrons = parse_cmd::hasOption(options, "-e");
    bool no000 = parse_cmd::hasOption(options, "-no000");

    // tsc
    vector<string> atomLabels;
    vector<Vector3i> hkl;
    vector<vector<complex<double> > > formFactors1, formFactors2;
    tsc_io::read_tsc(tscFile1, atomLabels, hkl, formFactors1);
    tsc_io::read_tsc(tscFile2, atomLabels, hkl, formFactors2);

    if (no000)
    {
        auto it = find(hkl.begin(), hkl.end(), Vector3i(0, 0, 0));
        if (it != hkl.end())
        {
            int hkl000_idx = distance(hkl.begin(), it);
            hkl.erase(hkl.begin() + hkl000_idx);
            formFactors1.erase(formFactors1.begin() + hkl000_idx);
            formFactors2.erase(formFactors2.begin() + hkl000_idx);
        }
    }
    

    
    // crystal

    Crystal crystal;
    structure_io::read_structure(crystalFile, crystal);
    
    for (auto& atom : crystal.atoms)
        atom.adp.clear();

    //#########################
    // sf calculation


    AnyScattererStructureFactorCalculator sfCalculator(crystal);
    vector<complex<double> > structureFactors1, structureFactors2;
    map < Vector3i, vector<complex<double> > > formFactors;
    //shared_ptr<AtomicFormFactorCalculationsManager> calcManager;
    //
    //// for model 1

    //for (int i = 0; i < hkl.size(); i++)
    //    formFactors[hkl[i]] = formFactors1[i];
    //calcManager = std::make_shared<ConstFormFactorCalculationsManager>(crystal.unitCell,formFactors);
    //    
    //sfCalculator.setAtomicFormfactorManager(calcManager);
    //sfCalculator.calculateStructureFactors(hkl, structureFactors1);

    //// for model 2

    //for (int i = 0; i < hkl.size(); i++)
    //    formFactors[hkl[i]] = formFactors2[i];
    //calcManager = std::make_shared<ConstFormFactorCalculationsManager>(crystal.unitCell, formFactors);

    //sfCalculator.setAtomicFormfactorManager(calcManager);
    //sfCalculator.calculateStructureFactors(hkl, structureFactors2);

    // calculation 2
    nlohmann::json data;
    if(electrons)
        data["x2e"] = true;
    data["tsc file"] = tscFile1;
    TscFileBasedSfCalculator tscCalc1(crystal, data);
    data["tsc file"] = tscFile2;
    TscFileBasedSfCalculator tscCalc2(crystal, data);
    vector<bool> countAtomContribution(crystal.atoms.size(), true);
    tscCalc1.calculateStructureFactors(crystal.atoms, hkl, structureFactors1, countAtomContribution);
    tscCalc2.calculateStructureFactors(crystal.atoms, hkl, structureFactors2, countAtomContribution);

    //#########################
    // compare structure factors

    cout << "diff = " << agreementFactor(structureFactors1, structureFactors2) << endl;

    cout << "atom by atom :\n";
    int atomIdx, nAtoms = atomLabels.size();
    int nHkl = hkl.size();
    vector<complex<double> > ff1(nHkl), ff2(nHkl);
    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        for (int hklIdx = 0; hklIdx < nHkl; hklIdx++)
        {
            ff1[hklIdx] = formFactors1[hklIdx][atomIdx];
            ff2[hklIdx] = formFactors2[hklIdx][atomIdx];
        }

        cout << atomLabels[atomIdx] << " " << agreementFactor(ff1, ff2) << endl;
        
    }
}

void nGaussian(const string &fName)
{
    Crystal crystal;
    structure_io::read_structure(fName, crystal);

    vector<double> array_of_a = { 0.0893, 0.2563, 0.7570, 1.0487, 0.3575  };
    vector<double> array_of_b = { 0.2465, 1.7100, 6.4094, 18.6113, 50.2523 };
    map<string, NGaussianFormFactor> scatterers;
    for (int i = 1; i < 100; i++)
        scatterers[periodic_table::symbol(i)] = NGaussianFormFactor(periodic_table::symbol(i), array_of_a, array_of_b, 0.0);
    shared_ptr<AtomicFormFactorCalculationsManager> formfactorCalculator;
    formfactorCalculator = shared_ptr<AtomicFormFactorCalculationsManager>(
        new IamFormFactorCalculationsManager(crystal, scatterers));
    AnyScattererStructureFactorCalculator calculator(crystal);
    calculator.setAtomicFormfactorManager(formfactorCalculator);
    vector<complex<double>> sf;
    vector<Vector3i> hkl = { {1,0,0},{2,3,4} };
    calculator.calculateStructureFactors(hkl, sf);

}

void check_args(
    int argc,
    char* argv[],
    int nExpected,
    const vector<string>& argsDescription)
{
    if (argc - 1 == nExpected)
        return;
    cout << "expected " << nExpected << " arguments\n:";
    
    for (int i = 0; i < argsDescription.size(); i++)
        cout << "   (" << i + 1 << ")  " << argsDescription[i] << "\n";
    exit(0);
}

void testTypeAssignemntLog(const string& structureFile, const string &bnk)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    nlohmann::json data;
    data["bank path"] = bnk;
    HcAtomBankStructureFactorCalculator calculator(crystal, data);
    vector<Vector3i> hkl{ Vector3i(1,0,0),Vector3i(1,1,0) };
    vector<complex<double> > f;
    vector<bool> countAtomContribution(crystal.atoms.size(), true);
    calculator.calculateStructureFactors(crystal.atoms, hkl, f, countAtomContribution);
    for (int i = 0; i < hkl.size(); i++)
        cout << hkl[i] << " " << f[i] << "\n";
}


void test_int_floor()
{
    for (int i = 0; i < 30; i++)
    {
        double d = i * 1.01;
        int j = floor(d);
        cout << j << "\n";
    }
}

void test_connectivity(const string& structFile)
{
    vector<string> structFiles;
    if (!structFile.empty())
        structFiles.push_back(structFile);
    else
        file_system_utilities::find_files("res", structFiles);
    
    for (auto& fileName : structFiles)
    {
        Crystal crystal;
        structure_io::read_structure(fileName, crystal);
        UnitCellContent uc(crystal);
        vector<vector<UnitCellContent::AtomID> > connectivity, connectivity3;
            
        structural_properties::calcUnitCellConnectivity(uc, connectivity, 0.4, "simple");
        structural_properties::calcUnitCellConnectivity(uc, connectivity3, 0.4, "boxes");
        for (auto& entry : connectivity)
            sort(entry.begin(), entry.end());
        for (auto& entry : connectivity3)
            sort(entry.begin(), entry.end());
        if (connectivity != connectivity3)
        {
            cout << fileName << " connectivity differ\n";
            for(int i=0;i< connectivity.size(); i++)
                if (connectivity[i] != connectivity3[i])
                {
                    string label, symmOp;
                    uc.interpreteAtomID(UnitCellContent::AtomID(i), label, symmOp);
                    cout << "difference for " << i << " " << label << " " << symmOp << "\n";
                    if (connectivity[i].size() != connectivity3[i].size())
                    {
                        cout << "  different size\n";
                        cout << "    connectivity:\n";
                        for (int j = 0; j < connectivity[i].size(); j++)
                        {
                            uc.interpreteAtomID(connectivity[i][j], label, symmOp);
                            cout << "      " << label << " " << symmOp 
                                 << " ID " << connectivity[i][j].atomIndex << " " << connectivity[i][j].unitCellPosition << "\n";
                        }
                        cout << "    connectivity3:\n";
                        for (int j = 0; j < connectivity3[i].size(); j++)
                        {
                            uc.interpreteAtomID(connectivity3[i][j], label, symmOp);
                            cout << "      " << label << " " << symmOp 
                                 << " ID " << connectivity3[i][j].atomIndex << " " << connectivity3[i][j].unitCellPosition << "\n";
                        }

                    }
                    else
                    {
                        cout << "  connectivity:\n";
                        for (int j = 0; j < connectivity[i].size(); j++)
                        {
                            uc.interpreteAtomID(connectivity[i][j], label, symmOp);
                            cout << "    " << label << " " << symmOp << "\n"; 
                        }
                        cout << "  connectivity3:\n";
                        for (int j = 0; j < connectivity3[i].size(); j++)
                        {
                            uc.interpreteAtomID(connectivity3[i][j], label, symmOp);
                            cout << "    " << label << " " << symmOp << "\n";
                        }

                    }
                }
            break;
        }
        else
            cout << fileName << " connectivity match\n";
    }
}

void tsc_differences(
    const string& tsc1,
    const string& tsc2)
{
    vector<string> labels1, labels2;
    vector<Vector3i> hkl;
    vector<vector<complex<double> > > ff1, ff2;
    tsc_io::read_tsc(tsc1, labels1, hkl, ff1);
    int nLabels = labels1.size();
    tsc_io::read_tsc(tsc2, labels2, hkl, ff2);

    if (nLabels != labels2.size())
        cout << "file differ by number of scatterers " << "\n";
    if(labels1!=labels2)
        cout << "file differ by scatterer names " << "\n";

    int nHkl = ff1.size();
    if(nHkl!=ff2.size())
        cout << "file differ by number of hkl " << "\n";
    cout << "number of atoms " << nLabels << "\n";
    cout << "number of hkl " << nHkl << "\n";
    for (int atomIdx = 0; atomIdx < nLabels; atomIdx++)
    {
        //cout << atomIdx << " " << ff1[nHkl - 1][atomIdx] << " " << ff2[nHkl - 1][atomIdx] << "\n";
        bool different_atomic_ff = false;
        for (int hklIdx = 0; hklIdx < nHkl; hklIdx++)
            if (ff1[hklIdx][atomIdx] != ff2[hklIdx][atomIdx])
            {
                if (!different_atomic_ff)
                {
                    cout << "difference for atom " << labels1[atomIdx] << "\n";
                    different_atomic_ff = true;
                }
                cout << "   " << hkl[hklIdx] << " " << ff1[hklIdx][atomIdx] << " " << ff2[hklIdx][atomIdx] << endl;
            }
    }

}

void calc_sf(
    const string& structure_file,
    const string& hkl_file)
{
    Crystal crystal;
    WallClockTimer timer;
    timer.start();
    structure_io::read_structure(structure_file, crystal);
    cout << "structure read in " << timer.stop() << " ms\n";


    vector<Vector3i> hkl;

    hkl_io::readHklIndices(hkl_file.c_str(), hkl);

    vector<complex<double> > sf;
    nlohmann::json json_data;
    ifstream jsonFileStream("aspher.json");

    if (jsonFileStream.good())
        jsonFileStream >> json_data;
    jsonFileStream.close();
    timer.start();
    auto sf_calculator = SfCalculator::create(crystal, json_data);
    cout << "sf calculator created in " << timer.stop() << " ms\n";
    vector<bool> countAtom(crystal.atoms.size(), true);
    timer.start();
    cout << "calculating sf for " << crystal.atoms.size() << " atoms and " << hkl.size() << " reflections\n";
    sf_calculator->calculateStructureFactors(crystal.atoms, hkl, sf, countAtom);
    cout << "sf calculated in " << timer.stop() << " ms\n";
    ofstream out("cals_sf.txt");
    for (int i = 0; i < hkl.size(); i++)
        out << hkl[i] << " " << sf[i] << "\n";
    out.close();
    vector<TargetFunctionAtomicParamDerivatives> dTarget_dParam;
    vector<complex<double> > dTarget_dF;
    dTarget_dF.resize(hkl.size(),0.01);
    cout << "calculating sf and derivatives\n";
    timer.start();
    sf_calculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf, dTarget_dParam, dTarget_dF, countAtom);
    cout << "sf calculated in " << timer.stop() << " ms\n";
}

void read_cctb_sf(
    vector<Vector3i>& hkl,
    vector<complex<double> >& sf)
{
    ifstream in("cctbx_sf");
    string line;
    vector<string> words;
    while (getline(in, line))
    {
        string_utilities::split(line, words);
        if (words.size() == 5)
        {
            Vector3i h;
            complex<double> s;
            h[0] = stoi(words[0]);
            h[1] = stoi(words[1]);
            h[2] = stoi(words[2]);
            s.real(stod(words[3]));
            s.imag(stod(words[4]));
            hkl.push_back(h);
            sf.push_back(s);
        }
    }
    in.close();
}

void setAnomaluous(SfCalculator* sfCalculator, const Crystal crystal)
{
    vector<complex<double> > df{ {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0.002,0.002}, {0.004,0.003}, {0.008,0.006} };
    vector<complex<double> > anomalous;
    vector<int> atomic_numbers;
    crystal_structure_utilities::atomicNumbers(crystal, atomic_numbers);

    for (int z : atomic_numbers)
        if (z < 9)
            anomalous.push_back(df[z]);
        else
            anomalous.push_back(0.0);
    sfCalculator->setAnomalous(anomalous);

}

void setAnomaluous(shared_ptr<SfCalculator> &sfCalculator, const Crystal crystal)
{
    vector<complex<double> > df{ {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0.002,0.002}, {0.004,0.003}, {0.008,0.006} };
    vector<complex<double> > anomalous;
    vector<int> atomic_numbers;
    crystal_structure_utilities::atomicNumbers(crystal, atomic_numbers);

    for (int z : atomic_numbers)
        if (z < 9)
            anomalous.push_back(df[z]);
        else
            anomalous.push_back(0.0);
    sfCalculator->setAnomalous(anomalous);

}


void read_hkl_and_structure_factors(
    const string & inputFile,
    vector<Vector3i>& hkl,
    vector<complex<double> >& sf)
{
    cout << "input File " << inputFile << endl;
    if (inputFile == string("cctbx_sf"))
        read_cctb_sf(hkl, sf);
    else
    {
        filesystem::path p(inputFile);
        string extension = p.extension().string();
        cout << "extension " << extension << "\n";
        if(extension ==(".res") || extension == (".ins") || extension == (".cif"))
        {
            Crystal crystal;
            structure_io::read_structure(inputFile, crystal);

            nlohmann::json json_data;
            ifstream jsonFileStream("aspher.json");
            if (jsonFileStream.good())
                jsonFileStream >> json_data;
            jsonFileStream.close();
            auto sf_calculator = SfCalculator::create(crystal, json_data);
            //setAnomaluous(sf_calculator, crystal);
            vector<bool> countAtom(crystal.atoms.size(), true);
            sf_calculator->calculateStructureFactors(crystal.atoms, hkl, sf, countAtom);
        }
        else
        {
            SpaceGroup sg;
            UnitCell uc;
            vector<double> refln_F_meas, refln_F_sigma, refln_A_calc, refln_B_calc;
            cif_io::readFcf(inputFile, sg, uc, hkl, refln_F_meas, refln_F_sigma, refln_A_calc, refln_B_calc);
            for (int i = 0; i < hkl.size(); i++)
                sf.push_back(complex<double>(refln_A_calc[i], refln_B_calc[i]));
            
        }
    }

}

void adjust_sf(
    vector<complex<double> >& sf1,
    vector<complex<double> >& sf2,
    vector<Vector3i>& hkl1,
    vector<Vector3i>& hkl2)
{
    vector<int> idx1, idx2;

    vector<Vector3i> hkl;
    for (int i = 0; i < hkl1.size(); i++)
    {
        auto it = find(hkl2.begin(), hkl2.end(), hkl1[i]);
        if (it != hkl2.end())
        {
            idx1.push_back(i);
            idx2.push_back(distance(hkl2.begin(), it));
        }
    }

    vector<complex<double> > _sf01(idx1.size()), _sf02(idx2.size());
    
    for (int i = 0; i < idx1.size(); i++)
    {
        _sf01[i] = sf1[idx1[i]];
        _sf02[i] = sf2[idx2[i]];
        hkl.push_back(hkl1[idx1[i]]);
    }
    sf1 = _sf01;
    sf2 = _sf02;
    hkl1 = hkl; 
    hkl2 = hkl;
}


void compare_sf(
    const std::string &input_file_1,
    const std::string &input_file_2)
{
    vector<Vector3i> hkl, hkl0;

    vector<complex<double> > sf_model_1, sf_model_2;
    string extension1 = filesystem::path(input_file_1).extension().string();

    if (extension1 == ".tsc")
    {
        vector<string> labels;
        vector<vector<complex<double> > > atomic_form_factors;
        tsc_io::read_tsc(input_file_1, labels, hkl, atomic_form_factors);
        Crystal crystal;
        structure_io::read_structure(input_file_2, crystal);

        nlohmann::json json_data;
        json_data["model"] = "tsc";
        json_data["tsc file"] = input_file_1;
        auto sf_calculator = SfCalculator::create(crystal, json_data);
        setAnomaluous(sf_calculator, crystal);
        vector<bool> countAtom(crystal.atoms.size(), true);
        sf_calculator->calculateStructureFactors(crystal.atoms, hkl, sf_model_1, countAtom);
    }
    else
        read_hkl_and_structure_factors(input_file_1, hkl, sf_model_1);
    
    hkl0 = hkl;
    read_hkl_and_structure_factors(input_file_2, hkl, sf_model_2);
    if (!hkl0.empty())
        if (hkl0 != hkl)
        {
            //   on_error::throwException("hkl differ", __FILE__, __LINE__);
            cout << "hkl differ\n";
            adjust_sf(sf_model_1, sf_model_2, hkl0, hkl);
        }

    cout<< "agreementFactor  = " << agreementFactor(sf_model_1, sf_model_2) << endl;
    ofstream out("sf_diff.txt");
    vector<pair<double, int> > diff;
    for (int i = 0; i < hkl.size(); i++)
        diff.push_back(make_pair(abs(sf_model_1[i] - sf_model_2[i]), i));
    sort(diff.begin(), diff.end());
    for (int p = 0; p < hkl.size(); p++)
    {
        int idx = diff[p].second;
        out << hkl[idx] << " " << sf_model_1[idx] << " " << sf_model_2[idx] << "\n";
    }
    out.close();
}

void makeWholeHklSet(
    const vector<Vector3i>& hkl0,
    const SpaceGroup& spaceGroup,
    vector<Vector3i>& hkl)
{
    int nSymm = spaceGroup.nSymmetryOperationsInSubset();
    vector<Matrix3i> rotations(nSymm);

    for (int i = 0; i < nSymm; i++)
        spaceGroup.getSpaceGroupOperation(0, 0, i).getRotation(rotations[i]);
    for (int i = 0; i < nSymm; i++)
        rotations.push_back(-1 * rotations[i]);


    hkl.clear();
    set<Vector3i> uniqueHkl;
    vector<Vector3i> hkl1 = hkl0;

    for (auto const& rotation : rotations)
        for (auto const& h : hkl1)
            uniqueHkl.insert(h * rotation);

    hkl.assign(uniqueHkl.begin(), uniqueHkl.end());
}

void form_factors_calculation_time(
    const string& structureFile,
    const string& hklFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<complex<double> > formFactors;
    map<Vector3i, vector<complex<double> > > formFactorsMap;
    vector<Vector3i> hkl, hkl0;
    WallClockTimer timer;

    hkl_io::readHklIndices(hklFile, hkl0);
    makeWholeHklSet(hkl0, crystal.spaceGroup, hkl);
    nlohmann::json json_data;
    ifstream jsonFileStream("aspher.json");
    if (jsonFileStream.good())
        jsonFileStream >> json_data;
    jsonFileStream.close();
    auto sf_calculator = SfCalculator::create(crystal, json_data);
    vector<bool> countAtom(crystal.atoms.size(), true);
    timer.start();
    for(int i=0;i<hkl.size();i++)
        sf_calculator->calculateFormFactors(hkl[i], formFactors, countAtom);
    cout << "form factors calculated in " << timer.stop() << " ms\n";

}


void sf_calculator_new_implementation(
    const string &structureFile,
    const string &tscOrHklFile)
{ 
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<vector<complex<double> > > formFactors;
    map<Vector3i, vector<complex<double> > > formFactorsMap;
    vector<Vector3i> hkl, hkl0;
    WallClockTimer timer;

    if (filesystem::path(tscOrHklFile).extension().string() == ".tsc")
    {
        vector<string> labels;
        tsc_io::read_tsc(tscOrHklFile, labels, hkl0, formFactors);
    }
    else
    {
        hkl_io::readHklIndices(tscOrHklFile,hkl0);
        makeWholeHklSet(hkl0, crystal.spaceGroup, hkl);
        nlohmann::json json_data;
        ifstream jsonFileStream("aspher.json");
        if (jsonFileStream.good())
            jsonFileStream >> json_data;
        jsonFileStream.close();
        auto sf_calculator = SfCalculator::create(crystal, json_data);
        vector<bool> countAtom(crystal.atoms.size(), true);
        timer.start();
        sf_calculator->calculateFormFactors(hkl, formFactors, countAtom);
        cout << "form factors calculated in " << timer.stop() << " ms\n";
    }

    for (int i = 0; i < hkl.size(); i++)
        formFactorsMap[hkl[i]] = formFactors[i];

    auto ffCalc = make_shared<ConstFormFactorCalculationsManager>(crystal.unitCell, formFactorsMap);
    AnyScattererStructureFactorCalculator calculator(crystal);
    AnyScattererStructureFactorCalculator2 calculator2(crystal);
    IamSfCalculator iamCalculator(crystal);
    auto _ffCalc = std::static_pointer_cast<AtomicFormFactorCalculationsManager>(ffCalc);
    calculator.setAtomicFormfactorManager(_ffCalc);
    calculator2.setAtomicFormfactorManager(_ffCalc);

    vector<complex<double> > sf1, sf2;
    
    
    timer.start();
    calculator.calculateStructureFactors(hkl0, sf1);
    cout<< "original implementation execution time (ms): " << timer.stop() << "\n";
    timer.start();
    //calculator2.calculateStructureFactors(hkl0, sf2);
    iamCalculator.calculateStructureFactors(hkl0, sf2);
    cout << "new implementation execution time (ms): " << timer.stop() << "\n";
    cout << "agreement factor = " << agreementFactor(sf1, sf2) << "\n";
    ofstream out("sf_diff.txt");
    for (int i = 0; i < hkl0.size(); i++)
        out << hkl0[i] << " " << sf1[i] << " " << sf2[i] << "\n";
    out.close();
     
    return;
 }

void iam_sf_calculator_new_implementation(
    const string& structureFile,
    const string& tscOrHklFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<vector<complex<double> > > formFactors;
    vector<Vector3i> hkl, hkl0;
    WallClockTimer timer;

    if (filesystem::path(tscOrHklFile).extension().string() == ".tsc")
    {
        vector<string> labels;
        tsc_io::read_tsc(tscOrHklFile, labels, hkl0, formFactors);
    }
    else
        hkl_io::readHklIndices(tscOrHklFile, hkl0);

    
    nlohmann::json json_data;
    json_data["model"] = "iam";
    auto current_iam_calculator = SfCalculator::create(crystal, json_data);
    timer.start();
    vector<bool> countAtom(crystal.atoms.size(), true);
    current_iam_calculator->calculateFormFactors(hkl, formFactors, countAtom);
    cout << "form factors calculated in " << timer.stop() << " ms\n";

    IamSfCalculator new_iam_calculator(crystal);

    vector<complex<double> > sf1, sf2;


    timer.start();
    current_iam_calculator->calculateStructureFactors(crystal.atoms, hkl0, sf1, countAtom);
    cout << "original implementation execution time (ms): " << timer.stop() << "\n";
    timer.start();
    
    new_iam_calculator.calculateStructureFactors(hkl0, sf2);
    cout << "new implementation execution time (ms): " << timer.stop() << "\n";
    cout << "agreement factor = " << agreementFactor(sf1, sf2) << "\n";
    //ofstream out("sf_diff.txt");
    //for (int i = 0; i < hkl0.size(); i++)
    //    out << hkl0[i] << " " << sf1[i] << " " << sf2[i] << "\n";
    //out.close();

    return;
}


void sort_hkl(const string& hklFile)
{
    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile.c_str(), hkl);
    vector<vector<Vector3i> > orderedHklLines;
    vector<vector<int> > mapToOriginalSetIndices;
    int direction = scattering_utilities::findPreferredHklOrderingDirection(hkl, orderedHklLines, mapToOriginalSetIndices);
    Vector3i shift(0, 0, 0);
    shift[direction] = 1;
    ofstream out("sorted_hkl.txt");
    for (auto& hklLine : orderedHklLines)
    {
        for (auto& h : hklLine)
            out << h << " ";
        out << "\n";
    }
    out.close();

    int nLineBreaks = 0;
    int breakLenghtTotal = 0;
    int longestBreak = 0;
    for (auto& hklLine : orderedHklLines)
        for (int i = 1; i < hklLine.size(); i++)
            if (hklLine[i] != shift + hklLine[i - 1])
            {
                nLineBreaks++;
                int breakLenght = hklLine[i][direction] - hklLine[i - 1][direction] + 1;
                if (breakLenght > longestBreak)
                    longestBreak = breakLenght;
                breakLenghtTotal += breakLenght;
            }
    cout << "n reflections = " << hkl.size() << "\n";
    cout << "n lines = " << orderedHklLines.size() << "\n";
    cout << "n line breaks = " << nLineBreaks << "\n";
    cout << "break length = " << breakLenghtTotal << "\n";
    cout << "longest break = " << longestBreak << "\n";
}

void testAdpCalc()
{
    Crystal crystal;
    crystal.unitCell.set(10, 10, 10, 90, 90, 90);
    crystal.atoms.resize(1);
    auto& atom = crystal.atoms[0];
    double u_iso = 0.01;
    atom.adp.push_back(u_iso);
    atom.type = "C";
    atom.coordinates = { 0.0, 0.0, 0.0 };

    AnyIamCalculator calc(crystal);
    vector<Vector3i> hkl = { {1,2,3}, {1,2,4}, {1,2,5}, {1,2,6}, {1,2,7}, {1,2,8} };
    vector<complex<double> > sf, sf_0_adps;
    calc.calculateStructureFactors(crystal.atoms, hkl, sf, vector<bool>(1, true));
    crystal.atoms[0].adp.clear();
    calc.calculateStructureFactors(crystal.atoms, hkl, sf_0_adps, vector<bool>(1, true));

    double t;
    ReciprocalLatticeUnitCell reciprocalUc(crystal.unitCell);
    Vector3d hklCart, l_cart;
    reciprocalUc.fractionalToCartesian(hkl[0], hklCart);
    double c_iter, c;
    double u_2_pi2 = u_iso * 2.0 * M_PI * M_PI;
    c = exp(-2 * u_2_pi2);
    reciprocalUc.fractionalToCartesian(hkl[0], hklCart);
    reciprocalUc.fractionalToCartesian(Vector3d(0,0,1), l_cart);
    double beta = l_cart * l_cart;
    c = exp(-2 * beta * u_2_pi2);
    double t0 = exp(-hklCart * hklCart * u_2_pi2);
    reciprocalUc.fractionalToCartesian(hkl[1], hklCart);
    double t1 = exp(-hklCart * hklCart * u_2_pi2);
    c_iter = t1 / t0;

    for (int hklIdx = 0; hklIdx < hkl.size(); hklIdx++)
    {
        reciprocalUc.fractionalToCartesian(hkl[hklIdx], hklCart);
        double h2 = hklCart * hklCart;
        //t = exp(-h2 * u_2_pi2);
        if (hklIdx == 0)
            t = t0;
        if(hklIdx == 1)
            t = t1;
        if (hklIdx > 1)
        {
            c_iter *= c;
            t *= c_iter;
        }
        cout << setw(20) << hkl[hklIdx] << " " << setw(30) << sf[hklIdx] << "  " << sf_0_adps[hklIdx] << " " << sf[hklIdx].real() / sf_0_adps[hklIdx].real() << " " << t << endl;
    }
    //##########################
    //   U anisotropic
    //##########################
    cout << "test anisotropic adp\n";

    crystal.atoms[0].adp = { 0.02200, 0.01630, 0.01257, -0.00795, 0.00475, -0.00413 };
    calc.calculateStructureFactors(crystal.atoms, hkl, sf, vector<bool>(1, true));
    vector<double> u_cart(6);
    StructuralParametersConverter converter;
    converter.convertADP(crystal.atoms[0].adp, u_cart, structural_parameters_convention::AdpConvention::U_cif, structural_parameters_convention::AdpConvention::U_cart);
    Matrix3d U(u_cart[0], u_cart[3], u_cart[4],
               u_cart[3], u_cart[1], u_cart[5],
               u_cart[4], u_cart[5], u_cart[2]);
    Matrix3d m = U* (2.0 * M_PI * M_PI);
    reciprocalUc.fractionalToCartesian(hkl[0], hklCart);
    c = exp(-2.0 * l_cart * m * l_cart);
    t0 = exp(-hklCart * m * hklCart);
    reciprocalUc.fractionalToCartesian(hkl[1], hklCart);
    t1 = exp(-hklCart * m * hklCart);
    c_iter = t1 / t0;

    for (int hklIdx = 0; hklIdx < hkl.size(); hklIdx++)
    {
        reciprocalUc.fractionalToCartesian(hkl[hklIdx], hklCart);
        double h2 = hklCart * hklCart;
        //t = exp(-h2 * u_2_pi2);
        if (hklIdx == 0)
            t = t0;
        if (hklIdx == 1)
            t = t1;
        if (hklIdx > 1)
        {
            c_iter *= c;
            t *= c_iter;
        }
        cout << setw(20) << hkl[hklIdx] << " " << setw(30) << sf[hklIdx] << "  " << sf_0_adps[hklIdx] << " " << sf[hklIdx].real() / sf_0_adps[hklIdx].real() << " " << t << endl;
    }

}

void check_line(int argc, char* argv[])
{
    vector<int> line;
    for(int i=1;i<argc;i++)
        line.push_back(stoi(argv[i]));
    cout << "line points_before_break points_after_break\n";
    for (int idx_in_line = 0; idx_in_line < line.size(); idx_in_line++)
    {
        int points_after_break = 0;
        int points_before_break = 0;
        for (int i = idx_in_line + 1; i < line.size() ; i++)
        {
            if (line[i] == line[i - 1] + 1)
                points_before_break++;
            else
                break;
        }
        for (int i = idx_in_line - 1; i >= 0; i--)
        {
            if (line[i] == line[i + 1] - 1)
                points_after_break++;
            else
                break;
        }
        cout << line[idx_in_line] << " " << points_before_break << " " << points_after_break << "\n";
    }

}

void calc_derivatives_numerically(
    const Crystal &crystal,
    SfCalculator* sfCalculator,
    const Vector3i& hkl,
    SfDerivativesAtHkl& derivatives,
    const vector<bool>& countAtom)
{
    double step=0.0001;
    double stepAdp = 0.001;
    complex<double> sf0, sf_plus, sf_minus;
    SfDerivativesAtHkl derivatives0, derivatives_plus, derivatives_minus;
    sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf0, derivatives0, countAtom);

    int nAtoms = crystal.atoms.size();
    derivatives.atomicPostionDerivatives.resize(nAtoms,Vector3<complex<double> >(0.0,0.0,0.0));
    derivatives.adpDerivatives.resize(nAtoms);
    derivatives.occupancyDerivatives.resize(nAtoms, 0.0);
    for (int coordIdx=0; coordIdx<3; coordIdx++)
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            auto atoms = crystal.atoms;
            atoms[atomIdx].coordinates[coordIdx] += step;
            sfCalculator->update(atoms);
            sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_plus, derivatives_plus, countAtom);
            atoms[atomIdx].coordinates[coordIdx] -= 2*step;
            sfCalculator->update(atoms);
            sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_minus, derivatives_minus, countAtom);
            derivatives.atomicPostionDerivatives[atomIdx][coordIdx] = (sf_plus - sf_minus) / (2 * step);
            atoms[atomIdx].coordinates[coordIdx] -= step;
        }

    for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        auto atoms = crystal.atoms;
        atoms[atomIdx].occupancy += step;
        sfCalculator->update(atoms);
        sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_plus, derivatives_plus, countAtom);
        atoms[atomIdx].occupancy -= 2 * step;
        sfCalculator->update(atoms);
        sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_minus, derivatives_minus, countAtom);
        derivatives.occupancyDerivatives[atomIdx] = (sf_plus - sf_minus) / (2 * step);
        atoms[atomIdx].occupancy += step;
        derivatives.adpDerivatives[atomIdx].resize(atoms[atomIdx].adp.size());

        for (int i = 0; i < atoms[atomIdx].adp.size(); i++)
        {
            atoms[atomIdx].adp[i] += stepAdp;
            sfCalculator->update(atoms);
            sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_plus, derivatives_plus, countAtom);
            atoms[atomIdx].adp[i] -= 2 * stepAdp;
            sfCalculator->update(atoms);
            sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_minus, derivatives_minus, countAtom);
            derivatives.adpDerivatives[atomIdx][i] = (sf_plus - sf_minus) / (2 * stepAdp);
            atoms[atomIdx].adp[i] -= stepAdp;
        }
    }

}

void calc_derivatives_numerically_shift_all(
    const Crystal& crystal,
    SfCalculator* sfCalculator,
    const Vector3i& hkl,
    SfDerivativesAtHkl& derivatives,
    const vector<bool>& countAtom)
{
    derivatives.atomicPostionDerivatives.resize(crystal.atoms.size());
    double step = 0.0001;
    complex<double> sf0, sf_plus, sf_minus;
    SfDerivativesAtHkl derivatives0, derivatives_plus, derivatives_minus;
    sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf0, derivatives0, countAtom);



    int nAtoms = crystal.atoms.size();
    vector<double> occupancies;
    for (auto& atom : crystal.atoms)
        occupancies.push_back(atom.occupancy);

    auto atoms = crystal.atoms;
    
    for (int coordinateIdx = 0; coordinateIdx < 3; coordinateIdx++)
    {
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            for (auto& atom : atoms)
            {
                atom.occupancy = 0.0;
                atom.coordinates[coordinateIdx] += step;
            }

            atoms[atomIdx].occupancy = occupancies[atomIdx];
            sfCalculator->update(atoms);
            sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_plus, derivatives_plus, countAtom);

            for (auto& atom : atoms)
                atom.coordinates[coordinateIdx] -= 2 * step;

            sfCalculator->update(atoms);
            sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_minus, derivatives_minus, countAtom);
            
            derivatives.atomicPostionDerivatives[atomIdx][coordinateIdx] = (sf_plus - sf_minus) / (2 * step);
            for (auto& atom : atoms)
                atom.coordinates[coordinateIdx] += step;

        }

        sfCalculator->update(crystal.atoms);
    }

}


void derivatives(
    const string& structureFile,
    const string& hklFile)
{
    
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<vector<complex<double> > > formFactors;
    vector<Vector3i> hkl;
    
    hkl_io::readHklIndices(hklFile, hkl);

    int nHkl = hkl.size();
    int nAtoms = crystal.atoms.size();

    nlohmann::json json_data;
    ifstream jsonFileStream("aspher.json");
    if (jsonFileStream.good())
        jsonFileStream >> json_data;
    jsonFileStream.close();
    auto sfCalculator = SfCalculator::create(crystal, json_data);

    vector<bool> countAtom(crystal.atoms.size(), true);
    vector<complex<double> > sf, sf_plus, sf_minus;
    vector<TargetFunctionAtomicParamDerivatives> dT_dp;
    vector<complex<double> > dt_df(nHkl, 0.0);
    // x y z U occ
    SfDerivativesAtHkl derivatives_ant, derivatives_num, derivatives_num_shift_all;
    //sfCalculator->calculateStructureFactors(crystal.atoms, hkl, sf, countAtom);
    dt_df[0] = 1.0;
    sfCalculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf, dT_dp, dt_df, countAtom);
    for (int i = 0; i < dT_dp.size(); i++)
        cout << i << " " << dT_dp[i].atomic_position_derivatives << "\n";
    
    ofstream out("derivatives");

    for (int hklIdx = 0; hklIdx < hkl.size(); hklIdx++)
    {
        out << "\n HKL = " << hkl[hklIdx] << "\n\n";
        calc_derivatives_numerically(crystal, sfCalculator, hkl[hklIdx], derivatives_num, countAtom);
        calc_derivatives_numerically_shift_all(crystal, sfCalculator, hkl[hklIdx], derivatives_num_shift_all, countAtom);
        sfCalculator->calculateStructureFactorsAndDerivatives(hkl[hklIdx], sf[hklIdx], derivatives_ant, countAtom);
        out << "dF/dxyz\n";
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            out << atomIdx << "\n";
            for (int i = 0; i < 3; i++)
                out << "    " << i << " " << fixed << setprecision(6) << derivatives_ant.atomicPostionDerivatives[atomIdx][i] << "  "
                << fixed << setprecision(6) << derivatives_num.atomicPostionDerivatives[atomIdx][i] << "  "
                << fixed << setprecision(6) << derivatives_num_shift_all.atomicPostionDerivatives[atomIdx][i] << "\n";
        }
        out << "dF/d_occ\n";
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
            out << atomIdx << " " << fixed << setprecision(6) << derivatives_ant.occupancyDerivatives[atomIdx] << "  "
            << fixed << setprecision(6) << derivatives_num.occupancyDerivatives[atomIdx] << "\n";
        out << "dF/d_adp\n";
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            out << atomIdx;
            for (int i = 0; i < derivatives_ant.adpDerivatives[atomIdx].size(); i++)
                out << "   " << i << " " << fixed << setprecision(6) << derivatives_ant.adpDerivatives[atomIdx][i] << "  "
                << fixed << setprecision(6) << derivatives_num.adpDerivatives[atomIdx][i] << "\n";
        }
    }

    for (int hklIdx = 0; hklIdx < hkl.size(); hklIdx++)
    {
        out << "\n HKL = " << hkl[hklIdx] << "\n\n";
        calc_derivatives_numerically(crystal, sfCalculator, hkl[hklIdx], derivatives_num, countAtom);
        calc_derivatives_numerically_shift_all(crystal, sfCalculator, hkl[hklIdx], derivatives_num_shift_all, countAtom);
        sfCalculator->calculateStructureFactorsAndDerivatives(hkl[hklIdx], sf[hklIdx], derivatives_ant, countAtom);
        out << "dF/dxyz\n";
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            for (int i = 0; i < 3; i++)
            {
                complex<double> v1 = derivatives_ant.atomicPostionDerivatives[atomIdx][i];
                complex<double> v2 = derivatives_ant.atomicPostionDerivatives[atomIdx][i];
                if (fabs(v1.real()) > 1e-10 || fabs(v2.real()) > 1e-10)
                    if (fabs(v1.real() - v2.real())/ (fabs(v1.real()) + fabs(v2.real())) > 1e-4)
                        out<< atomIdx << " " << i << " real\n";
                if (fabs(v1.imag()) > 1e-10 || fabs(v2.imag()) > 1e-10)
                    if (fabs(v1.imag() - v2.imag()) / (fabs(v1.imag()) + fabs(v2.imag())) > 1e-4)
                        out << atomIdx << " " << i << " imag\n";

            }
        }
        out << "dF/d_occ\n";
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            complex<double> v1 = derivatives_ant.occupancyDerivatives[atomIdx];
            complex<double> v2 = derivatives_ant.occupancyDerivatives[atomIdx];
            if (fabs(v1.real()) > 1e-10 || fabs(v2.real()) > 1e-10)
                if (fabs(v1.real() - v2.real()) / (fabs(v1.real()) + fabs(v2.real())) > 1e-4)
                    out << atomIdx << " " << " real\n";
            if (fabs(v1.imag()) > 1e-10 || fabs(v2.imag()) > 1e-10)
                if (fabs(v1.imag() - v2.imag()) / (fabs(v1.imag()) + fabs(v2.imag())) > 1e-4)
                    out << atomIdx << " " << " imag\n";
        }
        out << "dF/d_adp\n";
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            out << atomIdx;
            for (int i = 0; i < derivatives_ant.adpDerivatives[atomIdx].size(); i++)
            {
                complex<double> v1 = derivatives_ant.adpDerivatives[atomIdx][i];
                complex<double> v2 = derivatives_ant.adpDerivatives[atomIdx][i];
                if (fabs(v1.real()) > 1e-10 || fabs(v2.real()) > 1e-10)
                    if (fabs(v1.real() - v2.real()) / (fabs(v1.real()) + fabs(v2.real())) > 1e-4)
                        out << atomIdx << " " << i << " real\n";
                if (fabs(v1.imag()) > 1e-10 || fabs(v2.imag()) > 1e-10)
                    if (fabs(v1.imag() - v2.imag()) / (fabs(v1.imag()) + fabs(v2.imag())) > 1e-4)
                        out << atomIdx << " " << i << " imag\n";

            }
        }
    }


    out.close();
}

void printFractional(
    const string &structureFile, 
    const string& xyzFile)
{
    Crystal crystal;
    MoleculeData molData;
    structure_io::read_structure(structureFile, crystal);
    xyz_io::readXyz(xyzFile, molData);
    for (int i = 0; i < molData.atomPositions.size(); i++)
    {
        Vector3d r_frac;
        crystal.unitCell.cartesianToFractional(molData.atomPositions[i], r_frac);
        cout << left << setw(8) << periodic_table::symbol(molData.atomicNumbers[i]) << r_frac << endl;
    }

}

void copy_compare()
{
    auto starting_point = filesystem::current_path();

    for (auto entry : filesystem::directory_iterator(starting_point))
        if(filesystem::is_directory(entry.path()))
        {
            vector<string> words;
            string_utilities::split(entry.path().string(), words, '\\');
            string dirName = words.back();
            if (dirName == "compare")
                continue;

            filesystem::current_path(entry.path());
            string res = file_system_utilities::find_newest_file("res");
            string cif = file_system_utilities::find_newest_file("cif");
            string npy;
            vector<string> npyFiles;
            file_system_utilities::find_files("npy", npyFiles);
            for (auto npyFile : npyFiles)
                if (npyFile.find("discamb") == string::npos)
                    npy = npyFile;
            filesystem::copy(res, starting_point / "compare" / (dirName + ".res"));
            filesystem::copy(cif, starting_point / "compare" / (dirName + ".cif"));
            filesystem::copy(npy, starting_point / "compare" / (dirName + ".npy"));
            filesystem::current_path(starting_point);
        }
}

//double relative_l1_100_agreement_factor(
//    const vector<double> &v1,
//    const vector<double> &v2)
//{
//    double numerator, denominator;
//    int i, n = v1.size();
//    if (n != v2.size())
//        on_error::throwException("vectors size do not match when trying to calculate L1 agreement factor", __FILE__, __LINE__);
//    numerator = 0.0;
//    denominator = 0.0;
//
//    for (i = 0; i < n; i++)
//    {
//        numerator += abs(v1[i] - v2[i]);
//        denominator += abs(v1[i]) + abs(v2[i]);
//    }
//    if(denominator == 0)
//        on_error::throwException("denominator 0 when trying to calculate L1 agreement factor", __FILE__, __LINE__);
//
//    return numerator / denominator * 200;
//}
//
//void compare_derivatives(
//    const vector<TargetFunctionAtomicParamDerivatives>& dT_dp1,
//    const vector<TargetFunctionAtomicParamDerivatives>& dT_dp2,
//    bool &size_match,
//    double &d_xyz_agreement_factor,
//    double& d_adp_agreement_factor,
//    double& d_occ_agreement_factor,
//    double& d_fpfdp_agreement_factor)
//{
//    /*
//    Vector3<REAL> atomic_position_derivatives;
//    std::vector<REAL> adp_derivatives;
//    REAL occupancy_derivatives = 0;
//    */
//    int atomIdx, nAtoms = dT_dp1.size();
//    size_match = (nAtoms == dT_dp2.size());
//    vector<double> xyz1, xyz2, adps1, adps2, occ1, occ2;
//    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
//    {
//        if (dT_dp1[atomIdx].adp_derivatives.size() != dT_dp2[atomIdx].adp_derivatives.size())
//        {
//            size_match = false;
//            return;
//        }
//        for (int i = 0; i < 3; i++)
//        {
//            xyz1.push_back(dT_dp1[atomIdx].atomic_position_derivatives[i]);
//            xyz2.push_back(dT_dp2[atomIdx].atomic_position_derivatives[i]);
//        }
//        for (int i = 0; i < dT_dp1[atomIdx].adp_derivatives.size(); i++)
//        {
//            adps1.push_back(dT_dp1[atomIdx].adp_derivatives[i]);
//            adps2.push_back(dT_dp2[atomIdx].adp_derivatives[i]);
//        }
//        occ1.push_back(dT_dp1[atomIdx].occupancy_derivatives);
//        occ2.push_back(dT_dp2[atomIdx].occupancy_derivatives);
//    }
//    
//    d_xyz_agreement_factor=relative_l1_100_agreement_factor(xyz1, xyz2); 
//    d_adp_agreement_factor=relative_l1_100_agreement_factor(adps1, adps2);
//    d_occ_agreement_factor=relative_l1_100_agreement_factor(occ1, occ2);
//
//    //for(int )
//}

void taam_parallel(
    const string& structureFile,
    const string& hklFile,
    bool calcOnlyNew,
    bool sf_and_sfAndDf,
    bool anomalous)
{
    
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<vector<complex<double> > > formFactors;
    vector<Vector3i> hkl_all, hkl;
    hkl_io::readHklIndices(hklFile, hkl);
    //hkl_io::readHklIndices(hklFile, hkl_all);
    //set<Vector3i> uniqueHkl(hkl_all.begin(), hkl_all.end());
    //hkl.insert(hkl.end(),uniqueHkl.begin(), uniqueHkl.end());

    int nHkl = hkl.size();
    int nAtoms = crystal.atoms.size();

    nlohmann::json json_data;
    ifstream jsonFileStream("aspher.json");
    if (jsonFileStream.good())
        jsonFileStream >> json_data;
    jsonFileStream.close();
    //auto sfCalculator = SfCalculator::create(crystal, json_data);
    shared_ptr<SfCalculator> sfCalculator = shared_ptr<SfCalculator>(SfCalculator::create(crystal, json_data));
    json_data["algorithm"] = "macromol";
    shared_ptr<SfCalculator> sfCalculator2 = shared_ptr<SfCalculator>(SfCalculator::create(crystal, json_data));

    if (anomalous)
    {
        setAnomaluous(sfCalculator, crystal);
        setAnomaluous(sfCalculator2, crystal);
    }
    

    vector<bool> countAtom(crystal.atoms.size(), true);
    vector<complex<double> > sf_new, sf_new2, sf_standard, sf_standard2, sf_plus, sf_minus;
    vector<TargetFunctionAtomicParamDerivatives> dT_dp, dT_dp_new;
    vector<complex<double> > dt_df(nHkl, complex<double>(1.0,0.3));
    // x y z U occ
    SfDerivativesAtHkl derivatives_ant, derivatives_num, derivatives_num_shift_all;
    WallClockTimer timer;

    // structure factors call 'calculateStructureFactors'

    if (sf_and_sfAndDf)
    {
        if (!calcOnlyNew)
        {
            timer.start();
            sfCalculator->calculateStructureFactors(crystal.atoms, hkl, sf_standard, countAtom);
            cout << "time = " << timer.stop() << " ms\n";
        }
        timer.start();
        sfCalculator2->calculateStructureFactors(crystal.atoms, hkl, sf_new, countAtom);
        cout << "time = " << timer.stop() << " ms\n";
        cout << "agreement factor " << agreementFactor(sf_new, sf_standard) << "\n";
    }

    // structure factors and derivatives:  'calculateStructureFactorsAndDerivatives'
    if (!calcOnlyNew)
    {
        //auto sfCalculator = SfCalculator::create(crystal, json_data);
        timer.start();
        sfCalculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf_standard2, dT_dp, dt_df, countAtom);
        cout << "time = " << timer.stop() << " ms\n";
    }

    DerivativesSelector derivativesSelector;
    //derivativesSelector.d_adp = false;
    //derivativesSelector.d_xyz = false;
    timer.start();

    sfCalculator2->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf_new2, dT_dp_new, dt_df, countAtom, derivativesSelector);
    cout << "time = " << timer.stop() << " ms\n";
    if(!calcOnlyNew)
        cout << "agreement factor " << agreement_factors::value(sf_new2, sf_standard2) << "\n";

    if (sf_and_sfAndDf)
    {
        cout << "agreement factor standar sf vs sf_dsf " << agreementFactor(sf_standard, sf_standard2) << "\n";
        cout << "agreement factor new sf vs sf_dsf " << agreementFactor(sf_new, sf_new2) << "\n";
    }


    //return;

    // check calculateStructureFactorsAndDerivatives
    //cout<< "calculate structure factors ansd derivatives\n";
    //timer.start();
    //sfCalculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf_standard, dT_dp, dt_df, countAtom);
    //cout << "time = " << timer.stop() << " ms\n";
    //timer.start();
    //sfCalculator2->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf_new, dT_dp_new, dt_df, countAtom);
    //cout << "time = " << timer.stop() << " ms\n";

    bool size_match;
    double d_xyz_agreement_factor, d_adp_agreement_factor, d_occ_agreement_factor, d_fpfdp_agreement_factor;
    agreement_factors::for_derivatives(
        dT_dp,
        dT_dp_new,
        size_match,
        d_xyz_agreement_factor, d_adp_agreement_factor, d_occ_agreement_factor, d_fpfdp_agreement_factor);

    cout << "xyz : " << d_xyz_agreement_factor << "\n"
         << "adp : " << d_adp_agreement_factor << "\n"
         << "occ : " << d_occ_agreement_factor << "\n";


    //cout << "size match " << boolalpha << size_match << "\n"
    //    << "agreement factors\n"
    //    << "xyz : " << d_xyz_agreement_factor << "\n"
    //    << "adp : " << d_adp_agreement_factor << "\n"
    //    << "occ : " << d_occ_agreement_factor << "\n";
    

}


void convert_sph_harmonics_test()
{
    double v = 1.0 / sqrt(2.0);
    vector<vector<double> > newCoordinates{ {v,v,0.0}, {-v,v,0.0},{0.0,0.0,1.0} };
    vector<vector<double> > oldCoordinates{ {1.0,0.0,0.0}, {0.0,1.0,0.0},{0.0,0.0,1.0} };
    SphConverter sphConverter;
    vector<vector<vector<double> > > conversionMatrices;
    sphConverter.setMaxL(4);
    sphConverter.convert(oldCoordinates, newCoordinates, conversionMatrices);
    cout << conversionMatrices.size() << endl;
    vector<double> sph_l1_conv(3), sph_l1{0,0,1};

    for (int i = 0; i < 3; i++)
    {
        sph_l1_conv[i] = 0;
        for (int j = 0; j < 3; j++)
            sph_l1_conv[i] += conversionMatrices[1][i][j] * sph_l1[j];
        cout << sph_l1_conv[i] << " ";
    }

}

void sort_split_hkl(const string& hklFile, int nSets)
{
    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile.c_str(), hkl);
    vector<vector<Vector3i> > orderedHklLines;
    vector<vector<int> > mapToOriginalSetIndices;
    int direction = scattering_utilities::findPreferredHklOrderingDirection(hkl, orderedHklLines, mapToOriginalSetIndices);
    vector<vector<vector<Vector3i> > > splitOrderedLines;
    vector < vector < vector <pair<int, int> > > > splitOrderedIndices;
    vector<vector<vector<int> > > subsetDataHklIdxInOryginalSet;
    
    scattering_utilities::splitHklLines(nSets, orderedHklLines, mapToOriginalSetIndices, splitOrderedLines, splitOrderedIndices, subsetDataHklIdxInOryginalSet);
    Vector3i shift(0, 0, 0);
    shift[direction] = 1;

    ofstream out("sorted_hkl.txt");
    for (auto& hklLine : orderedHklLines)
    {
        for (auto& h : hklLine)
            out << h << " ";
        out << "\n";
    }
    out.close();


    ofstream out2("sorted_split_hkl.txt");

    for (int setIdx = 0; setIdx < nSets; setIdx++)
    {
        out2 << "\n SET " << setIdx + 1 << "\n\n";

        for (int i=0;i< splitOrderedLines[setIdx].size(); i++)
        {
            for (int j=0;j< splitOrderedLines[setIdx][i].size(); j++)
                out2 << splitOrderedLines[setIdx][i][j] << "  " << splitOrderedIndices[setIdx][i][j].first << " " << splitOrderedIndices[setIdx][i][j].second 
                     << " " << subsetDataHklIdxInOryginalSet[setIdx][i][j] << " , ";
            out2 << "\n";
        }
    }
    out2.close();

    int nLineBreaks = 0;
    int breakLenghtTotal = 0;
    int longestBreak = 0;
    for (auto& hklLine : orderedHklLines)
        for (int i = 1; i < hklLine.size(); i++)
            if (hklLine[i] != shift + hklLine[i - 1])
            {
                nLineBreaks++;
                int breakLenght = hklLine[i][direction] - hklLine[i - 1][direction] + 1;
                if (breakLenght > longestBreak)
                    longestBreak = breakLenght;
                breakLenghtTotal += breakLenght;
            }
    cout << "n reflections = " << hkl.size() << "\n";
    cout << "n lines = " << orderedHklLines.size() << "\n";
    cout << "n line breaks = " << nLineBreaks << "\n";
    cout << "break length = " << breakLenghtTotal << "\n";
    cout << "longest break = " << longestBreak << "\n";
}

void compare_olex_taam(
    const string &fcf_file,
    const string &dis_file)
{
    vector<cif_io::DataSet> data_sets;
    cif_io::readCif(fcf_file, data_sets);
    cif_io::DataSet& fcf = data_sets[0];
    vector<Vector3i> hkl;
    vector<complex<double> > sf_fcf, sf_discamb;
    vector<int> tagsIndices;
    int loopIdx;
    bool hassLoop = cif_io::findLoopIndex(fcf, { "_refln_index_h" }, loopIdx, tagsIndices);
    vector<string>& h_str = fcf.loops[loopIdx].values[0];
    vector<string>& k_str = fcf.loops[loopIdx].values[1];
    vector<string>& l_str = fcf.loops[loopIdx].values[2];
    vector<string>& a_str = fcf.loops[loopIdx].values[5];
    vector<string>& b_str = fcf.loops[loopIdx].values[6];

    for (int i = 0; i < h_str.size(); i++)
    {
        hkl.push_back({ stoi(h_str[i]), stoi(k_str[i]) ,stoi(l_str[i]) });
        sf_fcf.push_back({ stod(a_str[i]), stod(b_str[i]) });
    }

    ////

    Crystal crystal;

    structure_io::read_structure(dis_file, crystal);
    //vector<vector<complex<double> > > formFactors;
    //vector<Vector3i> hkl;

    //hkl_io::readHklIndices(hklFile, hkl);

    int nHkl = hkl.size();
    int nAtoms = crystal.atoms.size();

    nlohmann::json json_data;
    ifstream jsonFileStream("aspher.json");
    if (jsonFileStream.good())
        jsonFileStream >> json_data;
    jsonFileStream.close();
    auto sfCalculator = SfCalculator::create(crystal, json_data);

    vector<bool> countAtom(crystal.atoms.size(), true);
    sfCalculator->calculateStructureFactors(crystal.atoms, hkl, sf_discamb, countAtom);
    cout << "agreement factor " << agreementFactor(sf_discamb, sf_fcf);

}
struct Choice {
    bool dx = false;
    bool docc = false;
    bool dU = false;
    bool dfpfdp = false;
    void set(int option)
    {

    }
};

void convert(int& optionInt, Choice& optionStruc)
{

}

void options()
{
    // dx, docc, dU, dfpfdp
    
    int options;
    enum class settings  {dx = 0, docc=2, dU=4, dfpfdp=8};

}

void make_hkl(
    const string& structureFile,
    const string& indicesFile,
    const std::string &_jsonFile)
{
    string jsonFile = _jsonFile;
    if (jsonFile.empty())
        jsonFile = "aspher.json";
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<Vector3i> hkl;
    hkl_io::readHklIndices(indicesFile, hkl);
    vector<complex<double> > sf;
    vector<bool> countAtom(crystal.atoms.size(), true);
    auto sfCalculator = SfCalculator::create(crystal, jsonFile);
    sfCalculator->calculateStructureFactors(crystal.atoms, hkl, sf, countAtom);
    
    
    /*
    void writeShelxHkl(
        const std::string & fileName,
        const std::vector<Vector3i> &hkl,
        const std::vector<double> &intensities,
        const std::vector<double> &sigma,
        const std::vector<int> &batchNumber,
        bool freeFormat);
    */

    vector<double> intensities;
    vector<double> sigma;
    for (int i = 0; i < sf.size(); i++)
    {
        intensities.push_back(abs(sf[i]) * abs(sf[i]));
        sigma.push_back(0.02 * intensities.back() + 0.01);
    }
    vector<int> batchNumber(sf.size(), 1);


    hkl_io::writeShelxHkl("out.hkl", hkl, intensities, sigma, batchNumber, false);
}

void readFragments(
    const string& fragmentsFile,
    const Crystal& crystal,
    vector < vector <pair<int, std::string> > >& fragmentAtoms,
    vector<vector<int> > &atomsToAssign)
{
    fragmentAtoms.clear();
    atomsToAssign.clear();

    ifstream in(fragmentsFile);
    if (!in.good())
        on_error::throwException("cannot open fragments file " + fragmentsFile, __FILE__, __LINE__);

    string line;

    while (getline(in, line))
    {
        if (line.empty())
            continue;
        if (line[0] == '#')
            continue; // skip comments

        vector<int> fragmentAtomsToAssign;
        vector < pair<int, string> > atomListIntStr;
        vector < pair<string, string> > atomListStrStr;
        int nAtoms = stoi(line);
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            getline(in, line);
            vector<string> words;
            string_utilities::split(line, words, ' ');
            if (words.size() < 2)
                on_error::throwException("incorrect line in fragments file " + fragmentsFile + ": " + line, __FILE__, __LINE__);
            double weight = stod(words[0]);
            if(weight > 0.0)
                fragmentAtomsToAssign.push_back(atomIdx);
            string label = words[1];
            string symmOp = "x,y,z"; // default
            if (words.size() == 3)
                symmOp = words[2];
            atomListStrStr.push_back({ label, symmOp });
        }
        crystal_structure_utilities::convertAtomList(crystal, atomListStrStr, atomListIntStr);
        fragmentAtoms.push_back(atomListIntStr);
        atomsToAssign.push_back(fragmentAtomsToAssign);
    }
}

void type_assign_disorder(
    const string &structureFile,
    const string &fragmentsFile,
    const string& bankFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector < vector <pair<int, std::string> > > fragmentAtoms;
    vector<vector<int> > atomsToAssign;
    readFragments(fragmentsFile, crystal, fragmentAtoms, atomsToAssign);
    CrystalAtomTypeAssigner assigner;
    vector< vector<int> > typeID;
    vector< vector<LocalCoordinateSystem<AtomInCrystalID> > > lcs;

    //--------
    MATTS_BankReader bankReader;
    vector<AtomType> atomTypes;
    vector<AtomTypeHC_Parameters> typeParameters;
    BankSettings bankSettings;

    bankReader.read(bankFile, atomTypes, typeParameters, bankSettings);

    assigner.setAtomTypes(atomTypes);
 
    assigner.assign(crystal, fragmentAtoms, atomsToAssign, typeID, lcs);
    //--------
    ofstream out("assigned_types.txt");
    for (int i = 0; i < fragmentAtoms.size(); i++)
    {
        out << "Fragment " << i << "\n";
        for (int j = 0; j < atomsToAssign[i].size(); j++)
        {
            int atomIdx = fragmentAtoms[i][atomsToAssign[i][j]].first;
            out << "    " << crystal.atoms[atomIdx].label << " ";
            if(typeID[i][j]>=0)
                out << atomTypes[typeID[i][j]].id << " ";
            else
                out << "no type assigned ";
            out << "\n";
        }
    }
    out.close();

}

void type_assign_order(
    const string& structureFile,
    const string& bankFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    
    CrystalAtomTypeAssigner assigner;
    vector<int> typeID;
    vector<LocalCoordinateSystem<AtomInCrystalID> > lcs;

    //--------
    MATTS_BankReader bankReader;
    vector<AtomType> atomTypes;
    vector<AtomTypeHC_Parameters> typeParameters;
    BankSettings bankSettings;

    bankReader.read(bankFile, atomTypes, typeParameters, bankSettings);

    assigner.setAtomTypes(atomTypes);

    assigner.assign(crystal, typeID, lcs);
    ofstream out("assignment_info.txt");
    assigner.printAssignment(out, crystal, typeID, lcs);

}

void sf_taam_disorder(
    const string &strucureFile,
    std::vector<std::string> substructureFiles,
    const string &jsonFile_taam_multiordered,
    const string &jsonFile_taam_disordered,
    const string &jsonFile_taam_regular,
    const vector<string> &aspherFiles)
{
    Crystal crystal;
    int nSubstructures = substructureFiles.size();

    if (nSubstructures == 0)
        on_error::throwException("zero substructures defined", __FILE__, __LINE__);

    vector<Crystal> substructures(nSubstructures);
    for(int substructureIdx=0; substructureIdx<nSubstructures; substructureIdx++)
        structure_io::read_structure(substructureFiles[substructureIdx], substructures[substructureIdx]);
    structure_io::read_structure(strucureFile, crystal);

    Crystal crystal_buster = crystal;
    for (auto& atom : crystal_buster.atoms)
        atom.label += "   1    A    H105    Z N      1    A X CA     1    A";

    TaamSfCalculatorMultiOrderedImpl tamm_mo_calc(crystal, jsonFile_taam_multiordered);
    HcAtomBankStructureFactorCalculator2 taam_disordered_calc(crystal, jsonFile_taam_disordered);

    nlohmann::json json_data;
    ifstream jsonFileStream(jsonFile_taam_regular);

    if (jsonFileStream.good())
        jsonFileStream >> json_data;
    jsonFileStream.close();
    
    vector<shared_ptr<HcAtomBankStructureFactorCalculator2> > taam_regular_calc(nSubstructures);// (crystal, jsonFile_taam_disordered);
    for (int substructureIdx = 0; substructureIdx < nSubstructures; substructureIdx++)
        taam_regular_calc[substructureIdx] = make_shared<HcAtomBankStructureFactorCalculator2>(substructures[substructureIdx], json_data);

    vector<shared_ptr<SfCalculator> > aspherSfCalculators;
    int aspherFileIdx = 1;
    for (auto const& aspherFile : aspherFiles)
    {
        cout << "reading " << aspherFile << "\n";
        nlohmann::json aspherJson;
        ifstream aspherJsonFileStream(aspherFile);
        if (aspherJsonFileStream.good())
            aspherJsonFileStream >> aspherJson;
        aspherJsonFileStream.close();
        if(aspherFileIdx !=3)
            aspherSfCalculators.push_back(shared_ptr<SfCalculator>(SfCalculator::create(crystal, aspherJson)));
        else
        {
            cout << "buster tyoe labels used with " << aspherFile << "\n";
            aspherSfCalculators.push_back(shared_ptr<SfCalculator>(SfCalculator::create(crystal_buster, aspherJson)));
        }
        aspherFileIdx++;
    }

    int nAdditionalCalculators = aspherSfCalculators.size();

   // vector<Vector3i> hkl{ Vector3i(0,0,1), Vector3i(0,0,2), Vector3i(0,2,0) };
    //vector<Vector3i> hkl{ Vector3i(0,2,0) };

    vector<Vector3i> hkl{
        { 0, 0, 1 }, { 0, 0, 2 }, { 0, 0, 3 }, { 0, 1, 0 }, { 0, 1, 1 }, { 0, 1, 2 },
        { 0, 1, 3 }, { 0, 2, 0 }, { 0, 2, 1 }, { 0, 2, 2 }, { 0, 2, 3 }, { 0, 3, 0 },
        { 0, 3, 1 }, { 0, 3, 2 }, { 0, 3, 3 }, { 1, 0, 0 }, { 1, 0, 1 }, { 1, 0, 2 },
        { 1, 0, 3 }, { 1, 1, 0 }, { 1, 1, 1 }, { 1, 1, 2 }, { 1, 1, 3 }, { 1, 2, 0 },
        { 1, 2, 1 }, { 1, 2, 2 }, { 1, 2, 3 }, { 1, 3, 0 }, { 1, 3, 1 }, { 1, 3, 2 },
        { 1, 3, 3 }, { 2, 0, 0 }, { 2, 0, 1 }, { 2, 0, 2 }, { 2, 0, 3 }, { 2, 1, 0 },
        { 2, 1, 1 }, { 2, 1, 2 }, { 2, 1, 3 }, { 2, 2, 0 }, { 2, 2, 1 }, { 2, 2, 2 },
        { 2, 2, 3 }, { 2, 3, 0 }, { 2, 3, 1 }, { 2, 3, 2 }, { 2, 3, 3 }, { 3, 0, 0 },
        { 3, 0, 1 }, { 3, 0, 2 }, { 3, 0, 3 }, { 3, 1, 0 }, { 3, 1, 1 }, { 3, 1, 2 },
        { 3, 1, 3 }, { 3, 2, 0 }, { 3, 2, 1 }, { 3, 2, 2 }, { 3, 2, 3 }, { 3, 3, 0 },
        { 3, 3, 1 }, { 3, 3, 2 }, { 3, 3, 3 }
    };



    //#######################################
    //   structure factors
    //#######################################

    vector<complex<double> > f_mo, f_dis, f_reg;
    vector<vector<complex<double> > > f_part(nSubstructures),f_additional(nAdditionalCalculators);

    cout << "tamm_mo_calc\n";
    tamm_mo_calc.calculateStructureFactors(crystal.atoms, hkl, f_mo, vector<bool>(crystal.atoms.size(), true));
    cout << "taam_disordered_calc\n";
    taam_disordered_calc.calculateStructureFactors(crystal.atoms, hkl, f_dis, vector<bool>(crystal.atoms.size(), true));
    
    for (int substructureIdx = 0; substructureIdx < nSubstructures; substructureIdx++)
    {
        cout << "taam_regular_calc " << substructureIdx << "\n";
        taam_regular_calc[substructureIdx]->calculateStructureFactors(substructures[substructureIdx].atoms, hkl, f_part[substructureIdx],
            vector<bool>(substructures[substructureIdx].atoms.size(), true));
    }

    //vector<complex
    f_reg = f_part[0];
    int nHkl = hkl.size();
    for (int substructureIdx = 1; substructureIdx < nSubstructures; substructureIdx++)
        for (int i = 0; i < nHkl; i++)
            f_reg[i] += f_part[substructureIdx][i];

    for (int i = 0; i < nAdditionalCalculators; i++)
        aspherSfCalculators[i]->calculateStructureFactors(crystal.atoms, hkl, f_additional[i]);

    cout << "structure factors comparison - methods: reglar vs. disordered\n"
         << agreement_factors::value(f_dis, f_reg) << "\n";
    cout << "structure factors comparison - methods: reglar vs. multi-ordered\n"
        << agreement_factors::value(f_reg, f_mo) << "\n";
    for (int i = 0; i < nAdditionalCalculators; i++)
        cout << "structure factors comparison - methods: reglar vs. method " << i+1 << "\n"
             << agreement_factors::value(f_reg, f_additional[i]) << "\n";

        


    /*
    for (int i = 0; i < nHkl; i++)
    {
        cout << f_mo[i] << " " << f_dis[i] << f_reg[i];
        for (int j = 0; j < nAdditionalCalculators; j++)
            cout << f_additional[j][i] << " ";
        cout << endl;
    }
    */

    //#######################################
    //   structure factor derivatives
    //#######################################

    vector<TargetFunctionAtomicParamDerivatives> dT_dp_reg, dT_dp_mo, dT_dp_dis;
    vector< vector<TargetFunctionAtomicParamDerivatives> > dT_dp_additional(nAdditionalCalculators);
    vector<vector<TargetFunctionAtomicParamDerivatives> > dT_dp_reg_partial(nSubstructures);
    vector<std::complex<double> > dTarget_df(nHkl, 1.0);

    cout << "tamm_mo_calc derivatives\n";
    tamm_mo_calc.calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, f_mo, dT_dp_mo, dTarget_df);
    cout << "taam_disordered_calc derivatives\n";
    taam_disordered_calc.calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, f_dis, dT_dp_dis, dTarget_df);

    for (int i = 0; i < nAdditionalCalculators; i++)
    {
        cout << "derivatives additional calculator " << i+1 << "\n";
        aspherSfCalculators[i]->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, f_dis, dT_dp_additional[i], dTarget_df);
    }


    for (int substructureIdx = 0; substructureIdx < nSubstructures; substructureIdx++)
    {
        cout << "taam_regular_calc derivatives " << substructureIdx << "\n";
        taam_regular_calc[substructureIdx]->calculateStructureFactorsAndDerivatives(substructures[substructureIdx].atoms, hkl, f_part[substructureIdx],
            dT_dp_reg_partial[substructureIdx], dTarget_df,
            vector<bool>(substructures[substructureIdx].atoms.size(), true));
    }
    
    int atomIdx, nAtoms = crystal.atoms.size();
    TargetFunctionAtomicParamDerivatives dT_dp_0;
    dT_dp_0.atomic_position_derivatives.set(0.0, 0.0, 0.0);
    dT_dp_0.occupancy_derivatives = 0.0;
    dT_dp_reg.assign(nAtoms, dT_dp_0);
    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        dT_dp_reg[atomIdx].adp_derivatives.assign(crystal.atoms[atomIdx].adp.size(), 0.0);
    vector<double> total_weight(nAtoms, 0.0);
    for (int substructureIdx = 0; substructureIdx < nSubstructures; substructureIdx++)
    {
        map<string, int> label2idx_substructure;
        for (int i = 0; i < substructures[substructureIdx].atoms.size(); i++)
            label2idx_substructure[substructures[substructureIdx].atoms[i].label] = i;

        for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            if (label2idx_substructure.count(crystal.atoms[atomIdx].label) == 0)
                continue;
            int idxPartial = label2idx_substructure[crystal.atoms[atomIdx].label];
            int nAdpComponents = crystal.atoms[atomIdx].adp.size();
            for (int i = 0; i < nAdpComponents; i++)
                dT_dp_reg[atomIdx].adp_derivatives[i] += dT_dp_reg_partial[substructureIdx][idxPartial].adp_derivatives[i];
            dT_dp_reg[atomIdx].atomic_position_derivatives += dT_dp_reg_partial[substructureIdx][idxPartial].atomic_position_derivatives;
            dT_dp_reg[atomIdx].occupancy_derivatives += dT_dp_reg_partial[substructureIdx][idxPartial].occupancy_derivatives *
                substructures[substructureIdx].atoms[idxPartial].occupancy;
            total_weight[atomIdx] += substructures[substructureIdx].atoms[idxPartial].occupancy;
        }
    }
    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        dT_dp_reg[atomIdx].occupancy_derivatives /= total_weight[atomIdx];
    // dT_dp_reg, dT_dp_mo, dT_dp_dis;
    bool size_match;
    double rel_l1_100_adp, rel_l1_100_xyz, rel_l1_100_occ, rel_l1_100_fpfdp;
    agreement_factors::for_derivatives(dT_dp_reg, dT_dp_mo, size_match, rel_l1_100_xyz, rel_l1_100_adp, rel_l1_100_occ, rel_l1_100_fpfdp);
    cout<< "derivatives comparison - methods: reglar vs. multi-ordered\n"
        << "  xyz " << rel_l1_100_xyz << "\n"
        << "  adp " << rel_l1_100_adp << "\n"
        << "  occ " << rel_l1_100_occ << "\n";
    agreement_factors::for_derivatives(dT_dp_reg, dT_dp_dis, size_match, rel_l1_100_xyz, rel_l1_100_adp, rel_l1_100_occ, rel_l1_100_fpfdp);
    cout << "derivatives comparison - methods: reglar vs. disordered\n"
        << "  xyz " << rel_l1_100_xyz << "\n"
        << "  adp " << rel_l1_100_adp << "\n"
        << "  occ " << rel_l1_100_occ << "\n";
    for (int i = 0; i < nAdditionalCalculators; i++)
    {
        double af_xyz, af_adp, af_occ, af_fpfdp;
        agreement_factors::for_derivatives(dT_dp_reg, dT_dp_additional[i], size_match, af_xyz, af_adp, af_occ, af_fpfdp);
        
        cout << "derivatives comparison - methods: reglar vs. method " << i + 1 << "\n"
            << "  xyz " << af_xyz << "\n"
            << "  adp " << af_adp << "\n"
            << "  occ " << af_occ << "\n";

    }

    //dT_dp_additional[i]
    //#######################################
    //   atomic form factors
    //#######################################

    vector < vector<complex<double> > > regular_ff, multi_ordered_ff, disordered_ff, substructure_ff;

    tamm_mo_calc.calculateFormFactors(hkl, multi_ordered_ff, vector<bool>(crystal.atoms.size(), true));
    taam_disordered_calc.calculateFormFactors(hkl, disordered_ff, vector<bool>(crystal.atoms.size(), true));
    vector<vector<int> > substructureAtom2StructureAtom(nSubstructures);
    map<string, int> label2idx;
    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        label2idx[crystal.atoms[atomIdx].label] = atomIdx;

    regular_ff.assign(nHkl, vector<complex<double> >(nAtoms, 0.0));

    for (int substructureIdx = 0; substructureIdx < nSubstructures; substructureIdx++)
    {
        taam_regular_calc[substructureIdx]->calculateFormFactors(hkl, substructure_ff,
            vector<bool>(substructures[substructureIdx].atoms.size(), true));
        int nAtomsSubstructure = substructures[substructureIdx].atoms.size();
        for (int atomIdxSubstructure = 0; atomIdxSubstructure < nAtomsSubstructure; atomIdxSubstructure++)
        {
            int atomIdx = label2idx[substructures[substructureIdx].atoms[atomIdxSubstructure].label];
            for (int hklIdx = 0; hklIdx < nHkl; hklIdx++)
                regular_ff[hklIdx][atomIdx] += substructure_ff[hklIdx][atomIdxSubstructure]*substructures[substructureIdx].atoms[atomIdxSubstructure].occupancy;
        }
    }
    for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        for (int hklIdx = 0; hklIdx < nHkl; hklIdx++)
            regular_ff[hklIdx][atomIdx] /= total_weight[atomIdx];


    vector<double> atomic_agreement_factors;
    agreement_factors::for_atomic_form_factors(regular_ff, multi_ordered_ff, atomic_agreement_factors);
    auto it = max_element(atomic_agreement_factors.begin(), atomic_agreement_factors.end());
    int idx = distance(atomic_agreement_factors.begin(), it);
    cout << "max agreement factor for atoms (reglar vs. multi-ordered)\n"
        << " " << *it << " for " << crystal.atoms[idx].label << "\n";
    
    agreement_factors::for_atomic_form_factors(regular_ff, disordered_ff, atomic_agreement_factors);
    it = max_element(atomic_agreement_factors.begin(), atomic_agreement_factors.end());
    idx = distance(atomic_agreement_factors.begin(), it);
    cout << "max agreement factor for atoms (reglar vs. disordered)\n"
        << " " << *it << " for " << crystal.atoms[idx].label << "\n";

    for (int i = 0; i < nAdditionalCalculators; i++)
    {
        vector < vector<complex<double> > > additional_ff;
        aspherSfCalculators[i]->calculateFormFactors(hkl, additional_ff, vector<bool>(crystal.atoms.size(), true));

        agreement_factors::for_atomic_form_factors(regular_ff, additional_ff, atomic_agreement_factors);
        it = max_element(atomic_agreement_factors.begin(), atomic_agreement_factors.end());
        idx = distance(atomic_agreement_factors.begin(), it);
        cout << "max agreement factor for atoms (reglar vs. model" << i+1 << ")\n"
            << " " << *it << " for " << crystal.atoms[idx].label << "\n";

    }


}

void test_json()
{
    nlohmann::json data;
    data["list"] = { 1,2,3 };
    for (auto& item : data["list"].items())
        cout << item.key() << " " << item.value() << "\n";
    data["list2"] = R"(
      [ ["C1",0.1],["C2",0.2]]
      )"_json;
    for (auto& item : data["list2"].items())
        cout << item.key() << " " << item.value() << "\n";

    /*
    43, 42, 12
    41, 40, 11

    32, 33, 14
    34, 35, 15

    19, 20, 38, 39
    17, 18, 36, 37
    */
}

string convertBusterLabel(
    const string& label)
{
    string newLabel;
    size_t pos = label.find('.');
    if (pos == string::npos)
        newLabel = label;
    else
    {
        string dotChar = label.substr(pos, 2);
        newLabel = label.substr(0, pos) + label.substr(pos + 2) + dotChar;
    }
    return newLabel;
}

void test()
{
    
    cout<< convertBusterLabel("H2.B   1    A    H105    Z N      1    A X CA     1    A") << "\n";
    cout << convertBusterLabel("H2   1    A    H105    Z N      1    A X CA     1    A") << "\n";
}

void point_group_test()
{
    vector<string> pg_222 = { "x,y,x", "-x,-y,z", "-x,y,-z", "x,-y,-z" };
    vector<string> pg_222_reordered = { "-x,-y,z", "x,y,x", "x,-y,-z", "-x,y,-z" };
    vector<int> canonical_order;
    string pg = crystallographic_point_group_tables::findPointGroup(pg_222, canonical_order);
    cout<< pg << "\n";
    for (int i : canonical_order)
        cout << i << "\n";
    pg = crystallographic_point_group_tables::findPointGroup(pg_222_reordered, canonical_order);
    cout << pg << "\n";
    for (int i : canonical_order)
        cout << i << "\n";

}

template<int N>
int sum_to_n()
{
    int x = 0;
    for (int i = 1; i < N; i++)
        x += i;
    return x;
}

template<>
int sum_to_n<3>()
{
    return 111;
}

void three_way_sf_calculation(
    const Crystal& crystal,
    shared_ptr<SfCalculator>& calculator,
    const  vector<Vector3i>& hkl,
    vector<complex<double> >& sf, 
    vector<complex<double> >& sf_with_derivatives_1,
    vector<complex<double> >& sf_with_derivatives_2)
{
    vector<bool> countAtom(crystal.atoms.size(), true);
    vector<complex<double> > dt_df(hkl.size(), complex<double>(1.0, 0.3));
    vector<TargetFunctionAtomicParamDerivatives> dTarget_dparam;
    discamb::SfDerivativesAtHkl derivatives;

    calculator->calculateStructureFactors(crystal.atoms, hkl, sf);
    calculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkl, sf_with_derivatives_1, dTarget_dparam, dt_df, countAtom);
    sf_with_derivatives_2.resize(hkl.size());
    for (int i = 0; i < hkl.size(); i++)
        calculator->calculateStructureFactorsAndDerivatives(hkl[i], sf_with_derivatives_2[i], derivatives, countAtom);
}

void test_anomalous(
    const string &modelName,
    const Crystal &crystal,
    shared_ptr<SfCalculator> &calculator,
    const  vector<Vector3i> &hkl,
    vector<complex<double> > &d_sf)
{
    vector<complex<double> > sf, sf_anomalous, sf_with_derivatives_1, sf_with_derivatives_1_anomalous, sf_with_derivatives_2, sf_with_derivatives_2_anomalous;

    calculator->setAnomalous(vector<complex<double> >(crystal.atoms.size(), 0.0));

    three_way_sf_calculation(crystal, calculator, hkl, sf, sf_with_derivatives_1, sf_with_derivatives_2);

    vector<complex<double> > df{ {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0.002,0.002}, {0.004,0.003}, {0.008,0.006} };
    vector<complex<double> > anomalous;
    vector<int> atomic_numbers;
    crystal_structure_utilities::atomicNumbers(crystal, atomic_numbers);

    for (int z : atomic_numbers)
        if (z < 9)
            anomalous.push_back(df[z]);
        else
            anomalous.push_back(0.0);
    
    calculator->setAnomalous(anomalous);

    three_way_sf_calculation(crystal, calculator, hkl, sf_anomalous, sf_with_derivatives_1_anomalous, sf_with_derivatives_2_anomalous);

    cout << "test for " << modelName << "\n";
    cout << " no anomalous vs anomalous:\n" 
         << "  " << agreement_factors::value(sf, sf_anomalous) << "\n"
         << "  " << agreement_factors::value(sf_with_derivatives_1, sf_anomalous) << "\n"
         << "  " << agreement_factors::value(sf_with_derivatives_2, sf_anomalous) << "\n"
         << "  " << agreement_factors::value(sf_with_derivatives_2, sf_with_derivatives_1_anomalous) << "\n"
         << "  " << agreement_factors::value(sf_with_derivatives_2, sf_with_derivatives_2_anomalous) << "\n";
    int nHkl = hkl.size();
    d_sf.resize(nHkl);
    for (int i = 0; i < nHkl; i++)
        d_sf[i] = sf[i] - sf_anomalous[i];
}

void test_anomalous(
    const string& structure_file_name)
{
    Crystal crystal;
    structure_io::read_structure(structure_file_name, crystal);

    auto iam = SfCalculator::create_shared_ptr(crystal, {{ "model", "IAM" }});
    auto taam_standard = SfCalculator::create_shared_ptr(crystal, { { "model", "TAAM" }, { "algorithm", "standard"}, {"bank path","MATTS2021databank.txt"}});
    auto taam_macromol = SfCalculator::create_shared_ptr(crystal, { { "model", "TAAM" }, { "algorithm", "macromol"}, {"bank path","MATTS2021databank.txt"} });

    vector<Vector3i> hkl{
    { 0, 0, 1 }, { 0, 0, 2 }, { 0, 0, 3 }, { 0, 1, 0 }, { 0, 1, 1 }, { 0, 1, 2 },
    { 0, 1, 3 }, { 0, 2, 0 }, { 0, 2, 1 }, { 0, 2, 2 }, { 0, 2, 3 }, { 0, 3, 0 },
    { 0, 3, 1 }, { 0, 3, 2 }, { 0, 3, 3 }, { 1, 0, 0 }, { 1, 0, 1 }, { 1, 0, 2 },
    { 1, 0, 3 }, { 1, 1, 0 }, { 1, 1, 1 }, { 1, 1, 2 }, { 1, 1, 3 }, { 1, 2, 0 },
    { 1, 2, 1 }, { 1, 2, 2 }, { 1, 2, 3 }, { 1, 3, 0 }, { 1, 3, 1 }, { 1, 3, 2 },
    { 1, 3, 3 }, { 2, 0, 0 }, { 2, 0, 1 }, { 2, 0, 2 }, { 2, 0, 3 }, { 2, 1, 0 },
    { 2, 1, 1 }, { 2, 1, 2 }, { 2, 1, 3 }, { 2, 2, 0 }, { 2, 2, 1 }, { 2, 2, 2 },
    { 2, 2, 3 }, { 2, 3, 0 }, { 2, 3, 1 }, { 2, 3, 2 }, { 2, 3, 3 }, { 3, 0, 0 },
    { 3, 0, 1 }, { 3, 0, 2 }, { 3, 0, 3 }, { 3, 1, 0 }, { 3, 1, 1 }, { 3, 1, 2 },
    { 3, 1, 3 }, { 3, 2, 0 }, { 3, 2, 1 }, { 3, 2, 2 }, { 3, 2, 3 }, { 3, 3, 0 },
    { 3, 3, 1 }, { 3, 3, 2 }, { 3, 3, 3 }
    };
    int nHkl = hkl.size();
    vector<complex<double> > d_sf_iam, d_sf_taam_standard, d_sf_taam_macromol;

    test_anomalous("IAM", crystal, iam, hkl, d_sf_iam);
    test_anomalous("TAAM standard", crystal, taam_standard, hkl, d_sf_taam_standard);
    test_anomalous("TAAM macromol", crystal, taam_macromol, hkl, d_sf_taam_macromol);

    cout << "anomalous diff - IAM vs. TAAM standard " << agreement_factors::value(d_sf_iam, d_sf_taam_standard) << "\n"
         << "anomalous diff - IAM vs. TAAM macromol " << agreement_factors::value(d_sf_iam, d_sf_taam_macromol) << "\n";
    // no anomalous
    
    //three_way_sf_calculation(crystal, iam, hkl, d_sf_iam);
    //three_way_sf_calculation(crystal, taam_standard, hkl, sf_taam_standard, sf_taam_standard_with_derivatives, sf_taam_standard_with_derivatives2);
    //three_way_sf_calculation(crystal, taam_macromol, hkl, sf_taam_macromol, sf_taam_macromol_with_derivatives, sf_taam_macromol_with_derivatives2);

}

void test_neighbour()
{
    Crystal crystal;
    structure_io::read_structure("urea.res", crystal);
    UnitCellContent unitCellContent(crystal);
    UnitCellContent::AtomID atomId(4, Vector3i(0, 0, -2));
    vector<UnitCellContent::AtomID> centralPart{ atomId };
    vector< vector< pair< UnitCellContent::AtomID, UnitCellContent::AtomID > > > networkBonds;
    std::vector< std::vector<discamb::UnitCellContent::AtomID> > molecules;
    structural_properties::splitUnitCellIntoMolecules(unitCellContent, molecules, networkBonds);
    vector<UnitCellContent::AtomID> clusterAtoms;
    structural_properties::makeCluster(unitCellContent, centralPart, molecules, clusterAtoms, 2.1, false);
    for (auto& atom : clusterAtoms)
        cout << atom.atomIndex << " " << atom.unitCellPosition << "n";
}

void test_atom_position()
{
    Crystal crystal;
    structure_io::read_structure("urea.res", crystal);

    for (auto& atom : crystal.atoms)
    {
        Vector3d xyz;
        crystal.unitCell.fractionalToCartesian(atom.coordinates, xyz);
        cout << atom.label << " " << xyz << endl;
    }

    UnitCellContent unitCellContent(crystal);
    int nAtoms = crystal.atoms.size();
    for (int i = 0; i < nAtoms; i++)
    {
        UnitCellContent::AtomID atomId;
        unitCellContent.findAtom(crystal.atoms[i].label, "x,y,z", atomId);
        cout << crystal.atoms[i].label << " " << atomId.atomIndex << " " << atomId.unitCellPosition << endl;
    }
    //UnitCellContent::AtomID atomId(4, Vector3i(0, 0, -2));
    //vector<UnitCellContent::AtomID> centralPart{ atomId };
    //vector< vector< pair< UnitCellContent::AtomID, UnitCellContent::AtomID > > > networkBonds;
    //std::vector< std::vector<discamb::UnitCellContent::AtomID> > molecules;
    //structural_properties::splitUnitCellIntoMolecules(unitCellContent, molecules, networkBonds);
    //vector<UnitCellContent::AtomID> clusterAtoms;
    //structural_properties::makeCluster(unitCellContent, centralPart, molecules, clusterAtoms, 2.1, false);
    //for (auto& atom : clusterAtoms)
    //    cout << atom.atomIndex << " " << atom.unitCellPosition << "n";
}

void test_find_neighbour()
{
    Crystal crystal;
    structure_io::read_structure("urea.res", crystal);
    UnitCellContent unitCellContent(crystal);
    UnitCellContent::AtomID atomId(4);
    vector<UnitCellContent::AtomID> centralPart{ atomId }, clusterAtoms;
    structural_properties::makeAtomsCluster(unitCellContent, centralPart, clusterAtoms, 2.1, false);
    for (auto& atom : clusterAtoms)
        cout << atom.atomIndex << " " << atom.unitCellPosition << endl;
}

void get_representatives()
{
    Crystal crystal;
    structure_io::read_structure("urea.res", crystal);
    nlohmann::json data;
    data["model"] = "HAR";
    std::vector<QmFragmentInCrystal> crystalFragments;
    ham_settings::setCrystalFragments(data, crystal, crystalFragments);
    vector<vector<AtomRepresentativeInfo> > repesentatives;
    vector<vector<pair<string, string> > > subsystemAtoms(1);
    subsystemAtoms[0] = {
        {"C","x,y,z"},
        {"O","x,y,z"},
        {"N","x,y,z"},
        {"N","-x,-y+1,z"},
        {"Hb","x,y,z"},
        {"Ha","x,y,z"},
        {"Hb","-x,-y+1,z"},
        {"Ha","-x,-y+1,z"}
    };
    gar_utilities::findDefaultRepresentatives(
        crystal, subsystemAtoms, repesentatives);


    
    ham_settings::setRepresentatives(data, crystal, crystalFragments, repesentatives);
    UnitCellContent unitCellContent(crystal);
}

void frozen_lcs()
{
    
    nlohmann::json aspher_frozen = nlohmann::json::parse(R"(
  {
    "model": "taam",
    "bank path":"MATTS2021databank.txt",
    "algorithm": "macromol",
    "frozen lcs": true
  }
)");

    nlohmann::json aspher_no_frozen = nlohmann::json::parse(R"(
  {
    "model": "taam",
    "bank path":"MATTS2021databank.txt",
    "algorithm": "macromol",
    "frozen lcs": false
  }
)");

    Crystal crystal, crystal_rot;
    structure_io::read_structure("l_ala.res", crystal);
    crystal_rot = crystal;
    Vector3d n, h1, h2, h3, frac, v1, v2, v3, d1, d2, d3;
    crystal.unitCell.fractionalToCartesian(crystal.atoms[0].coordinates, n);
    crystal.unitCell.fractionalToCartesian(crystal.atoms[1].coordinates, h1);
    crystal.unitCell.fractionalToCartesian(crystal.atoms[2].coordinates, h2);
    crystal.unitCell.fractionalToCartesian(crystal.atoms[3].coordinates, h3);
    v1 = h1 - n;
    v2 = h2 - n;
    v3 = h3 - n;
    
    d1 = v1 + v2;
    d1 = 1.02 * d1 / sqrt(d1 * d1);
    d2 = v2 + v3;
    d2 = 1.02 * d2 / sqrt(d2 * d2);
    d3 = v3 + v1;
    d3 = 1.02 * d3 / sqrt(d3 * d3);

    h1 = n + d1;
    h2 = n + d2;
    h3 = n + d3;

    crystal.unitCell.cartesianToFractional(h1, crystal_rot.atoms[1].coordinates);
    crystal.unitCell.cartesianToFractional(h2, crystal_rot.atoms[2].coordinates);
    crystal.unitCell.cartesianToFractional(h3, crystal_rot.atoms[3].coordinates);

    auto fcal_frozen = SfCalculator::create_shared_ptr(crystal, aspher_frozen);
    auto fcal_no_frozen = SfCalculator::create_shared_ptr(crystal, aspher_no_frozen);

    structure_io::write_structure("l_ala_rot.res", crystal_rot);

    vector<Vector3i> hkl{
    { 0, 0, 1 }, { 0, 0, 2 }, { 0, 0, 3 }, { 0, 1, 0 }, { 0, 1, 1 }, { 0, 1, 2 },
    { 0, 1, 3 }, { 0, 2, 0 }, { 0, 2, 1 }, { 0, 2, 2 }, { 0, 2, 3 }, { 0, 3, 0 },
    { 0, 3, 1 }, { 0, 3, 2 }, { 0, 3, 3 }, { 1, 0, 0 }, { 1, 0, 1 }, { 1, 0, 2 },
    { 1, 0, 3 }, { 1, 1, 0 }, { 1, 1, 1 }, { 1, 1, 2 }, { 1, 1, 3 }, { 1, 2, 0 },
    { 1, 2, 1 }, { 1, 2, 2 }, { 1, 2, 3 }, { 1, 3, 0 }, { 1, 3, 1 }, { 1, 3, 2 },
    { 1, 3, 3 }, { 2, 0, 0 }, { 2, 0, 1 }, { 2, 0, 2 }, { 2, 0, 3 }, { 2, 1, 0 },
    { 2, 1, 1 }, { 2, 1, 2 }, { 2, 1, 3 }, { 2, 2, 0 }, { 2, 2, 1 }, { 2, 2, 2 },
    { 2, 2, 3 }, { 2, 3, 0 }, { 2, 3, 1 }, { 2, 3, 2 }, { 2, 3, 3 }, { 3, 0, 0 },
    { 3, 0, 1 }, { 3, 0, 2 }, { 3, 0, 3 }, { 3, 1, 0 }, { 3, 1, 1 }, { 3, 1, 2 },
    { 3, 1, 3 }, { 3, 2, 0 }, { 3, 2, 1 }, { 3, 2, 2 }, { 3, 2, 3 }, { 3, 3, 0 },
    { 3, 3, 1 }, { 3, 3, 2 }, { 3, 3, 3 }
    };
    vector<complex<double> > sf_frozen, sf_not_frozen;
    fcal_frozen->calculateStructureFactors(crystal_rot.atoms, hkl, sf_frozen);
    fcal_no_frozen->calculateStructureFactors(crystal_rot.atoms, hkl, sf_not_frozen);

    cout << "r-factor frozen vs no frozen " << agreement_factors::value(sf_frozen, sf_not_frozen) << endl;
    
    vector<TargetFunctionAtomicParamDerivatives> dt_dp, dt_dp2;
    vector<complex<double> > dt_df(hkl.size(),1.0), f1, f2;

    fcal_frozen->calculateStructureFactorsAndDerivatives(crystal_rot.atoms, hkl, f1, dt_dp, dt_df, vector<bool>(crystal.atoms.size(), true));
    crystal_rot.atoms[0].coordinates += Vector3d(0.000001, 0.0, 0.0);
    fcal_frozen->calculateStructureFactorsAndDerivatives(crystal_rot.atoms, hkl, f2, dt_dp2, dt_df, vector<bool>(crystal.atoms.size(), true));

    
}

void atomTypesDisorder()
{
    CrystalAtomTypeAssigner assigner;
    vector < vector <pair<int, string> > > fragmentAtoms(1);
    fragmentAtoms[0].push_back({ 0, "x,y,z" });
    fragmentAtoms[0].push_back({ 1, "x,y,z" });
    fragmentAtoms[0].push_back({ 1, "-X+1/2,-Y+1/2,Z" });

    vector< vector<int> > atomsToAssign{ {0, 1, 2} };
    vector< vector<int> > typeID(1);
    vector< vector<LocalCoordinateSystem<AtomInCrystalID> > > lcs;

    MATTS_BankReader bankReader;
    vector<AtomType> types;
    vector<AtomTypeHC_Parameters> hcParameters;
    BankSettings bankSettings;
    bankReader.read("MATTS2021databank.txt", types, hcParameters, bankSettings);
    assigner.setAtomTypes(types);

    Crystal crystal;
    structure_io::read_structure("ice.res", crystal);

    assigner.assign(
            crystal,
            fragmentAtoms,
            atomsToAssign,
            typeID,
            lcs);

    for (auto& ids : typeID[0])
        if (ids >= 0)
            cout << types[ids].id << endl;
        else
            cout << "unassigned" << endl;

}

void ucContentAtomOrder(const std::string& structureFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    UnitCellContent unitCellContent(crystal);

    for (int i = 0; i < crystal.atoms.size(); i++)
    {
        UnitCellContent::AtomID id;
        id.atomIndex = i;
        id.unitCellPosition.set(0, 0, 0);
        string label, symmOp;
        unitCellContent.interpreteAtomID(id, label, symmOp);
        cout << i << " " << label << " " << symmOp << endl;
    }
}

void hkl_at_resolution(
    const UnitCell& uc,
    double resolution,
    vector<Vector3i> &hkls)
{

}


//void compare_derivatives(
//    const string& structure_file,
//    const string& hkl_file)
//{
//    Crystal crystal;
//    structure_io::read_structure(structure_file, crystal);
//    vector<Vector3i> hkls;
//    vector<double> intensities, sigmas;
//    vector<int> batch;
//    hkl_io::readShelxHkl(hkl_file, hkls, intensities, sigmas, batch, false);
//
//    nlohmann::json settings = nlohmann::json::parse(R"(
//  {
//    "model": "taam",
//    "bank path":"MATTS2021databank.txt",
//    "algorithm": "macromol",
//    "table": "IT92"
//  }
//)");
//
//
//    auto sf_calculator = SfCalculator::create_shared_ptr(crystal, settings);
//    vector<complex<double> > f_1, f_2, dT_df;
//    vector<TargetFunctionAtomicParamDerivatives> dt_dp_1, dt_dp_2;
//    int nHkl = hkls.size();
//
//    dT_df.assign(nHkl, 1.0);
//    sf_calculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkls, f_1, dt_dp_1, dT_df);
//
//    settings["table"] = "Waasmeier-Kirfel";
//
//    auto sf_calculator2 = SfCalculator::create_shared_ptr(crystal, settings);
//    sf_calculator2->calculateStructureFactorsAndDerivatives(crystal.atoms, hkls, f_2, dt_dp_2, dT_df);
//    bool size_match;
//    double agreement_factors_occ, agreement_factors_u, agreement_factors_xyz, aux;
//    agreement_factors::for_derivatives(dt_dp_1, dt_dp_2, size_match, agreement_factors_xyz, agreement_factors_u, agreement_factors_occ, aux);
//    cout << "agreement_factors_xyz " << agreement_factors_xyz << "\n"
//        << "agreement_factors_u " << agreement_factors_u << "\n"
//        << "agreement_factors_occ " << agreement_factors_occ << "\n";
//
//}

double target(
    const vector<double>& I_obs,
    const vector<double>& I_calc,
    const vector<complex<double> >& F_calc)
{
    double sum = 0;
    for (auto const& f : F_calc)
        sum += f.real() * f.real();
    return sum;
    //double numerator = 0.0;
    //double denominator = 0.0;
    //for (double i_obs : I_obs)
    //    denominator += i_obs * i_obs;

    //for (int k = 0; k < I_obs.size(); k++)
    //{
    //    double diff = I_obs[k] - I_calc[k];
    //    numerator += diff * diff;
    //}

    ////return sqrt(numerator / denominator);
    //return numerator;
}

void dTarget_dF(
    const vector<double>& I_obs,
    const vector<complex<double> >& F_calc,
    vector<complex<double> >& dt_df)
{
    int nHkl = I_obs.size();
    dt_df.assign(nHkl, 0.0);
    for (int i = 0; i < nHkl; i++)
        dt_df[i] = 2.0 * F_calc[i].real();

    /*
    int nHkl = I_obs.size();
    dt_df.assign(nHkl, 0.0);
    for (int i = 0; i < nHkl; i++)
    {
        double I_calc = norm(F_calc[i]);
        if (I_calc < 1e-10)
        {
            dt_df[i] = 0.0;
            continue;
        }

        double diff = I_obs[i] - I_calc;

        //dt_df[i] = -2.0 * diff * F_calc[i] / I_calc;
        dt_df[i] = -4.0 * diff * F_calc[i];
    }
    */
}


void make_f_model(
    const Crystal& crystal,
    const vector<Vector3i>& hkls,
    nlohmann::json& settings,
    vector<complex<double> >& f_model)
{
    Crystal c = crystal;
    for (int i = 0; i < c.atoms.size(); i++)
        if (c.atoms[i].adp.size() == 6)
        {
            double u_iso = crystal_structure_utilities::u_eq(c.unitCell, c.atoms[i].adp);
            c.atoms[i].adp.assign(1, u_iso);
        }

    auto sf_calculator = SfCalculator::create_shared_ptr(crystal, settings);
    vector<bool> includeAtom(c.atoms.size(), true);
    sf_calculator->calculateStructureFactors(crystal.atoms, hkls, f_model);
}



void test_derivatives(
    const string &structure_file, 
    const string& hkl_file)
{
    double step = 1e-5;

    Crystal crystal;
    structure_io::read_structure(structure_file, crystal);
    vector<Vector3i> hkls;
    vector<double> intensities, sigmas;
    vector<int> batch;
    hkl_io::readShelxHkl(hkl_file, hkls, intensities, sigmas, batch, false);

    nlohmann::json settings = nlohmann::json::parse(R"(
  {
    "model": "taam",
    "bank path":"MATTS2021databank.txt",
    "#algorithm": "macromol",
    "frozen lcs": true
  }
)");




    auto sf_calculator = SfCalculator::create_shared_ptr(crystal, settings);
    //sf_calculator->calculateStructureFactorsAndDerivatives()

    
    int nAtoms = crystal.atoms.size();
    vector<TargetFunctionAtomicParamDerivatives> numerical_derivatives(nAtoms), analytical_derivatives, analytical_derivatives_2(nAtoms);
    
    vector<complex<double> > f_calc, f_model;
    int hklIdx, nHkl = hkls.size();
    vector<double> I_obs, I_calc(hkls.size());
    make_f_model(crystal, hkls, settings, f_model);
    for (auto& f : f_model)
        I_obs.push_back(norm(f));
    sf_calculator->calculateStructureFactors(crystal.atoms, hkls, f_calc);

    for (int coordIdx = 0; coordIdx < 3; coordIdx++)
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            auto atoms = crystal.atoms;
            //cart[coordIdx] += step;
            atoms[atomIdx].coordinates[coordIdx] += step;
            sf_calculator->calculateStructureFactors(atoms, hkls, f_calc);
            for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
                I_calc[hklIdx] = norm(f_calc[hklIdx]);
            double target_plus = target(I_obs, I_calc, f_calc);

            atoms[atomIdx].coordinates[coordIdx] -= 2*step;
            sf_calculator->calculateStructureFactors(atoms, hkls, f_calc);
            for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
                I_calc[hklIdx] = norm(f_calc[hklIdx]);
            double target_minus = target(I_obs, I_calc, f_calc);

            numerical_derivatives[atomIdx].atomic_position_derivatives[coordIdx] = (target_plus - target_minus) / (2 * step);
        }

        //for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        //{
        //    auto atoms = crystal.atoms;
        //    Vector3d cart, frac;
        //    crystal.unitCell.fractionalToCartesian(atoms[atomIdx].coordinates, cart);
        //    cart[coordIdx] += step;
        //    crystal.unitCell.cartesianToFractional(cart, atoms[atomIdx].coordinates);
        //    sf_calculator->calculateStructureFactors(atoms, hkls, f_calc);
        //    for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
        //        I_calc[hklIdx] = norm(f_calc[hklIdx]);
        //    double target_plus = target(I_obs, I_calc);

        //    cart[coordIdx] -= 2*step;
        //    crystal.unitCell.cartesianToFractional(cart, atoms[atomIdx].coordinates);
        //    sf_calculator->calculateStructureFactors(atoms, hkls, f_calc);
        //    for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
        //        I_calc[hklIdx] = norm(f_calc[hklIdx]);
        //    double target_minus = target(I_obs, I_calc);

        //    numerical_derivatives[atomIdx].atomic_position_derivatives[coordIdx] = (target_plus - target_minus) / (2 * step);
        //}

    for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        auto atoms = crystal.atoms;
        atoms[atomIdx].occupancy += step;
        sf_calculator->calculateStructureFactors(atoms, hkls, f_calc);
        for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
            I_calc[hklIdx] = norm(f_calc[hklIdx]);
        double target_plus = target(I_obs, I_calc, f_calc);
        atoms[atomIdx].occupancy -= 2 * step;
        sf_calculator->calculateStructureFactors(atoms, hkls, f_calc);
        for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
            I_calc[hklIdx] = norm(f_calc[hklIdx]);
        double target_minus = target(I_obs, I_calc, f_calc);
        numerical_derivatives[atomIdx].occupancy_derivatives = (target_plus - target_minus) / (2 * step);

        for (int i = 0; i < atoms[atomIdx].adp.size(); i++)
            numerical_derivatives[atomIdx].adp_derivatives.push_back(0.0);

        //for (int i = 0; i < atoms[atomIdx].adp.size(); i++)
        //{
        //    atoms[atomIdx].adp[i] += stepAdp;
        //    sfCalculator->update(atoms);
        //    sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_plus, derivatives_plus, countAtom);
        //    atoms[atomIdx].adp[i] -= 2 * stepAdp;
        //    sfCalculator->update(atoms);
        //    sfCalculator->calculateStructureFactorsAndDerivatives(hkl, sf_minus, derivatives_minus, countAtom);
        //    derivatives.adpDerivatives[atomIdx][i] = (sf_plus - sf_minus) / (2 * stepAdp);
        //    atoms[atomIdx].adp[i] -= stepAdp;
        //}

    }
    vector<complex<double> > dt_df;
    dTarget_dF(I_obs, f_calc, dt_df);
    sf_calculator->calculateStructureFactorsAndDerivatives(crystal.atoms, hkls, f_calc, analytical_derivatives, dt_df);

    /*analytical derivatives 2*/
    vector<bool> count_atom(nAtoms, true);
    for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
    {
        complex<double> sf;
        SfDerivativesAtHkl df;
        sf_calculator->calculateStructureFactorsAndDerivatives(hkls[hklIdx], sf, df, count_atom);
        //analytical_derivatives_2
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            for (int i = 0; i < 3; i++)
                analytical_derivatives_2[atomIdx].atomic_position_derivatives[i] += dt_df[hklIdx].real() * df.atomicPostionDerivatives[atomIdx][i].real() +
                dt_df[hklIdx].imag() * df.atomicPostionDerivatives[atomIdx][i].imag();
        }
        
    }

    for (int atomIdx = 0; atomIdx < crystal.atoms.size(); atomIdx++)
    {
        cout << crystal.atoms[atomIdx].label << "\n";
        cout << "dT/dxyz    numerical    analytical    analytical2 \n";
        string xyz_str = "xyz";
        for (int i = 0; i < 3; i++)
        {
            cout << "  " << xyz_str[i] << "  " << numerical_derivatives[atomIdx].atomic_position_derivatives[i]
                << "  " << analytical_derivatives[atomIdx].atomic_position_derivatives[i]  
                << "  " << analytical_derivatives_2[atomIdx].atomic_position_derivatives[i] << "\n";
        }
        cout<< "  occ " << "  " << numerical_derivatives[atomIdx].occupancy_derivatives
            << "  " << analytical_derivatives[atomIdx].occupancy_derivatives << "\n";
    }
    // derivatives dF/dp


}

void pydiscamb_timing_averages(
    int n_pdb,
    map<string, vector<double> >& data)
{
    for (auto& entry : data)
    {
        cout << entry.first << "\n";
        int n_measurements = entry.second.size();
        int n_repetitions = n_measurements / n_pdb;
        for (int pdbIdx = 0; pdbIdx < n_pdb; pdbIdx++)
        {
            double average_time = 0.0;
            for (int i = 0; i < n_repetitions; i++)
                average_time += entry.second[pdbIdx * n_repetitions + i];
            cout << pdbIdx + 1 << "   " << average_time / n_repetitions << "\n";
        }
    }

}

void pydiscamb_timing()
{
    ifstream in("pdb.csv");

    string line;
    map<string, vector<double> > grads, fcalc;
    while (getline(in, line))
    {
        vector<string> words;
        string_utilities::split(line, words, ',');
        if (words.size() == 7)
        {
            if (words[3] == "grads")
                grads[words[2]].push_back(stod(words[6]));
            if (words[3] == "f_calc")
                fcalc[words[2]].push_back(stod(words[6]));
        }
    }
    int n_pdb = 4;
    cout<< "fcalc\n";
    pydiscamb_timing_averages(n_pdb, fcalc);
    cout << "grad\n";
    pydiscamb_timing_averages(n_pdb, grads);

}

void u_iso_along_line()
{
    double u_iso = 0.02;

    Crystal crystal;

    crystal.unitCell.set(3, 4, 6, 90, 90, 90);
    vector<SpaceGroupOperation> sg_ops;
    sg_ops.push_back(SpaceGroupOperation(string("X,Y,Z")));
    crystal.spaceGroup.set(sg_ops);

    AtomInCrystal atom;
    atom.adp.push_back(u_iso);
    atom.coordinates.set(0, 0, 0);
    atom.label = "C";
    atom.multiplicity = 1.0;
    atom.occupancy = 1.0;
    atom.type = "C";
    crystal.atoms.push_back(atom);

    Vector3i h0(-2, 3, -5);
    Vector3i step(0, 0, 1);

    vector<Vector3i> hkl;
    for (int i = 0; i < 10; i++)
        hkl.push_back(h0 + i * step);
    
    auto iam = SfCalculator::create_shared_ptr(crystal, { { "model", "IAM" } });

    vector<complex<double> > f_u, f_no_u;
    iam->calculateStructureFactors(crystal.atoms, hkl, f_u);
    crystal.atoms[0].adp[0] = 0.0;
    iam->calculateStructureFactors(crystal.atoms, hkl, f_no_u); 

    for (int i = 0; i < 10; i++)
        cout << hkl[i] << " " << f_u[i].real() / f_no_u[i].real() << "\n";

    ReciprocalLatticeUnitCell rUnitCell(crystal.unitCell);
    Vector3d step_cart;
    rUnitCell.fractionalToCartesian(step, step_cart);
    double t_n, c_n, c;
    c = exp(-2.0 * step_cart * step_cart * 2 * M_PI * M_PI * u_iso);

    for (int i = 0; i < 10; i++)
    {
        
        Vector3d h_cart;
        rUnitCell.fractionalToCartesian(hkl[i], h_cart);
        double t_calc = exp(-2 * M_PI * M_PI * u_iso * h_cart * h_cart);
        cout << hkl[i] << " " <<  t_calc << "\n";
        if (i == 0)
        {
            t_n = t_calc;
            c_n = exp(-(2.0 * step_cart * h_cart + step_cart * step_cart) * 2.0 * M_PI * M_PI * u_iso);
        }
        else
        {
            t_n *= c_n;
            c_n *= c;
        }
        cout << hkl[i] << " " << t_n << "\n";
    }
}

void u_aniso_along_line()
{
    vector<double> u_aniso = { 0.01744, 0.01549, 0.01296, -0.00272, -0.00479, 0.00333};
    Matrix3d u_matrix( 0.01744, -0.00272, -0.00479,
                      -0.00272, 0.015490, 0.00333,
                      -0.00479, 0.003330, 0.01296);
    Matrix3d u_matrix_2pi2 = u_matrix * 2.0 * M_PI * M_PI;
    Crystal crystal;

    crystal.unitCell.set(3, 4, 6, 90, 90, 90);
    vector<SpaceGroupOperation> sg_ops;
    sg_ops.push_back(SpaceGroupOperation(string("X,Y,Z")));
    crystal.spaceGroup.set(sg_ops);

    AtomInCrystal atom;
    atom.adp = u_aniso;
    atom.coordinates.set(0, 0, 0);
    atom.label = "C";
    atom.multiplicity = 1.0;
    atom.occupancy = 1.0;
    atom.type = "C";
    crystal.atoms.push_back(atom);

    Vector3i h0(-2, 3, -5);
    Vector3i step(0, 0, 1);

    vector<Vector3i> hkl;
    for (int i = 0; i < 10; i++)
        hkl.push_back(h0 + i * step);

    auto iam = SfCalculator::create_shared_ptr(crystal, { { "model", "IAM" } });

    vector<complex<double> > f_u, f_no_u;
    iam->calculateStructureFactors(crystal.atoms, hkl, f_u);
    crystal.atoms[0].adp.resize(1); 
    crystal.atoms[0].adp[0] = 0.0;
    iam->calculateStructureFactors(crystal.atoms, hkl, f_no_u);

    for (int i = 0; i < 10; i++)
        cout << hkl[i] << " " << f_u[i].real() / f_no_u[i].real() << "\n";

    ReciprocalLatticeUnitCell rUnitCell(crystal.unitCell);
    Vector3d step_cart;
    rUnitCell.fractionalToCartesian(step, step_cart);
    double t_n, c_n, c;
    c = exp(-4.0 * M_PI * M_PI * step_cart * u_matrix * step_cart);

    for (int i = 0; i < 10; i++)
    {

        Vector3d h_cart;
        rUnitCell.fractionalToCartesian(hkl[i], h_cart);
        double t_calc = exp(- h_cart * u_matrix_2pi2 * h_cart);
        cout << hkl[i] << " " << t_calc << "\n";
        if (i == 0)
        {
            t_n = t_calc;
            c_n = exp(-(2.0 * h_cart + step_cart) * u_matrix_2pi2 * step_cart);
        }
        else
        {
            t_n *= c_n;
            c_n *= c;
        }
        cout << hkl[i] << " " << t_n << "\n";
    }
}

struct AtomInfo
{
    char altloc = ' ';
    int residue_index = -1;
    vector<int> bonded_atoms;
    vector<char> altlocs;
    vector<int> plane;
    vector<int> syms;
};

void atom_typing_next_gen()
{
    Crystal crystal;
    structure_io::read_structure("model.res", crystal);
    ifstream in("out.log");
    string line;
    
    //for(int i=65;i<=90;i++)
    nlohmann::json structal_information = nlohmann::json::array();
    std::vector<AtomInfo> atoms_info;

    while(getline(in, line))
    {
        vector<string> words, words2, vec_components_str;
        string_utilities::split(line, words, '"');
        if (words.size() == 3)
        {
            nlohmann::json atom_structal_information;
            AtomInfo atom_info;

            atom_info.altloc = words[1][16];
            atom_structal_information["altloc"] = string(1, atom_info.altloc);
            string_utilities::split(words[2], words2, ':');
            atom_info.residue_index = stoi(words[1].substr(22,4));
            atom_structal_information["r_idx"] = atom_info.residue_index;
            string residue_field = words[1].substr(17, 3);
            string atom_field = words[1].substr(12, 4);
            //atom_structal_information["r_name"] = string_utilities::trim(words2[1].substr(17, 3));
            atom_structal_information["r_name"] = string_utilities::trim(residue_field);
            //atom_structal_information["at_name"] = string_utilities::trim(words2[1].substr(12, 4));
            atom_structal_information["at_name"] = string_utilities::trim(atom_field);
            //atom_info.altloc = words[1][16];
            //bonds: [22] altlocs: ['B'] plane: None syms: None
            //bonds: [34] altlocs: [''] plane: [33, 35, 34, 49] syms: None
            // 0           1            2          3         4
            //bonds : [22] altlocs: ['B'] plane: None syms: None
            if (words2.size() == 5)
            {
                string s;
                int start;
                int end;
                //bonds: [34] altlocs: [''] plane: [33, 35, 34, 49] syms: None
                if (words2[1].find("None") == string::npos)
                {
                    start = words2[1].find('[') + 1;
                    end = words2[1].find(']');
                    s = words2[1].substr(start, end - start);
                    string_utilities::split(s, vec_components_str, ',');
                    for(auto &component: vec_components_str)
                        atom_info.bonded_atoms.push_back(stoi(component));
                    atom_structal_information["bonds"] = atom_info.bonded_atoms;
                }
                if (words2[3].find("None") == string::npos)
                {
                    start = words2[3].find('[') + 1;
                    end = words2[3].find(']');
                    s = words2[3].substr(start, end - start);
                    string_utilities::split(s, vec_components_str, ',');
                    for (auto& component : vec_components_str)
                        atom_info.plane.push_back(stoi(component));
                    atom_structal_information["plane"] = atom_info.plane;
                }
                structal_information.push_back(atom_structal_information);
            }
        }
    }
    in.close();
    nlohmann::json data;
    data["atom data"] = structal_information;
    std::ofstream o("structal_information.json");
    //o << std::setw(4) << data << std::endl;

    nlohmann::json taam_conf = nlohmann::json::parse(R"(
  {
    "model": "taam",
    "bank path":"MATTS2021databank.txt",
    "algorithm": "macromol",
    "frozen lcs": true
  }
)");
    taam_conf["macromolecular structural information"]["atom data"] = structal_information;
    //cout << "*************\n";
    //cout << std::setw(4) << taam_conf << std::endl;
    o << std::setw(4) << taam_conf << std::endl;
}

void test_connectivity_algorithm()
{
    Crystal crystal;
    test_crystal_structures::get_test_crystal_structure("urea", crystal);
    UnitCellContent unitCellContent(crystal);
    std::vector<std::vector<UnitCellContent::AtomID> > uc_connectivity;
    
    structural_properties::calcUnitCellConnectivity(unitCellContent, uc_connectivity, 0.4);
    std::vector<std::vector<AtomInCrystalID> > asymmetric_unit_connectivity;
    std::vector<UnitCellContent::AtomID> graph_calculated_bonds, graph_predefined_bonds;
    vector<int> shellSizes_calculated_bonds, shellSizes_predefined_bonds;
    vector<vector<pair<int, string> > > asymm_unit_connectivity_pairs;
    vector<UnitCellContent::AtomID> startingSet;
    structural_properties::asymmetricUnitConnectivity(crystal, asymm_unit_connectivity_pairs, 0.4);
    
    int nAtomsAsymmUnit = crystal.atoms.size();
    asymmetric_unit_connectivity.resize(nAtomsAsymmUnit);
    for(int atomIdx=0; atomIdx<nAtomsAsymmUnit; atomIdx++)
    {
        UnitCellContent::AtomID id;
        unitCellContent.findAtom(crystal.atoms[atomIdx].label, string("X,Y,Z"), id);
        
        startingSet.push_back(id);
        for(auto &p: asymm_unit_connectivity_pairs[atomIdx])
        {
            UnitCellContent::AtomID bonded_atom;
            unitCellContent.findAtom(crystal.atoms[p.first].label, p.second, bonded_atom);
            AtomInCrystalID id;
            string label, symmOp;
            unitCellContent.interpreteAtomID(bonded_atom, label, symmOp);
            id.set(label, crystal, SpaceGroupOperation(symmOp));
            asymmetric_unit_connectivity[atomIdx].push_back(id);
        }
    }

    structural_properties::graphToNthNeighbour(
        unitCellContent,
        startingSet,
        asymmetric_unit_connectivity,
        graph_predefined_bonds,
        8,
        shellSizes_predefined_bonds);

    structural_properties::graphToNthNeighbour(
        unitCellContent,
        startingSet,
        graph_calculated_bonds,
        8,
        0.4,
        shellSizes_calculated_bonds);
    cout << boolalpha << (shellSizes_calculated_bonds == shellSizes_predefined_bonds) << endl;
}

void json2mol(const std::string& file_name)
{
    std::ifstream inp_file(file_name);
    nlohmann::json data = nlohmann::json::parse(inp_file);
    inp_file.close();
    vector<int> z;
    if (data.contains("Z"))
        for (auto& element : data["Z"])
            z.push_back(element.get<int>());
    vector<Vector3d> positions;
    if (data.contains("positions"))
        for (auto& element : data["positions"])
        {
            vector<double> pos = element.get<vector<double> >();
            positions.push_back(Vector3d(pos[0], pos[1], pos[2]));
        }
    xyz_io::writeXyz("out.xyz", z, positions);
}

void test_taam_typing(const std::string& structure_file)
{
    Crystal crystal;
    structure_io::read_structure(structure_file, crystal);
    nlohmann::json taam_conf = nlohmann::json::parse(R"(
  {
    "model": "taam",
    "bank path":"MATTS2021databank.txt",
    "algorithm": "macromol",
    "frozen lcs": true
  }
)");
    vector<Vector3i> hkls{ {1,0,0},{2,3,4} };
    auto sf_calculator = SfCalculator::create_shared_ptr(crystal, taam_conf);
    vector < vector < complex<double> > > f_atom; 
    sf_calculator->calculateFormFactors(hkls, f_atom, vector<bool>(crystal.atoms.size(), true));
    cout << "Form factors per atom:\n";
    for (int atomIdx = 0; atomIdx < crystal.atoms.size(); atomIdx++)
    {
        cout << crystal.atoms[atomIdx].label << ":\n";
        for (int hklIdx = 0; hklIdx < hkls.size(); hklIdx++)
            cout << "  " << hkls[hklIdx] << "  " << f_atom[hklIdx][atomIdx] << "\n";
    }
}

void compare_adps(const vector<string> &structure_files)
{
    if (structure_files.size() < 2)
        return;
    vector<Crystal> crystals(structure_files.size()-1);
    Crystal refCrystal;
    structure_io::read_structure(structure_files[0], refCrystal);
    for (int i=1; i< structure_files.size(); i++)
        structure_io::read_structure(structure_files[i], crystals[i-1]);

    for(int atomIdx=0; atomIdx<refCrystal.atoms.size(); atomIdx++)
    {
        cout << refCrystal.atoms[atomIdx].label << "\n";
        for(int fileIdx=1; fileIdx< structure_files.size(); fileIdx++)
        {
            cout << "  " << structure_files[fileIdx] << "  ";
            const auto& adp = crystals[fileIdx-1].atoms[atomIdx].adp;
            double s12 = crystal_structure_utilities::s12AdpSimilarityIndex(refCrystal.unitCell, refCrystal.atoms[atomIdx].adp, adp);
            cout << s12 << " ";
            cout << "\n";
        }
    }
}

void clean_matts(const string inputFile, const string outputFile)
{

    ifstream in(inputFile);
    ofstream out(outputFile);
    string line;
    while(getline(in, line))
    {
        if(line.find('#') != string::npos)
            continue;
        out << line << "\n";
    }
    in.close();
    out.close();
}

void test_connectivity2(const string& xyzFile)
{
    MoleculeData data;
    xyz_io::readXyz(xyzFile, data);
    vector<vector<int> > connectivity;
    structural_properties::calculateConnectivity(data.atomPositions, data.atomicNumbers, connectivity);
    int nBonds = 0;
    for (auto& atomConnectivity : connectivity)
        nBonds += atomConnectivity.size();
    cout << "n bonds = " << nBonds << endl;
    ad_hoc_connectivity_rules::apply_all(data.atomPositions, data.atomicNumbers, connectivity);
    nBonds = 0;
    for (auto& atomConnectivity : connectivity)
        nBonds += atomConnectivity.size();
    cout << "n bonds = " << nBonds << endl;

}

struct ElementEcpData {
    int n_cor = 0;
    int z = 0;
    vector<double> exponents;
    vector<double> coefficients;
};



void process_ecp_code(const string& inputFile)
{
    ifstream in(inputFile);
    string line;
    int nCore = 0;
    vector<string> words;
    ElementEcpData entry;
    vector<ElementEcpData> entries;
    /*
subroutine EEFLIB02(iz,nfun,alf,coe)
 implicit real(kinE=8) (a-h,o-z)
 real(kinE=8) :: alf(*),coe(*)

 select case(iz)
   case(003)
     nfun = 20
     alf(1:nfun)=(  0.15030386867905E+05,  0.55208032572654E+04,  0.20278432533574E+04,  0.12289959111257E+04,
                     0.74484600674283E+03,  0.45142182226838E+03,  0.27358898319296E+03,  0.16581150496543E+03,
                     0.10049182119117E+03,  0.60904134055255E+02,  0.36911596397124E+02,  0.22370664483105E+02,
                     0.13557978474609E+02,  0.82169566512784E+01,  0.49799737280475E+01,  0.30181658957864E+01,
                     0.18291914519917E+01,  0.11086008799950E+01,  0.67187932120909E+00,  0.40719958861157E+00)
     coe(1:nfun)=(  0.59098168437034E+02, -0.73559507226801E+02,  0.79880364742890E+02, -0.78659031922391E+02,
                     0.46940288448568E+02, -0.20834511795143E+02,  0.93109831462316E+01, -0.23476233216170E+01,
                     0.22109814814812E+01,  0.88454215969932E+00,  0.16139947743152E+01,  0.15501538094844E+01,
                     0.15559434791409E+01,  0.12773082293172E+01,  0.88908165615561E+00,  0.43764199560012E+00,
                     0.14967506851648E+00,  0.24536243895726E-01,  0.15356758650373E-02,  0.26249381263888E-04)
   case(004)

    */
    bool read_exp = false;
    bool read_coeff = false;
    while (getline(in, line))
    {
        cout << line << endl;
        string_utilities::split(line, words);
        if (words.empty())
            continue;
        if (words[0] == "subroutine")
        {
            //EEFLIB02(iz,nfun,alf,coe)
            string n_str = words[1].substr(6, 2);
            if (n_str[0] == '0')
                n_str = n_str.substr(1);
            nCore = stoi(n_str);
            continue;
        }
        if (words[0].substr(0, 4) == "case")
        {
            if (!entry.coefficients.empty())
                entries.push_back(entry);
            entry = ElementEcpData();
            entry.n_cor = nCore;
            //case(003)
            string s = words[0].substr(5, 3);
            string z_str;
            for(char c: s)
                if ( (c == '0' && z_str.empty()) || c != '0')
                    z_str += c;
            entry.z = stoi(z_str);
            
        }
        //alf(1:nfun)=(  0.15030386867905E+05,  0.55208032572654E+04,  0.20278432533574E+04,  0.12289959111257E+04,
        if (words[0].substr(0, 3) == "alf")
        {
            read_exp = true;
            read_coeff = false;
            vector<string> w(words.begin() + 1, words.end());
            words = w;
        }
        if (words[0].substr(0, 3) == "coe")
        {
            read_exp = false;
            read_coeff = true;
            vector<string> w(words.begin() + 1, words.end());
            words = w;
        }

        if (words[0][0] == '0' || words[0][0] == '-')
        {
            vector<double> v;
            for (string word : words)
            {
                word.pop_back();
                v.push_back(stod(word));
            }
            if (read_exp)
                entry.exponents.insert(entry.exponents.end(), v.begin(), v.end());
            else
            {
                if (read_coeff)
                    entry.coefficients.insert(entry.coefficients.end(), v.begin(), v.end());
                else
                    on_error::throwException("bug", __FILE__, __LINE__);
            }
        }

    }
    entries.push_back(entry);
    in.close();
    set<int> n_core;
    for (auto& entry : entries)
        n_core.insert(entry.n_cor);
    ofstream out("out_ecp_code.txt");
    for (int n : n_core)
    {
        out << "const std::map<int, std::vector<double> > exponents_" << n << "{";
        bool firstEntry = true;
        for (auto& entry : entries)
            if (entry.n_cor == n)
            {
                if (firstEntry)
                    firstEntry = false;
                else
                    out << ",";

                out << "\n    { " << entry.z << ", {";
                for (int i = 0; i < entry.exponents.size(); i++)
                {
                    if (i != 0)
                        out << ", ";
                    if (i != 0 && i + 1 != entry.exponents.size() && i % 5 == 0)
                        out << "\n     ";
                    out<< setprecision(14) << entry.exponents[i];
                }
                out << "}}";
            }
        out << "\n    };\n";

        firstEntry = true;
        out << "const std::map<int, std::vector<double> > coefficients_" << n << "{";

        for (auto& entry : entries)
            if (entry.n_cor == n)
            {
                if (firstEntry)
                    firstEntry = false;
                else
                    out << ",";

                out << "\n    { " << entry.z << ", {";
                for (int i = 0; i < entry.coefficients.size(); i++)
                {
                    if (i != 0)
                        out << ", ";
                    if (i != 0 && i + 1 != entry.coefficients.size() && i % 5 == 0)
                        out << "\n     ";
                    out << setprecision(14) << entry.coefficients[i];
                }
                out << "}}";
            }
        out << "\n    };\n";
    }

    //out << "        void ecp_electron_density(\n"
    //       "            int atomic_number,\n"
    //       "            int n_core_electrons, \n"
    //       "            std::vector<double>& exponents, \n"
    //       "            std::vector<double>& coefficients)\n"
    //       "        {\n";
    //cout << "switch(n_core_electrons){\n";
    //for (int n : n_core)
    //{
    //    out<< ""
    //}
    //out<< "         }\n";
        

    //out<< "std::set<int, std::vector<double> exponents_"
    out.close();
}

void extended_res_with_pdb(
    const string& res,
    const string& pdb)
{
    ifstream in(pdb);
    string line;
    vector<string> words, residue, label;
    vector<char> altloc;
    vector<int> resSeq;// residue sequence number
    while (getline(in, line))
    {
        string_utilities::split(line, words);
        if (words.size() > 1)
            if (words[0] == "ATOM" || words[0] == "HETATM")
            {
                altloc.push_back(line[16]);
                residue.push_back(line.substr(17, 3));
                label.push_back(line.substr(12, 4));
                resSeq.push_back(stoi(line.substr(22, 4)));
            }
    }
    in.close();
    Crystal crystal;
    structure_io::read_structure(res, crystal);

    for (int i = 0; i < crystal.atoms.size(); i++)
    {
        crystal.atoms[i].label = crystal.atoms[i].type + to_string(i + 1);
        if (altloc[i] != ' ')
            crystal.atoms[i].label += altloc[i];
    }

    shelx_io::save("out.res", crystal, true, 12);
}

void prepare_taam_disorder_test(
    const string &res,
    const string &pdb)
{
    ifstream in(pdb);
    string line;
    vector<string> words, residue, label;
    vector<char> altloc;
    vector<int> resSeq;// residue sequence number
    while (getline(in, line))
    {
        string_utilities::split(line, words);
        if(words.size()>1)
            if (words[0] == "ATOM" || words[0] == "HETATM")
            {
                altloc.push_back(line[16]);
                residue.push_back(line.substr(17, 3));
                label.push_back(line.substr(12, 4));
                resSeq.push_back(stoi(line.substr(22, 4)));
            }
    }
    in.close();
    Crystal crystal;
    structure_io::read_structure(res, crystal);

    for (int i = 0; i < crystal.atoms.size(); i++)
    {
        crystal.atoms[i].label = crystal.atoms[i].type + to_string(i + 1);
        if (altloc[i] != ' ')
            crystal.atoms[i].label += altloc[i];
    }

    shelx_io::save("out.res", crystal, true, 12);

    // residueAtoms[i] - atoms of the residue(s) with resSeq=i
    vector<vector<int> > residueAtoms;
    for (int i = 0; i < resSeq.size(); i++)
    {
        if (resSeq[i] > residueAtoms.size())
            residueAtoms.resize(resSeq[i]);
        residueAtoms[resSeq[i] - 1].push_back(i);
    }


}


void dTarget_dF(
const string &structureFile,
const string &hklFile)
{
    Crystal crystal, distorted_crystal;
    structure_io::read_structure(structureFile, crystal);
    crystal_structure_utilities::StructureDistortionParameters structureDistortionParameters;
    structureDistortionParameters.distort_adps = true;
    structureDistortionParameters.distort_occupancies = true;
    structureDistortionParameters.distort_positions = true;
    crystal_structure_utilities::distort_structure(crystal, distorted_crystal, structureDistortionParameters);

    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile, hkl);


    SfCalculator* sf_calc = SfCalculator::create(crystal, string("aspher.json"));
    SfCalculator* sf_calc_dist = SfCalculator::create(distorted_crystal, string("aspher.json"));
    vector<complex<double> > sf, sf_dist;
    sf_calc->calculateStructureFactors(crystal.atoms, hkl, sf);
    sf_calc_dist->calculateStructureFactors(crystal.atoms, hkl, sf_dist);
    double i_obs, i_calc, sigma2;
    ofstream out("dt_df");
    for (int i = 0; i < hkl.size(); i++)
    {
        i_obs = norm(sf[i]);
        i_calc = norm(sf_dist[i]);
        sigma2 = i_obs + 0.1;
        complex<double> dt_df = -4 * (i_obs - i_calc) * sf_dist[i] / sigma2;
        out << dt_df.real() << " " << dt_df.imag() << "\n";
    }
    delete sf_calc;
    delete sf_calc_dist;
    out.close();


}

void dTarget_dF_test(
    const string& structureFile,
    const string& hklFile)
{
    Crystal crystal, distorted_crystal;
    structure_io::read_structure(structureFile, crystal);
    crystal_structure_utilities::StructureDistortionParameters structureDistortionParameters;
    structureDistortionParameters.distort_adps = true;
    structureDistortionParameters.distort_occupancies = true;
    structureDistortionParameters.distort_positions = true;
    crystal_structure_utilities::distort_structure(crystal, distorted_crystal, structureDistortionParameters);

    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile, hkl);


    SfCalculator* sf_calc = SfCalculator::create(crystal, string("aspher.json"));
    SfCalculator* sf_calc_dist = SfCalculator::create(distorted_crystal, string("aspher.json"));
    vector<complex<double> > sf, sf_dist;
    sf_calc->calculateStructureFactors(crystal.atoms, hkl, sf);
    sf_calc_dist->calculateStructureFactors(crystal.atoms, hkl, sf_dist);
    double i_obs, i_calc;
    ofstream out("dt_df");
    //vector<double> weight = 
    for (int i = 0; i < hkl.size(); i++)
    {
        // d_re

        double target = 0;
        for (int j = 0; j < hkl.size(); j++)

        i_obs = norm(sf[i]);
        i_calc = norm(sf_dist[i]);
        
        double sigma2 = i_obs + 0.1;
        complex<double> dt_df = -4 * (i_obs - i_calc) * sf_dist[i] / sigma2;
        out << dt_df.real() << " " << dt_df.imag() << "\n";
    }
    delete sf_calc;
    delete sf_calc_dist;
    out.close();


}

void calc_sf_and_grad(
    const string& structureFile,
    const string& hklFile)
{
    Crystal crystal, distorted_crystal;
    structure_io::read_structure(structureFile, crystal);

    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile, hkl);


    SfCalculator* sf_calc = SfCalculator::create(crystal, string("aspher.json"));
    SfCalculator* sf_calc_dist = SfCalculator::create(distorted_crystal, string("aspher.json"));
    vector<complex<double> > sf, sf_dist;
    sf_calc->calculateStructureFactors(crystal.atoms, hkl, sf);
    sf_calc_dist->calculateStructureFactors(crystal.atoms, hkl, sf_dist);
    double i_obs, i_calc, sigma2;
    ofstream out("dt_df");
    for (int i = 0; i < hkl.size(); i++)
    {
        i_obs = norm(sf[i]);
        i_calc = norm(sf_dist[i]);
        sigma2 = i_obs + 0.1;
        complex<double> dt_df = -4 * (i_obs - i_calc) * sf_dist[i] / sigma2;
        out << dt_df.real() << " " << dt_df.imag() << "\n";
    }
    delete sf_calc;
    delete sf_calc_dist;
    out.close();
}

void compare_with_pydiscamb(
    const string &structureFile,
    const string& pydiscambResultsFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);

    vector<Vector3i> hkls;
    vector<complex<double> > pydiscambSf;

    ifstream in(pydiscambResultsFile);
    string line;
    vector<string> words;

    while (getline(in, line))
    {
        string_utilities::split(line, words);
        if (words.size() == 5)
        {
            Vector3i hkl(stoi(words[0]), stoi(words[1]), stoi(words[2]));
            complex<double> f(stod(words[3]), stod(words[4]));
            hkls.push_back(hkl);
            pydiscambSf.push_back(f);
        }
    }

    SfCalculator* sf_calc = SfCalculator::create(crystal, string("aspher.json"));
    vector<complex<double> > sf, sf_dist;
    sf_calc->calculateStructureFactors(crystal.atoms, hkls, sf);

    cout<< agreement_factors::value(sf, pydiscambSf);

    //sf_calc_dist->calculateStructureFactors(crystal.atoms, hkl, sf_dist);
    //double i_obs, i_calc, sigma2;
    //ofstream out("dt_df");
    //for (int i = 0; i < hkl.size(); i++)
    //{
    //    i_obs = norm(sf[i]);
    //    i_calc = norm(sf_dist[i]);
    //    sigma2 = i_obs + 0.1;
    //    complex<double> dt_df = -4 * (i_obs - i_calc) * sf_dist[i] / sigma2;
    //    out << dt_df.real() << " " << dt_df.imag() << "\n";
    //}
    //delete sf_calc;
    //delete sf_calc_dist;
    //out.close();


}

void ordered_connected_to_disordered(
    const string& structureFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<vector<pair<int, string> > > connectivity;
    structural_properties::asymmetricUnitConnectivity(crystal, connectivity, 0.4);

    for (int i = 0; i < crystal.atoms.size(); i++)
        if (crystal.atoms[i].occupancy == 1.0)
        {
            for(auto &neighbour: connectivity[i])
                if (crystal.atoms[neighbour.first].occupancy != 1.0)
                {
                    cout << crystal.atoms[i].label << "\n";
                    break;
                }
        }
}

void mix_tsc(
const string &config)
{
    Crystal crystal;
    
    // read config
    ifstream in(config);
    string line, structureFile;
    vector<string> words;
    in >> structureFile;
    structure_io::read_structure(structureFile, crystal);
    getline(in, line);

    map<string, int> atomLabelToIndexInCrystal;

    vector<string> crystalAtomLabels;
    int idx = 0;
    for (auto& atom : crystal.atoms)
    {
        crystalAtomLabels.push_back(atom.label);
        atomLabelToIndexInCrystal[atom.label] = idx;
        idx++;
    }

    vector<string> atomLabels, tsc_files;
    vector<vector<pair<string, double> > > tsc_weights;
    
    while (getline(in, line))
    {
        string_utilities::split(line, words);
        if (words.size() == 0)
            continue;
        if (words.size() == 1)
        {
            tsc_files.push_back(words[0]);
            tsc_weights.resize(tsc_weights.size() + 1);
        }
        if (words.size() == 2)
        {
            double wght;
            if(isdigit(words[1][0]))
                wght = stod(words[1]);
            else
                wght = crystal.atoms[atomLabelToIndexInCrystal[words[1]]].occupancy;
            tsc_weights.back().push_back({ words[0], wght });
        }
    }

    
    vector<Vector3i> hkls;
    vector< vector<complex<double> > > tsc_ff, total_ff;
    vector<double> weights_sum(crystal.atoms.size(), 0.0);
    for(int i=0; i<tsc_files.size();i++)
    {
        tsc_io::read_tsc(tsc_files[i], atomLabels, hkls, tsc_ff);

        if(i==0)
        {
            total_ff.resize(hkls.size());
            for (int j = 0; j < hkls.size(); j++)
                total_ff[j].resize(crystal.atoms.size(), complex<double>(0.0, 0.0));
        }

        double other_atom_weights = 0.0;
        map<string, double> atomWeightInTsc;
        for (auto& p : tsc_weights[i])
            if(p.first == "other")
                other_atom_weights = p.second;
        for(auto &label: atomLabels)
            atomWeightInTsc[label] = other_atom_weights;
        for (auto& p : tsc_weights[i])
            if (p.first != "other")
                atomWeightInTsc[p.first] = p.second;

        for(int idxInTsc=0; idxInTsc<atomLabels.size(); idxInTsc++)
        {
            int idxInCrystal = atomLabelToIndexInCrystal[atomLabels[idxInTsc]];
            double atom_weight = atomWeightInTsc[atomLabels[idxInTsc]];
            weights_sum[idxInCrystal] += atom_weight;
            for (int hklIdx = 0; hklIdx < hkls.size(); hklIdx++)
                total_ff[hklIdx][idxInCrystal] += tsc_ff[hklIdx][idxInTsc] * atom_weight;
        }
    }

    for(int idxInCrystal=0; idxInCrystal<crystal.atoms.size(); idxInCrystal++)
        for (int hklIdx = 0; hklIdx < hkls.size(); hklIdx++)
            if (weights_sum[idxInCrystal] > 0.0)
                total_ff[hklIdx][idxInCrystal] /= weights_sum[idxInCrystal];
    tsc_io::write_tsc("total_ff.tsc", crystalAtomLabels, hkls, total_ff);
}

void check_symmetry_operation(
    const Matrix3i &rotation)
{
    //Matrix3i identity(1, 0, 0, 0, 1, 0, 0, 0, 1);
    //if (rotation == identity)
    //{
    //    cout << "identity";
    //    return;
    //}
    //cout<< algebra3d::det3d(rotation);
    
}

struct SymmetryElement{
    string type; // identity, rotation, reflection, rotoinversion
    int rank;
    Vector3<CrystallographicRational> direction;
    Vector3<CrystallographicRational> translation;
    Vector3<CrystallographicRational> position;
};

void setSymmElement(
    const UnitCell& unitCell,
    const SpaceGroupOperation& symmOp)
{
    //symmOp.
    Matrix3d rotationCart;
    Vector3d translationCart;
    crystal_structure_utilities::symmetryOperationCartesian(symmOp, unitCell, rotationCart, translationCart);
    double d = 0;
    for (int p = 0; p < 3; p++)
        for (int q = 0; q < 3; q++)
            if (p != q)
                d += abs(rotationCart(p, q) - rotationCart(q, p));
    bool symmetric = (d < 0.001);


#ifdef HAS_EIGEN
    Eigen::Matrix3d m;
    for (int p = 0; p < 3; p++)
        for (int q = 0; q < 3; q++)
            m(p, q) = rotationCart(p, q);
    Eigen::EigenSolver<Eigen::Matrix3d> eigenSolver(m);
    Eigen::EigenSolver<Eigen::Matrix3d>::EigenvalueType ev;
    ev = eigenSolver.eigenvalues();
    vector<int> eigenvalue_1_eigvectors, eigenvalue_no_1_eigvectors;
    for (int p = 0; p < 3; p++)
    {
        cout << " " << ev(p).real();
        if (!symmetric)
            cout << "," << ev(p).imag();
        if(abs(ev(p) - 1.0)<0.001)
            eigenvalue_1_eigvectors.push_back(p);
        else
            eigenvalue_no_1_eigvectors.push_back(p);
    }
    cout << "\n";
    //cout << "\neigenvectors\n";
    auto evec = eigenSolver.eigenvectors();
    //for (int p = 0; p < 3; p++)
    //{
    //    for (int q = 0; q < 3; q++)
    //        cout << " " << evec(p, q);
    //    cout << "\n";
    //}

    Vector3d shift = translationCart;
    for (auto& p : eigenvalue_no_1_eigvectors)
    {
        Vector3d v;
        for (int q = 0; q < 3; q++)
            v(q) = evec(p, q).real();
        shift -= (shift * v) * v;
    }
    bool shiftIsZero = (fabs(shift.norm()) < 0.001);

    if (eigenvalue_1_eigvectors.size() == 3)
    {
        cout<< "identity\n";
    }
    else if (eigenvalue_1_eigvectors.size() == 2)
    {
        string plane_type = "mirror";
        if(!shiftIsZero)
            plane_type = "glide";
        cout << plane_type + " plane\n";

        Vector3d v1, v2;
        for (int p = 0; p < 3; p++)
        {
            v1(p) = evec(p, eigenvalue_1_eigvectors[0]).real();
            v2(p) = evec(p, eigenvalue_1_eigvectors[1]).real();
        }
        Vector3d cross_frac, cross = cross_product(v1, v2);
        cout << plane_type + " plane normal (cart): " << cross << "\n";
        unitCell.cartesianToFractional(cross, cross_frac);
        cross_frac.normalize();
        cout << plane_type + " plane normal (frac): " << setprecision(3) << fixed << cross_frac << "\n";
            
    }
    else if (eigenvalue_1_eigvectors.size() == 1)
    {
        if(shiftIsZero)
            cout << "rotation\n";
        else
            cout << "screw axis\n";
    }
    else
    {
        bool rotoinversion = false;
        for (int p = 0; p < 3; p++)
            if (abs(ev(p) + 1.0) > 0.001)
                rotoinversion = true;
        if(rotoinversion)
            cout << "rotoinversion\n";
        else
            cout << "inversion\n";
        
    }
    cout << "det " << algebra3d::det3d(rotationCart) << "\n";

    Vector3d position = translationCart;
    for (auto& p : eigenvalue_1_eigvectors)
    {
        Vector3d v;
        for(int q=0;q<3;q++)
            v(q) = evec(p, q).real();
        position -= (position*v)*v;
    }
    position /= 2.0;
    cout << "position cart = " << position << "\n";
    Vector3d position_frac;
    unitCell.cartesianToFractional(position, position_frac);
    cout << "position frac = " << setprecision(3) << fixed << position_frac << "\n";
    cout << "shift cart = " << shift << "\n";
    Vector3d shiftCart;
    unitCell.cartesianToFractional(shift, shiftCart);
    cout << "shift frac = " << setprecision(3) << fixed << shiftCart << "\n";

#endif
    cout << "------------------------\n";

}

void symm_elements(const string& structureFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<SpaceGroupOperation> symmOps;
    
    SpaceGroupOperation symmOp;
    for (int i = 0; i < crystal.spaceGroup.nSymmetryOperations(); i++)
    {
        symmOp = crystal.spaceGroup.getSpaceGroupOperation(i);
        Matrix3i rotation, rot_multiplied, identity(1,0,0,0,1,0,0,0,1);
        symmOp.getRotation(rotation);
        int det = algebra3d::det3d(rotation);
        string type;
        

        if (rotation == identity)
        {
            type = "identity";
        }
        else {

            int rank = 1;
            rot_multiplied = rotation;
            for (int i = 2; i <= 6; i++)
            {
                rot_multiplied *= rotation;
                if (rot_multiplied == identity)
                {
                    rank = i;
                    break;
                }
            }

            if (det == 1)
            {
                if (rank > 1)
                    type = "rotation " + to_string(rank);
            }
            else
            {
                if (rank == 2)
                    type = "reflection";
                else
                    type = "rotoinversion " + to_string(rank);
            }
        }
        
        vector<double> eigenvalues;
        double d = 0;
        for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++)
                if (p != q)
                    d += abs(rotation(p,q) - rotation(q,p));
        bool symmetric = (d < 0.001);
        if (symmetric)
        {
            Matrix3d m = rotation;
            Vector3d e1, e2, e3;
            double l1, l2, l3;
            algebra3d::eigensystemRealSymm(m, e1, e2, e3, l1, l2, l3);
            eigenvalues.push_back(l1);
            eigenvalues.push_back(l2);
            eigenvalues.push_back(l3);
        }


        cout << symmOp.string() << " " << type;
        //for (int p = 0; p < eigenvalues.size(); p++)
        //    cout << " " << eigenvalues[p];
        
        setSymmElement(crystal.unitCell, symmOp);

/*

#ifdef HAS_EIGEN
        Eigen::Matrix3d m;
        for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++)
                m(p, q) = rotation(p, q);
        Eigen::EigenSolver<Eigen::Matrix3d> eigenSolver(m);
        Eigen::EigenSolver<Eigen::Matrix3d>::EigenvalueType ev;
        ev = eigenSolver.eigenvalues();
        for (int p = 0; p < 3; p++)
        {
            cout << " " << ev(p).real();
            if(!symmetric)
                cout << "," << ev(p).imag();
        }

#endif
*/
        cout << "\n";
        //symmOps.push_back(crystal.spaceGroup.getSpaceGroupOperation(i));
    }
    //symmOps[0].getRotation();
}

void test_taam_parallel(
    const string& structureFile,
    const string& hklFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile, hkl);
    
    std::ifstream f("aspher.json");
    nlohmann::json config = nlohmann::json::parse(f);
    f.close();
    SfCalculator* sf_calc = SfCalculator::create(crystal, config);
    vector<complex<double> > sf, sf2;
    sf_calc->calculateStructureFactors(crystal.atoms, hkl, sf);
    delete sf_calc;
    config["n cores"] = 4;
    SfCalculator* sf_calc2 = SfCalculator::create(crystal, config);
    sf_calc2->calculateStructureFactors(crystal.atoms, hkl, sf2);
    delete sf_calc2;
    int n = sf.size();
    ofstream out("out");
    for(int i=0;i<n;i++)
        out << hkl[i] << " " << sf[i] << " " << sf2[i] << " " << sf[i]-sf2[i] << "\n";
    out.close();
}



void adp_transformations(const string& structureFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<pair<int, int> > indices;
    map<pair<int, int>, int> r_indices;

    for(int i=0;i<3;i++)
        for (int j = 0; j < 3; j++)
        {
            indices.push_back({ i,j });
            r_indices[indices.back()] = indices.size() - 1;
        }
    // 00 01 02 10 11 12 20 21 22
    //  0  1  2 -1  3  4 -2 -4  5
    vector<int> u_indices_map{ 0, 1, 2, -1, 3, 4, -2, -4, 5};

    for (int atomIdx=0; atomIdx <crystal.atoms.size(); atomIdx++)
    {
        vector<vector<SpaceGroupOperation> > symmOpsGroups;
        crystal_structure_utilities::findAtomSymmetry(crystal, atomIdx, symmOpsGroups, 0.01);
        auto& atom = crystal.atoms[atomIdx];
        atom.siteSymetry = symmOpsGroups[0];

        if (atom.siteSymetry.size() > 1)
        {
#ifdef HAS_EIGEN
            Eigen::Matrix<double, 9, 9> total = Eigen::Matrix<double, 9, 9>::Zero();
            Eigen::Matrix<double, 9, 9> symm_mat;

            Eigen::Matrix<double, 6, 6> total6 = Eigen::Matrix<double, 6, 6>::Zero();
            Eigen::Matrix<double, 6, 6> symm_mat6;

            Eigen::Matrix3d total3 = Eigen::Matrix3d::Zero();
            //Eigen::Matrix3d symm_mat3;

#endif

            cout << atom.label << "\n";
            for (auto& symm : atom.siteSymetry)
            {
                cout << symm.string() << endl;
                Matrix3d rot_cart;
                Vector3d tran_cart;
                crystal_structure_utilities::symmetryOperationCartesian(symm, crystal.unitCell, rot_cart, tran_cart);
#ifdef HAS_EIGEN
                symm_mat = Eigen::Matrix<double, 9, 9>::Zero();

                for(int m=0;m<3;m++)
                    for (int n = 0; n < 3; n++)
                        total3(m, n) = total3(m,n) + rot_cart(m, n);

                for (int m = 0; m < 9; m++)
                {
                    int p = indices[m].first;
                    int q = indices[m].second;

                    for (int n = 0; n < 9; n++)
                    {
                        int i = indices[n].first;
                        int j = indices[n].second;

                        total(m, n) = total(m, n) + rot_cart(p, i) * rot_cart(q, j);
                        
                        int new_m = u_indices_map[m];
                        int new_n = u_indices_map[n];

                        if (new_m >= 0)
                            total6(new_m, abs(new_n)) = total6(new_m, abs(new_n)) + rot_cart(p, i) * rot_cart(q, j);

                        //if (new_m >= 0 && new_n >= 0)
                        //{
                        //    if (m != n)
                        //        total6(new_m, new_n) = total6(new_m, new_n) + 2 * rot_cart(p, i) * rot_cart(q, j);
                        //    else
                        //        total6(new_m, new_n) = total6(new_m, new_n) + rot_cart(p, i) * rot_cart(q, j);
                        //}
                    }
                }
#endif
            }
#ifdef HAS_EIGEN

            for (int m = 0; m < 9; m++)
                for (int n = 0; n < 9; n++)
                    total(m, n) = total(m, n) / atom.siteSymetry.size();

            for (int m = 0; m < 9; m++)
            {
                for (int n = 0; n < 9; n++)
                    cout << setw(8) << setprecision(3) << fixed << total(m, n);
                cout << "\n";
            }

            Eigen::EigenSolver<Eigen::Matrix<double, 9, 9> > eigenSolver(total);
            auto eigenvalues = eigenSolver.eigenvalues();
            auto eigenvectors = eigenSolver.eigenvectors();

            cout << "\n";

            for (int m = 0; m < 9; m++)
            {
                cout << eigenvalues(m) << "\n";
                for (int n = 0; n < 9; n++)
                    cout << setw(8) << setprecision(3) << fixed << eigenvectors(n, m).real();
                cout << "\n";
            }

// small
            cout << "6 components \n";

            for (int m = 0; m < 6; m++)
                for (int n = 0; n < 6; n++)
                    total6(m, n) = total6(m, n) / atom.siteSymetry.size();

            for (int m = 0; m < 6; m++)
            {
                for (int n = 0; n < 6; n++)
                    cout << setw(8) << setprecision(3) << fixed << total6(m, n);
                cout << "\n";
            }


            Eigen::EigenSolver<Eigen::Matrix<double, 6, 6> > eigenSolver6(total6);
            auto eigenvalues6 = eigenSolver6.eigenvalues();
            auto eigenvectors6 = eigenSolver6.eigenvectors();

            cout << "\n";
            cout << "   xx      xy      xz      yy      yz      zz   \n";
            for (int m = 0; m < 6; m++)
            {
                cout << eigenvalues6(m) << "\n";
                for (int n = 0; n < 6; n++)
                    cout << setw(8) << setprecision(3) << fixed << eigenvectors6(n, m).real();
                cout << "\n";
            }

// xyz
            cout << "xyz \n";

            for (int m = 0; m < 3; m++)
                for (int n = 0; n < 3; n++)
                    total3(m, n) = total3(m, n) / atom.siteSymetry.size();

            Eigen::EigenSolver<Eigen::Matrix3d> eigenSolver3(total3);
            auto eigenvalues3 = eigenSolver3.eigenvalues();
            auto eigenvectors3 = eigenSolver3.eigenvectors();

            cout << "\n";

            for (int m = 0; m < 3; m++)
            {
                cout << eigenvalues3(m) << "\n";
                for (int n = 0; n < 3; n++)
                    cout << setw(8) << setprecision(3) << fixed << eigenvectors3(n, m).real();
                cout << "\n";
            }


#endif

        }



    }
}

void test_next_gen_taam(
    const string& structureFile,
    const string& hklFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);

    nlohmann::json json_data;
    std::ifstream json_file("aspher.json");
    json_file >> json_data;
    /*
    "macromolecular structural information": {
    "atom data": [
        {
            "altloc": "",
            "bonding": [
                1,
                8,
                9,
                10
            ],
            "chain_id": "B",
            "name": "N",
            "plane": null,
            "r_idx": 1,
            "r_name": "LEU"
        },
    */
    /*
    auto& atom_list = json_data["macromolecular structural information"]["atom data"];
    int atomIdx = 0;
    for (auto& atom : atom_list)
    {
        string name = atom["name"];
        string chain_id = atom["chain_id"];
        string altloc = atom["altloc"];
        int r_idx = atom["r_idx"];
        string r_name = atom["r_name"];
        vector<int> bonding;
        for (auto& b : atom["bonding"])
            bonding.push_back(b);
        cout << "atom " << atomIdx << " " << name << " " << chain_id << " " << altloc << " " << r_idx << " " << r_name << "\n";
        cout << "bonding with: ";
        for (auto& b : bonding)
            cout << b << " ";
        cout << "\n";
        atomIdx++;
    }
    */
    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile, hkl);

    SfCalculator* sf_calc = SfCalculator::create(crystal, string("aspher.json"));
    vector<complex<double> > sf;
    sf_calc->calculateStructureFactors(crystal.atoms, hkl, sf);
    int i, n = hkl.size();
    ofstream out("sf");
    for (i = 0; i < n; i++)
        out << hkl[i] << " " << sf[i] << "\n";
    out.close();
}

void test_taam_new_engine(
    const string& structureFile,
    const string& hklFile)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<Vector3i> hkl;
    hkl_io::readHklIndices(hklFile, hkl);
    SfCalculator* sf_calc = SfCalculator::create(crystal, string("aspher.json"));
    vector<complex<double> > sf;

    sf_calc->calculateStructureFactors(crystal.atoms, hkl, sf);
    int i, n = hkl.size();
    ofstream out("sf");
    for (i = 0; i < n; i++)
        out << hkl[i] << " " << sf[i] << "\n";
    out.close();
}

void testAsuWithNeighbours(
    const string &structureFile,
    const string &asuConnectivityFile,
    int nNeighbours)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    ifstream in(asuConnectivityFile);
    vector<vector<pair<int, string> > > connectivity;
    map<string, int> label2Idx;
    int nAtoms = crystal.atoms.size();
    for (int i = 0; i < nAtoms; i++)
        label2Idx[crystal.atoms[i].label] = i;
    
    connectivity.resize(nAtoms); 
    for (int i = 0; i < nAtoms; i++)
    {
        string line;
        getline(in, line);
        vector<string> words;
        vector<pair<string, string> > neighbours;
        string_utilities::split(line, words);
        crystal_structure_utilities::splitIntoAtomAndSymmOp(words, neighbours, true);
        for(auto &neighbour: neighbours)
            connectivity[i].push_back({ label2Idx [neighbour.first], neighbour.second});
    }
    vector<pair<int, string> > asuWithNeoghbours;

    structural_properties::assymetricUnitWithNeighbours(crystal, connectivity, asuWithNeoghbours, nNeighbours);
    cout << "asymmetric unit with neighbours" << endl;
    for(auto &atom : asuWithNeoghbours)
        cout << atom.first << " " << atom.second << endl;
}
/*

    "qm structure": [
        {
            "label": "subsystem_1",
            "charge": 0,
            "spin multiplicity": 1,
            "atoms": " C O N N,-X,-Y+1,Z H1 H2 H1,-X,-Y+1,Z H2,-X,-Y+1,Z"
        }
    ],
    "atom representatives": [
        {
            "label": "subsystem_1",
            "atom weights": [
                1.0,
                1.0,
                0.0,
                1.0,
                0.0,
                0.0,
                1.0,
                1.0
            ]
        }
    ]

*/
void ice(const string structure_file)
{
    Crystal crystal;
    structure_io::read_structure(structure_file, crystal);
    UnitCellContent ucContent(crystal);
    
    vector < vector < pair<int, string> > > connectivity;
    structural_properties::asymmetricUnitConnectivity(crystal, connectivity, 0.4);
    vector<int> oxygens;

    for (int i = 0; i < crystal.atoms.size(); i++)
        if (crystal.atoms[i].type == "O")
            oxygens.push_back(i);

    int waterCounter = 0;
    nlohmann::json data;
    
    data["qm structure"] = nlohmann::json::array();
    data["atom representatives"] = nlohmann::json::array();

    constexpr std::array<std::array<int, 2>, 6> pair_indices = { {  {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}} };

    for (int i = 0; i < oxygens.size(); i++)
    {
        int oxygenIdx = oxygens[i];

        for(int h1=0;h1<4;h1++)
            for (int h2 = 0; h2 < h1; h2++)
            {
                waterCounter++;
                nlohmann::json system;
                string label = "conf_" + to_string(waterCounter);
                system["label"] = label;
                system["charge"] = 0;
                system["spin multiplicity"] = 1;
                system["atoms"] = 
                    crystal.atoms[oxygenIdx].label + " " +
                    crystal.atoms[connectivity[oxygenIdx][h1].first].label + "," + connectivity[oxygenIdx][h1].second + " " +
                    crystal.atoms[connectivity[oxygenIdx][h2].first].label + "," + connectivity[oxygenIdx][h2].second;
                
                data["qm structure"].push_back(system);
                nlohmann::json weightsJson;
                double weight = crystal.atoms[connectivity[oxygenIdx][h1].first].occupancy *
                    crystal.atoms[connectivity[oxygenIdx][h2].first].occupancy;
                vector<double> weights(3, weight);
                weightsJson["label"] = label;
                weightsJson["atom weights"] = weights;
                data["atom representatives"].push_back(weightsJson);
            }
    }
    std::ofstream out("ice.json");
    out<< std::setw(4) << data << std::endl;
}

// Oblicza prawdopodobieñstwa par q_XY na podstawie p_A, p_B, p_C, p_D.
// Warunki: 0 <= p_i <= 1 oraz p_A + p_B + p_C + p_D = 2.
// Z 4 równañ brzegowych i 6 niewiadomych zostaj¹ 2 stopnie swobody;
// "¿adna para nie jest uprzywilejowana" = rozk³ad o maksymalnej entropii,
// który ma postaæ iloczynow¹ q_ij = w_i * w_j.
std::array<double, 6> pairProbabilities(
    double pA, 
    double pB, 
    double pC, 
    double pD,
    double eps = 1e-12, 
    int maxIter = 100000)
{
    constexpr std::array<std::array<int, 2>, 6> pair_indices = { {  {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}} };
    const std::array<double, 4> p = { pA, pB, pC, pD };
    double suma = 0.0;
    for (double x : p) {
        if (x < -eps || x > 1.0 + eps)
            throw std::invalid_argument("Kazde p_i musi byc w przedziale [0, 1].");
        suma += x;
    }
    if (std::fabs(suma - 2.0) > 1e-4)
        throw std::invalid_argument("Suma p_A + p_B + p_C + p_D musi wynosic 2.");

    std::array<double, 6> q{};

    // Przypadek brzegowy: kula rodzaju i jest na pewno -> q_ij = p_j
    for (int i = 0; i < 4; ++i) {
        if (p[i] >= 1.0 - eps) {
            for (int k = 0; k < 6; ++k) {
                auto [a, b] = pair_indices[k];
                if (a == i) q[k] = p[b];
                else if (b == i) q[k] = p[a];
            }
            return q;
        }
    }

    // Iteracja multiplikatywna: w_i <- w_i * sqrt(p_i / m_i),
    // gdzie m_i = w_i * (W - w_i) to bie¿¹cy brzeg dla rodzaju i.
    std::array<double, 4> w = { 1.0, 1.0, 1.0, 1.0 };
    for (int i = 0; i < 4; ++i) w[i] = (p[i] > 0) ? 1.0 / std::sqrt(6.0) : 0.0;

    for (int it = 0; it < maxIter; ++it) {
        double W = w[0] + w[1] + w[2] + w[3];
        double maxBlad = 0.0;
        std::array<double, 4> nw = w;
        for (int i = 0; i < 4; ++i) {
            if (w[i] == 0.0) continue;
            double m = w[i] * (W - w[i]);
            maxBlad = std::max(maxBlad, std::fabs(m - p[i]));
            nw[i] = w[i] * std::sqrt(p[i] / m);
        }
        w = nw;
        if (maxBlad < eps) break;
    }

    double s = 0.0;
    for (int k = 0; k < 6; ++k) {
        q[k] = w[pair_indices[k][0]] * w[pair_indices[k][1]];
        s += q[k];
    }
    for (double& x : q) x /= s;   // drobna korekta numeryczna
    return q;
}


void ice2(const string structure_file)
{
    Crystal crystal;
    structure_io::read_structure(structure_file, crystal);
    UnitCellContent ucContent(crystal);

    vector < vector < pair<int, string> > > connectivity;
    //structural_properties::asymmetricUnitConnectivity(crystal, connectivity, 0.4);
    connectivity.resize(18);
    vector<int> oxygens;

    vector<vector<int> > hydrogenIndices(4);
    vector<int> oxygenIndices(4);
    for (int i = 0; i < crystal.atoms.size(); i++)
        if (crystal.atoms[i].label[0] == 'D' || crystal.atoms[i].label[0] == 'H')
            hydrogenIndices[stoi(crystal.atoms[i].label.substr(1,1))-1].push_back(i);
        else
            oxygenIndices[stoi(crystal.atoms[i].label.substr(1, 1))-1] = i;
    
    for (int i = 0; i < 4; i++)
    {
        for (int j = 0; j < hydrogenIndices[i].size(); j++)
        {
            connectivity[oxygenIndices[i]].push_back({ hydrogenIndices[i][j], "X,Y,Z" });
            connectivity[hydrogenIndices[i][j]].push_back({ oxygenIndices[i], "X,Y,Z" });
        }
        if (i == 1)
        {
            connectivity[oxygenIndices[1]].push_back({ hydrogenIndices[1][0], "-X+1,Y,-Z+1/2" });
            connectivity[oxygenIndices[1]].push_back({ hydrogenIndices[1][1], "-X+1,Y,-Z+1/2" });
        }
    }


    //for (int i = 0; i < connectivity.size(); i++)
    //{
    //    cout << "{ ";
    //    for (int j = 0; j < connectivity[i].size(); j++)
    //    {
    //        cout << "{ " << connectivity[i][j].first << ", \" " << connectivity[i][j].second << "\" }";
    //        if(j!= connectivity[i].size()-1)
    //            cout << ", ";
    //    }
    //    cout << "},\n";
    //}
    //return;

    

    for (int i = 0; i < crystal.atoms.size(); i++)
        if (crystal.atoms[i].type == "O")
            oxygens.push_back(i);

    int waterCounter = 0;
    nlohmann::json data;

    data["qm structure"] = nlohmann::json::array();
    data["atom representatives"] = nlohmann::json::array();

    constexpr std::array<std::array<int, 2>, 6> pair_indices = { {  {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}} };

    for (int i = 0; i < oxygens.size(); i++)
    {
        int oxygenIdx = oxygens[i];

        
        double pA = crystal.atoms[connectivity[oxygenIdx][0].first].occupancy;
        double pB = crystal.atoms[connectivity[oxygenIdx][1].first].occupancy;
        double pC = crystal.atoms[connectivity[oxygenIdx][2].first].occupancy;
        double pD = crystal.atoms[connectivity[oxygenIdx][3].first].occupancy;

        auto pPairs = pairProbabilities( pA, pB, pC, pD);

        for (int p = 0; p < 6; p++)
        {
            int h1 = pair_indices[p][0];
            int h2 = pair_indices[p][1];
            waterCounter++;
            nlohmann::json system;
            string label = "conf_" + to_string(waterCounter);
            system["label"] = label;
            system["charge"] = 0;
            system["spin multiplicity"] = 1;
            system["atoms"] =
                crystal.atoms[oxygenIdx].label + " " +
                crystal.atoms[connectivity[oxygenIdx][h1].first].label + "," + connectivity[oxygenIdx][h1].second + " " +
                crystal.atoms[connectivity[oxygenIdx][h2].first].label + "," + connectivity[oxygenIdx][h2].second;

            data["qm structure"].push_back(system);
            nlohmann::json weightsJson;
            double weight = pPairs[p];
            vector<double> weights(3, weight);
            weightsJson["label"] = label;
            weightsJson["atom weights"] = weights;
            data["atom representatives"].push_back(weightsJson);
        }
    }
    std::ofstream out("ice.json");
    out << std::setw(4) << data << std::endl;
}


void ice_bond_lengths(const string& cifFile)
{
    vector<cif_io::DataSet> cifData;
    cif_io::readCif(cifFile, cifData);
    vector<int> tagIndices;
    vector<string> tags = { "_geom_bond_atom_site_label_1", "_geom_bond_atom_site_label_2", "_geom_bond_distance" };
    int loopIdx;
    if (cif_io::findLoopIndex(cifData[0], tags, loopIdx, tagIndices))
    {
        cif_io::Loop& loop = cifData[0].loops[loopIdx];
        int nBonds = loop.values[0].size();
        vector<double> diff;
        for (int bondIdx = 0; bondIdx < nBonds; bondIdx++)
        {
            bool hasHydrogen = false;
            bool hasOxygen = false;
            string label1 = loop.values[tagIndices[0]][bondIdx];
            string label2 = loop.values[tagIndices[1]][bondIdx];
            if (label1[0] == 'D' || label1[0] == 'H' || label2[0] == 'D' || label2[0] == 'H')
                hasHydrogen = true;
            if (label1[0] == 'O' || label2[0] == 'O')
                hasOxygen = true;
            if (hasHydrogen && hasOxygen)
                diff.push_back(abs(stod(loop.values[tagIndices[2]][bondIdx]) - 0.96));
        }
        if (!diff.empty())
            cout<< diff.size() << " " << statistics::average(diff) << endl;
    }

}

void ice_bonds_compare_to_neutrons(const string& resFileN, const string& resFileX)
{
    Crystal crystalN, crystalX;
    structure_io::read_structure(resFileN, crystalN);
    structure_io::read_structure(resFileX, crystalX);

    vector<pair<string, string> > bondsN{ 
        {"O1", "D5"},  {"O1", "D6"},
        {"O2", "D7"},  {"O2", "D8"},  {"O2", "D9"},  {"O2", "D10"},
        {"O3", "D11"}, {"O3", "D12"}, {"O3", "D13"}, {"O3", "D14"},
        {"O4", "D15"}, {"O4", "D16"}, {"O4", "D17"}, {"O4", "D18"},
    };
    vector<pair<string, string> > bondsX;
    map<string, string> n2x;
    n2x["O2"] = "O4";
    n2x["O1"] = "O2";
    n2x["O4"] = "O3";
    n2x["O3"] = "O1";
    n2x["D5"] = "D2b";
    n2x["D6"] = "D2a";
    n2x["D7"] = "D4b";
    n2x["D8"] = "D4a";
    n2x["D9"] = "D4c";
    n2x["D10"] = "D4d";
    n2x["D11"] = "D1a";
    n2x["D12"] = "D1b";
    n2x["D13"] = "D1c";
    n2x["D14"] = "D1d";
    n2x["D15"] = "D3a";
    n2x["D16"] = "D3b";
    n2x["D17"] = "D3d";
    n2x["D18"] = "D3c";
    vector<pair<int, int> > bondsIndicesN, bondsIndicesX;
    map<string, int> label2IdxN, label2IdxX;
    for (int i = 0; i < crystalN.atoms.size(); i++)
        label2IdxN[crystalN.atoms[i].label] = i;
    for (int i = 0; i < crystalX.atoms.size(); i++)
        label2IdxX[crystalX.atoms[i].label] = i;
    for (auto& bons : bondsN)
    {
        bondsIndicesN.push_back({ label2IdxN[bons.first], label2IdxN[bons.second] });
        bondsIndicesX.push_back({ label2IdxX[n2x[bons.first]], label2IdxX[n2x[bons.second]] });
    }

    int nBonds = bondsIndicesN.size();
    double diffSum = 0.0;
    for (int i = 0; i < nBonds; i++)
    {
        string symm_D_neut;
        if (bondsN[i].second == "D7")
            symm_D_neut = "X,Y-1,Z";
        else if (bondsN[i].second == "D15" || bondsN[i].second == "D16")
            symm_D_neut = "X,Y,Z+1";
        else
            symm_D_neut = "X,Y,Z";
        double distN = crystal_structure_utilities::interatomicDistance(crystalN, bondsN[i].first, "X,Y,Z", bondsN[i].second, symm_D_neut);
        double distX = crystal_structure_utilities::interatomicDistance(crystalX, n2x[bondsN[i].first], "X,Y,Z", n2x[bondsN[i].second], "X,Y,Z");
        double diff = abs(distN - distX);
        diffSum += abs(diff);
    }
    cout << diffSum/nBonds << endl;
}


void ice_stats(const string& cifFile)
{
    vector<cif_io::DataSet> cifData;
    cif_io::readCif(cifFile, cifData);
    vector<int> tagIndices;
    vector<string> tags = { "_geom_bond_atom_site_label_1", "_geom_bond_atom_site_label_2", "_geom_bond_distance" };
    int loopIdx;

    cif_io::findLoopIndex(cifData[0], {"_atom_site_label","_atom_site_occupancy","_atom_site_U_iso_or_equiv"}, loopIdx, tagIndices);
    vector<double> occupancies;
    vector<double> u_iso;
    cif_io::Loop& loop = cifData[0].loops[loopIdx];
    int nAtoms = loop.values[0].size();
    for(int atomIdx=0;atomIdx<nAtoms;atomIdx++)
    {
        string label = loop.values[tagIndices[0]][atomIdx];
        string occString = loop.values[tagIndices[1]][atomIdx];
        double occupancy = stod(occString.substr(0, occString.find_first_of('(')));
        string uString = loop.values[tagIndices[2]][atomIdx];
        double u = stod(uString.substr(0, uString.find_first_of('(')));
        
        if (label[0] == 'D' || label[0] == 'H')
        {
            occupancies.push_back(occupancy);
            u_iso.push_back(u);
        }
    }


    if (cif_io::findLoopIndex(cifData[0], tags, loopIdx, tagIndices))
    {
        cif_io::Loop& loop = cifData[0].loops[loopIdx];
        int nBonds = loop.values[0].size();
        vector<double> diff, bonds;
        for (int bondIdx = 0; bondIdx < nBonds; bondIdx++)
        {
            bool hasHydrogen = false;
            bool hasOxygen = false;
            string label1 = loop.values[tagIndices[0]][bondIdx];
            string label2 = loop.values[tagIndices[1]][bondIdx];
            if (label1[0] == 'D' || label1[0] == 'H' || label2[0] == 'D' || label2[0] == 'H')
                hasHydrogen = true;
            if (label1[0] == 'O' || label2[0] == 'O')
                hasOxygen = true;
            if (hasHydrogen && hasOxygen)
            {
                double value = stod(loop.values[tagIndices[2]][bondIdx]);
                diff.push_back(abs(value - 0.96));
                bonds.push_back(value);
            }
        }
        // 
        if (!diff.empty())
            cout << "dR " << setw(10) << setprecision(4) << statistics::average(diff);
        cout << " maxR" << setw(10) << setprecision(4) << fixed << *std::max_element(bonds.begin(), bonds.end());
        cout << " minR" << setw(10) << setprecision(4) << fixed << *std::min_element(bonds.begin(), bonds.end());
        cout << " maxU" << setw(10) << setprecision(4) << fixed << *std::max_element(u_iso.begin(), u_iso.end());
        cout << " minU" << setw(10) << setprecision(4) << fixed << *std::min_element(u_iso.begin(), u_iso.end());
        cout << " minO" << setw(10) << setprecision(4) << fixed << *std::min_element(occupancies.begin(), occupancies.end());
        cout << endl;
    }

}


void find_hkl(const string& hklFile, int h, int k, int l)
{
    vector<Vector3i> hkls;
    vector<double> intesities;
    vector<double> sigma;
    vector<int> batch;
    vector<Vector3i> multipliers = { {1,1,1}, {-1, 1, -1}, {-1, -1, -1}, {1, -1,  1} };
    hkl_io::readShelxHkl(hklFile, hkls, intesities, sigma, batch, false);

    for (int i = 0; i < 4; i++)
    {
        Vector3i symmEqHkl = { h * multipliers[i][0], k * multipliers[i][1], l * multipliers[i][2] };
        auto it = find(hkls.begin(), hkls.end(), symmEqHkl);
        cout << symmEqHkl << "   ";
        if (it != hkls.end())
        {
            int index = std::distance(hkls.begin(), it);
            cout << intesities[index] << "   " << sigma[index] << endl;
        }
        else
            cout << "-\n";
    }
}

void check_polar()
{
    auto space_groups_data = csv_io::read("space_groups_all.csv");
    auto polar_space_groups_data = csv_io::read("polar_space_groups.csv");
    /*
    
    Abm2 - non-polar assigned as polar
    Aba2 - non-polar assigned as polar
    H3 - non-polar assigned as polar
    H3m - non-polar assigned as polar
    H3c - non-polar assigned as polar

    */
    std::set<string> polar_space_groups;
    for (const auto& row : polar_space_groups_data)
        if(row[1]!="hm_symbol")
            polar_space_groups.insert(row[1]);
    
    vector<pair<string, string> > mismatch_cases;
    for(auto& row : space_groups_data)
    {
        if(row[3]!="short_name")
        {
            string space_group_name = row[3];
            if(space_group_name == "P222")
                cout << "P222\n";
            vector<string> symmOperationsStr;
            string_utilities::removeChar(row.back(), ' ');
            string_utilities::split(row.back(), symmOperationsStr, ';');
            SpaceGroup spaceGroup;
            vector<SpaceGroupOperation> spaceGroupOperations;
            for(auto &symmOpStr: symmOperationsStr)
            {
                SpaceGroupOperation symmOp;
                symmOp.set(symmOpStr);
                spaceGroupOperations.push_back(symmOp);
            }
            spaceGroup.set(spaceGroupOperations);

            bool is_polar = spaceGroup.isPolar();
            
            if(is_polar && polar_space_groups.find(space_group_name)!= polar_space_groups.end())
                cout << space_group_name << " polar\n";
            else if(!is_polar && polar_space_groups.find(space_group_name)== polar_space_groups.end())
                cout << space_group_name << " non-polar\n";
            else
            {
                if (is_polar && polar_space_groups.find(space_group_name) == polar_space_groups.end())
                {
                    cout << space_group_name << " detected as polar, but it is non-polar\n";
                    mismatch_cases.push_back({ space_group_name, "non-polar assigned as polar" });
                }
                if (!is_polar && polar_space_groups.find(space_group_name) != polar_space_groups.end())
                {
                    cout << space_group_name << " detected as non-polar, but it is polar\n";
                    mismatch_cases.push_back({ space_group_name, "polar assigned as non-polar" });
                }
            }
            
        }
    }

    if (mismatch_cases.empty())
        cout << "All space groups match the polar/non-polar classification.\n";
    else
    {
        cout << "Mismatched space groups:\n";
        for (const auto& entry : mismatch_cases)
            cout << entry.first << " - " << entry.second << "\n";
    }

}

void check_charges()
{
    Crystal crystal;
    UnitCellContent ucContent(crystal);
    
}

void typeGeneralization(const string &bankPath)
{
    vector<AtomType> atomTypes; 
    DescriptorsSettings descriptorSettings;
    atom_type_io::readAtomTypesJson(bankPath, atomTypes, descriptorSettings);

    vector<vector<int> > typesGeneralized;
    vector<vector<int> > hierarchyLevel;

    atom_typing_utilities::typeGeneralization(
        atomTypes,
        typesGeneralized,
        hierarchyLevel);
    
}

/*
Writes json text as a C++ header with raw string literals.
The text is split into chunks (at line boundaries) to stay below
the MSVC string literal length limit; the chunks are joined by
the generated inline function <variableName>().
*/
void writeJsonAsCppSource(
    const string& jsonText,
    const string& outputFile,
    const string& variableName,
    const string& sourceJsonFile)
{
    ofstream out(outputFile);
    if (!out.good())
        on_error::throwException("cannot write file '" + outputFile + "'", __FILE__, __LINE__);

    // choose raw string delimiter not present in the text
    string delimiter = "JSON";
    int delimiterIdx = 0;
    while (jsonText.find(")" + delimiter + "\"") != string::npos)
        delimiter = "JSON" + to_string(++delimiterIdx);

    // split text into lines
    vector<string> lines;
    {
        stringstream ss(jsonText);
        string line;
        while (getline(ss, line))
            lines.push_back(line);
    }

    // group lines into chunks (MSVC limits length of a single string literal)
    const size_t maxChunkSize = 12000;
    vector<string> chunks;
    string chunk;
    for (auto const& line : lines)
    {
        if (!chunk.empty() && chunk.size() + line.size() + 1 > maxChunkSize)
        {
            chunks.push_back(chunk);
            chunk.clear();
        }
        chunk += line + "\n";
    }
    if (!chunk.empty())
        chunks.push_back(chunk);

    out << "// Generated by discamb lab (saveAssignedAtomTypesForStructureLibrary)\n"
        << "// from file: " << sourceJsonFile << "\n"
        << "// The json text is stored as a sequence of raw string literals,\n"
        << "// use " << variableName << "() to get the complete text.\n\n"
        << "#pragma once\n\n"
        << "#include <string>\n\n"
        << "namespace {\n\n"
        << "const char* const " << variableName << "_parts[] = {\n";

    for (size_t i = 0; i < chunks.size(); i++)
    {
        out << "// part " << i + 1 << " of " << chunks.size() << "\n"
            << "R\"" << delimiter << "(\n" << chunks[i] << ")" << delimiter << "\"";
        if (i + 1 < chunks.size())
            out << ",";
        out << "\n";
    }

    out << "};\n\n"
        << "inline std::string " << variableName << "()\n"
        << "{\n"
        << "    std::string result;\n"
        << "    for (const char* part : " << variableName << "_parts)\n"
        << "        result += part;\n"
        << "    return result;\n"
        << "}\n\n"
        << "} // namespace\n";

    out.close();
}

/*
Reads atom types from json file, assigns them to atoms in structures
from structure_library and saves:
- json file with only the types which were assigned (outputPrefix + ".json"),
  the rest of the input file content is preserved
- the same json as C++ header with raw string literals (outputPrefix + "_json.h")
- report on assignment (outputPrefix + "_report.txt")
default outputPrefix is <input file name without extension>_structure_library
*/
void saveAssignedAtomTypesForStructureLibrary(
    const string& jsonBankFile,
    const string& outputPrefixArg = string())
{
    string outputPrefix = outputPrefixArg;
    if (outputPrefix.empty())
    {
        outputPrefix = jsonBankFile;
        size_t dotPosition = outputPrefix.rfind('.');
        size_t slashPosition = outputPrefix.find_last_of("/\\");
        if (dotPosition != string::npos && (slashPosition == string::npos || dotPosition > slashPosition))
            outputPrefix = outputPrefix.substr(0, dotPosition);
        outputPrefix += "_structure_library";
    }

    string outputJsonFile = outputPrefix + ".json";
    string outputCppFile = outputPrefix + "_json.h";
    string reportFile = outputPrefix + "_report.txt";

    // read atom types

    vector<AtomType> atomTypes;
    vector<nlohmann::json> typesData;
    DescriptorsSettings descriptorsSettings;
    atom_type_io::readAtomTypesJson(jsonBankFile, atomTypes, typesData, descriptorsSettings);

    CrystalAtomTypeAssigner assigner;
    assigner.setDescriptorsSettings(descriptorsSettings);
    assigner.setAtomTypes(atomTypes);

    // assign types

    int nTypes = atomTypes.size();
    vector<int> typeUseCount(nTypes, 0);
    // typeUsage[typeIdx] - list of "structure:atom_label"
    vector<vector<string> > typeUsage(nTypes);
    vector<pair<string, string> > unassignedAtoms; // structure, atom label
    vector<pair<string, string> > failedStructures; // structure, error message
    stringstream perStructureReport;

    auto structureNames = structure_library::structureList();

    for (auto const& structureName : structureNames)
    {
        cout << "processing " << structureName << "\n";

        perStructureReport << "\nstructure: " << structureName << "\n";
        try
        {
            Crystal crystal;
            if (!structure_library::getStructure(structureName, crystal))
            {
                failedStructures.push_back({ structureName, "structure not found in library" });
                perStructureReport << "    structure not found in library\n";
                continue;
            }

            vector<int> typeIds;
            vector<LocalCoordinateSystem<AtomInCrystalID> > lcs;
            assigner.assign(crystal, typeIds, lcs);

            int nAtoms = crystal.atoms.size();
            int nAssigned = 0;
            size_t labelWidth = 5;
            for (auto const& atom : crystal.atoms)
                labelWidth = max(labelWidth, atom.label.size());

            for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
            {
                string const& label = crystal.atoms[atomIdx].label;
                perStructureReport << "    " << setw(labelWidth) << left << label << right << "  ";
                int typeIdx = (atomIdx < int(typeIds.size()) ? typeIds[atomIdx] : -1);
                if (typeIdx >= 0 && typeIdx < nTypes)
                {
                    nAssigned++;
                    typeUseCount[typeIdx]++;
                    typeUsage[typeIdx].push_back(structureName + ":" + label);
                    perStructureReport << atomTypes[typeIdx].id << "\n";
                }
                else
                {
                    unassignedAtoms.push_back({ structureName, label });
                    perStructureReport << "---  (not assigned)\n";
                }
            }
            perStructureReport << "    assigned " << nAssigned << " of " << nAtoms << " atoms\n";
        }
        catch (const exception& e)
        {
            failedStructures.push_back({ structureName, e.what() });
            perStructureReport << "    error: " << e.what() << "\n";
        }
    }

    // write json with assigned types only, other content of the file preserved

    set<string> assignedTypeIds;
    for (int typeIdx = 0; typeIdx < nTypes; typeIdx++)
        if (typeUseCount[typeIdx] > 0)
            assignedTypeIds.insert(atomTypes[typeIdx].id);

    nlohmann::ordered_json bankJson;
    {
        ifstream in(jsonBankFile);
        if (!in.good())
            on_error::throwException("cannot read file '" + jsonBankFile + "'", __FILE__, __LINE__);
        bankJson = nlohmann::ordered_json::parse(in);
    }

    if (bankJson.find("types") != bankJson.end())
    {
        nlohmann::ordered_json selectedTypes = nlohmann::ordered_json::object();
        for (auto const& item : bankJson["types"].items())
            if (item.key() == string("comment") || assignedTypeIds.count(item.key()) > 0)
                selectedTypes[item.key()] = item.value();
        bankJson["types"] = selectedTypes;
    }

    string jsonText = bankJson.dump(4);

    {
        ofstream out(outputJsonFile);
        if (!out.good())
            on_error::throwException("cannot write file '" + outputJsonFile + "'", __FILE__, __LINE__);
        out << jsonText << "\n";
    }

    writeJsonAsCppSource(jsonText, outputCppFile, "structure_library_atom_types_json", jsonBankFile);

    // write report

    ofstream report(reportFile);
    if (!report.good())
        on_error::throwException("cannot write file '" + reportFile + "'", __FILE__, __LINE__);

    int nAtomsTotal = int(unassignedAtoms.size());
    for (int count : typeUseCount)
        nAtomsTotal += count;

    report << "atom type assignment for structures from structure library\n"
           << "atom types file   : " << jsonBankFile << "\n"
           << "output json file  : " << outputJsonFile << "\n"
           << "output C++ file   : " << outputCppFile << "\n\n"
           << "number of structures          : " << structureNames.size() << "\n"
           << "number of structures w/errors : " << failedStructures.size() << "\n"
           << "number of types in input file : " << nTypes << "\n"
           << "number of assigned types      : " << assignedTypeIds.size() << "\n"
           << "number of atoms               : " << nAtomsTotal << "\n"
           << "number of unassigned atoms    : " << unassignedAtoms.size() << "\n";

    report << "\nASSIGNED TYPES (type id, number of atoms, atoms)\n\n";
    for (int typeIdx = 0; typeIdx < nTypes; typeIdx++)
        if (typeUseCount[typeIdx] > 0)
        {
            report << "    " << atomTypes[typeIdx].id << "  " << typeUseCount[typeIdx] << "\n";
            for (auto const& atom : typeUsage[typeIdx])
                report << "        " << atom << "\n";
        }

    report << "\nATOMS WITHOUT ASSIGNED TYPE (structure, atom label)\n\n";
    if (unassignedAtoms.empty())
        report << "    none\n";
    for (auto const& atom : unassignedAtoms)
        report << "    " << atom.first << "  " << atom.second << "\n";

    if (!failedStructures.empty())
    {
        report << "\nSTRUCTURES WHICH COULD NOT BE PROCESSED\n\n";
        for (auto const& item : failedStructures)
            report << "    " << item.first << "  " << item.second << "\n";
    }

    report << "\nASSIGNMENT PER STRUCTURE\n" << perStructureReport.str();
    report.close();

    cout << "assigned " << assignedTypeIds.size() << " of " << nTypes << " types, "
         << unassignedAtoms.size() << " atoms without type\n"
         << "written: " << outputJsonFile << ", " << outputCppFile << ", " << reportFile << "\n";
}

void atom_types_from_library()
{
    vector<AtomType> atomTypes;
    DescriptorsSettings descriptorSettings;
    atom_types_library::atom_types(atomTypes, descriptorSettings);

    CrystalAtomTypeAssigner assigner;
    assigner.setDescriptorsSettings(descriptorSettings);
    assigner.setAtomTypes(atomTypes);

    auto structureNames = structure_library::structureList();
    
    for (auto& structureName : structureNames)
    {
        cout << "processing " << structureName << "\n";
        Crystal crystal;
        if (!structure_library::getStructure(structureName, crystal))
            on_error::throwException("structure not found in library: " + structureName, __FILE__, __LINE__);
        vector<int> typeIds;
        vector<LocalCoordinateSystem<AtomInCrystalID> > lcs;
        assigner.assign(crystal, typeIds, lcs);
        for (int atomIdx = 0; atomIdx < crystal.atoms.size(); atomIdx++)
        {
            string const& label = crystal.atoms[atomIdx].label;
            int typeIdx = (atomIdx < int(typeIds.size()) ? typeIds[atomIdx] : -1);
            if (typeIdx >= 0 && typeIdx < int(atomTypes.size()))
                cout << label << "  " << atomTypes[typeIdx].id << "\n";
            else
                cout << label << "  ---\n";
        }
    }

}

void compare_tham_form_factors(
    const string& structureFile, 
    const string& atomLabel,
    const string& hklFile,
    const string& bank1,
    const string& bank2)
{
    Crystal crystal;
    structure_io::read_structure(structureFile, crystal);
    vector<Vector3i> hkls;
    vector<double> intesities;
    vector<double> sigma;
    vector<int> batch;
    hkl_io::readShelxHkl(hklFile, hkls, intesities, sigma, batch, false);
    nlohmann::json data1, data2;
    data1["model"] = "THAM";
    data1["bank file"] = bank1;
    data1["zeros for missing atom types"] = true;
    data2["model"] = "THAM";
    data2["bank file"] = bank2;
    data2["zeros for missing atom types"] = true;
    SfCalculator* calculatror1 = SfCalculator::create(crystal, data1);
    SfCalculator* calculatror2 = SfCalculator::create(crystal, data2);
    vector<vector<complex<double> > > ff1, ff2;
    
    calculatror1->calculateFormFactors(hkls, ff1, vector<bool>(crystal.atoms.size(), true));
    calculatror2->calculateFormFactors(hkls, ff2, vector<bool>(crystal.atoms.size(), true));

    vector<double> weights;
    for (auto& s : sigma)
    {
        if (s < 1e-10)
            s = 1.0;
        weights.push_back(1.0 / s);
    }
    int idx = distance(crystal.atoms.begin(), find_if(crystal.atoms.begin(), crystal.atoms.end(), [&](const AtomInCrystal& atom) { return atom.label == atomLabel; }));
    
    vector<complex<double> > ff1_atom, ff2_atom;
    for (int i = 0; i < hkls.size(); i++)
    {
        ff1_atom.push_back(ff1[i][idx]);
        ff2_atom.push_back(ff2[i][idx]);
    }

    cout << agreement_factors::value(ff1_atom, ff2_atom, weights, agreement_factors::AgreementFactor::Relative_L1_Percent);
}

int main(int argc, char* argv[])
{

    try {
        vector<string> arguments, options;
        parse_cmd::get_args_and_options(argc, argv, arguments, options);

        if (arguments.size() !=5 )
            on_error::throwException("expected structure file, atom label, hkl file, bank1 file and bank2 file\n", __FILE__, __LINE__);
        compare_tham_form_factors(
            arguments[0],
            arguments[1],
            arguments[2],
            arguments[3],
            arguments[4]);

        return 0;

        atom_types_from_library();
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected atom type bank file in json format (and optionally prefix of output files)\n", __FILE__, __LINE__);

        saveAssignedAtomTypesForStructureLibrary(arguments[0], arguments.size() > 1 ? arguments[1] : string());
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected atom type bank file in json format\n", __FILE__, __LINE__);

        typeGeneralization(arguments[0]);
        return 0;

        check_polar();
        return 0;

        if (arguments.size() < 2)
            on_error::throwException("expected neutron and x-ray ice V res files\n", __FILE__, __LINE__);

        ice_bonds_compare_to_neutrons(arguments[0], arguments[1]);
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected structure file\n", __FILE__, __LINE__);
        ice2(arguments[0]);
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected cif file\n", __FILE__, __LINE__);
        ice_stats(arguments[0]);
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected cif file\n", __FILE__, __LINE__);
        ice_bond_lengths(arguments[0]);
        return 0;


        if (argc < 5)
            on_error::throwException("expected 4 arguments: hkl file and h k l\n", __FILE__, __LINE__);
        find_hkl(argv[1], atoi(argv[2]), atoi(argv[3]), atoi(argv[4]));
        return 0;



        if (arguments.size() < 2)
            on_error::throwException("expected structure and hkl file\n", __FILE__, __LINE__);

        test_next_gen_taam(arguments[0], arguments[1]);
        return 0;

        if (arguments.size() < 3)
            on_error::throwException("expected structure file, bonds file and neighbours range\n", __FILE__, __LINE__);

        testAsuWithNeighbours(
            arguments[0], arguments[1], stoi(arguments[2]));

        return 0;

        if (arguments.size() < 2)
            on_error::throwException("expected structure and hkl file\n", __FILE__, __LINE__);

        test_taam_new_engine(arguments[0], arguments[1]);

        return 0;

        if (arguments.size() != 1)
            on_error::throwException("expected config file for mix_tsc\n", __FILE__, __LINE__);
        mix_tsc(arguments[0]);
        return 0;


        if (arguments.size() != 1)
            on_error::throwException("expected structure file\n", __FILE__, __LINE__);

        adp_transformations(arguments[0]);
        return 0;

        if (arguments.size() < 2)
            on_error::throwException("expected structure and hkl file\n", __FILE__, __LINE__);

        test_taam_parallel(arguments[0], arguments[1]);
        return 0;


        if (arguments.size() != 1)
            on_error::throwException("expected structure file\n", __FILE__, __LINE__);

        symm_elements(arguments[0]);

        return 0;

        if (arguments.size() < 2)
            on_error::throwException("expected res and pdb\n", __FILE__, __LINE__);

        extended_res_with_pdb(arguments[0], arguments[1]);
        return 0;

        if (arguments.size() != 1)
            on_error::throwException("expected structure file\n", __FILE__, __LINE__);

        ordered_connected_to_disordered(arguments[0]);
        return 0;

        if (arguments.size() < 2)
            on_error::throwException("expected res and pdb\n", __FILE__, __LINE__);

        prepare_taam_disorder_test(arguments[0], arguments[1]);
        return 0; 

        if (arguments.size() < 2)
            on_error::throwException("expected structure file and pydiscamb result file\n", __FILE__, __LINE__);

        compare_with_pydiscamb(arguments[0], arguments[1]);
        return 0;


        if (arguments.size() < 2)
            on_error::throwException("expected structure and hkl file\n", __FILE__, __LINE__);

        calc_sf(arguments[0], arguments[1]);
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected EDFLIB file\n", __FILE__, __LINE__);

        process_ecp_code(arguments[0]);
        return 0;

        if (arguments.size() < 1)
            on_error::throwException("expected xyz file\n", __FILE__, __LINE__);
        test_connectivity2(arguments[0]);
        return 0;

        

        if (arguments.size() < 2)
            on_error::throwException("expected input matts file and name for cleaned output\n", __FILE__, __LINE__);
        clean_matts(arguments[0], arguments[1]);
        return 0;

        if (arguments.size() < 2)
            on_error::throwException("expected at least 2 structure files\n", __FILE__, __LINE__);
        compare_adps(arguments);

        map<int, int> formula;
        basic_chemistry_utilities::string2formula("CaBC6Si4H6O12BB", formula);

        return 0;

        atom_typing_next_gen();
        return 0;

        if (argc != 2)
            on_error::throwException("expected structure file \n", __FILE__, __LINE__);
        test_taam_typing(argv[1]);
        return 0;

        if (argc != 2)
            on_error::throwException("expected json structure file \n", __FILE__, __LINE__);

        json2mol(argv[1]);
        return 0;


        test_connectivity_algorithm();
        return 0;

        optional<vector<char> > word;
        vector<char> v;
        word = vector<char>();
        word->push_back('a');
        word->push_back('b');
        word->push_back('c');
        v = word.value();
        for (char c : v)
            cout << c;
        return 0;

        u_aniso_along_line();
        //u_iso_along_line();
        return 0;

        pydiscamb_timing();
        return 0;

        if (argc != 3)
            on_error::throwException("expected structure file and hkl file\n", __FILE__, __LINE__);

        test_derivatives(argv[1], argv[2]);
        return 0;

        if (argc != 3)
            on_error::throwException("expected structure file and hkl file\n", __FILE__, __LINE__);

        //compare_derivatives(argv[1], argv[2]);
        //return 0;

        ucContentAtomOrder(argv[1]);
        return 0;

        atomTypesDisorder();
        return 0;

        frozen_lcs();
        return 0;

        get_representatives();
        return 0;

        test_atom_position();
        return 0;

        test_neighbour();
        return 0;

        test_anomalous(argv[1]);
        if (argc != 2)
            on_error::throwException("expected structure file an an argument\n", __FILE__, __LINE__);

        return 0;

        //vector<string> arguments, options;
        parse_cmd::get_args_and_options(argc, argv, arguments, options);
        
        if (arguments.size() != 2)
            on_error::throwException("expected structure file, hkl indices file and optionally -n - for new version calculation\n", __FILE__, __LINE__);
        
        bool onlyNew = parse_cmd::hasOption(options, "-n");
        bool sf_and_sfAndDf = !parse_cmd::hasOption(options, "-d");
        bool anomalous = parse_cmd::hasOption(options, "-a");
        
        taam_parallel(argv[1], argv[2], onlyNew, sf_and_sfAndDf, anomalous);

#ifdef _MSC_VER
        _CrtSetReportMode(_CRT_WARN, _CRTDBG_MODE_DEBUG);
        _CrtDumpMemoryLeaks();
#endif
        return 0;


        check_args(argc, argv, 3, { "structure file", "indices file", "json file"});
        make_hkl(argv[1], argv[2], argc > 3 ? argv[3] : "");
        return 0;

        check_args(argc, argv, 2, { "fcf file", "structure file" });
        compare_olex_taam(argv[1], argv[2]);
        return 0;

        check_args(argc, argv, 2, { "hkl indices", "n sets" });
        sort_split_hkl(argv[1], atoi(argv[2]));
        return 0;

        
        cout << sum_to_n<0>() << endl;
        cout << sum_to_n<1>() << endl;
        cout << sum_to_n<2>() << endl;
        cout << sum_to_n<3>() << endl;
        cout << sum_to_n<4>() << endl;

        return 0;

        point_group_test();
        return 0;

        //test();
        //return 0;

        string commandLineArgsInfo =
            "(1) structure file\n" 
            "(2) substructure files as file1,file2,.. \n" 
            "(3) json file for TAAM multiordered\n" 
            "(4) json file for TAAM disordered\n" 
            "(5) json file for TAAM regular\n" 
            "(6) optionally json files for model defined in the file as file1,file2,..\n";
        if (argc < 6)
            on_error::throwException("expected arguments:\n" + commandLineArgsInfo, __FILE__, __LINE__);

        int nSubstructureFiles = argc - 5;

        string strucureFile = argv[1];
        string substructureFileList = argv[2];
        vector<string> substructureFiles;
        string_utilities::split(substructureFileList, substructureFiles, ',');
        string jsonFile_taam_multiordered = argv[3];
        string jsonFile_taam_disordered = argv[4];
        string jsonFile_taam_regular = argv[5];
        vector<string> aspherFiles;

        if (argc == 7)
        {
            string aspherFilesList = argv[6];
            string_utilities::split(aspherFilesList, aspherFiles, ',');
        }

        sf_taam_disorder(
            strucureFile,
            substructureFiles,
            jsonFile_taam_multiordered,
            jsonFile_taam_disordered,
            jsonFile_taam_regular,
            aspherFiles);
        return 0;

        test_json();
        return 0;

        check_args(argc, argv, 3, { "structure file", "fragments file or -ordered", "bank file" });
        string arg2 = argv[2];
        if (arg2 == "-ordered")
            type_assign_order(argv[1], argv[3]);
        else
            type_assign_disorder(argv[1], argv[2], argv[3]);
        return 0;


        //convert_sph_harmonics_test();
        //return 0;

        copy_compare();
        return 0;

        printFractional(argv[1], argv[2]);
        return 0;

        iam_sf_calculator_new_implementation(argv[1], argv[2]);
        return 0;


        sf_calculator_new_implementation(argv[1], argv[2]);
        return 0;
        
        form_factors_calculation_time(argv[1], argv[2]);
        return 0;

        derivatives(argv[1], argv[2]);
        return 0;


        check_line(argc, argv);
        return 0;

        testAdpCalc();
        return 0;

        sort_hkl(argv[1]);
        return 0;

        calc_sf(argv[1], argv[2]);
        return 0;

        if (argc != 3)
        {
            cout << "expected 3 arguments:\n"
                " (1) structure file or fcf or cctbx_sf\n"
                " (2) fcf or cctbx_sf file\n"
                " or\n"
                " (1) tsc file\n"
                " (2) structure file\n";
            exit(0);
        }
        compare_sf(argv[1], argv[2]);
        return 0;




        tsc_differences(argv[1], argv[2]);
        return 0;
        
        string structFile = "";
        if (argc == 2)
            structFile = argv[1];
        test_connectivity(structFile);
        return 0;

        test_int_floor();
        return 0;

        check_args(argc, argv, 2, { "structure file", "bank file path" });
        testTypeAssignemntLog(argv[1], argv[2]);
        return 0;

        check_args(argc, argv, 2, { "structure file", "bank file path"});
        Crystal crystal;
        structure_io::read_structure(argv[1], crystal);
        TAAM_types(crystal, argv[2]);
        return 0;

        check_args(argc, argv, 1, { "structure file" });
        nGaussian(argv[1]);
        return 0;
        compare_sf_taam_qm(argc, argv);
        return 0;
        test_taam_disorder(argc, argv);

    }
    catch (exception & e)
    {
        cout << e.what() << endl;
    }
}

