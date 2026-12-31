#include "WfnCalc.h"
#include "ChooseStructures.h"

#include "discamb/BasicUtilities/on_error.h"
#include "discamb/BasicUtilities/string_utilities.h"
#include "discamb/BasicUtilities/Timer.h"
#include "discamb/IO/mol2_io.h"
#include "discamb/QuantumChemistry/WaveFunctionDataGeneratorRunner.h"
#include "discamb/StructuralProperties/structural_properties.h"

#include <fstream>
#include <iostream>
#include <memory>

using namespace std;
using namespace discamb;

WfnCalc::WfnCalc()
{

}

WfnCalc::~WfnCalc()
{
}

void WfnCalc::set() 
{

    nlohmann::json data;
    readSettings(data);

    mQmSettings.set(data);

    mQmProgram = data.value("qm program", mQmProgram);

    mChargeSpinHintFile = data.value("charge spin hint file", mChargeSpinHintFile);

    mOnlyCheckSpin = data.value("only check spin", mOnlyCheckSpin);

    // the quantum chemistry program is not needed for checking spin
    if (!mOnlyCheckSpin)
    {
        mRunner = shared_ptr<WaveFunctionDataGeneratorRunner>(WaveFunctionDataGeneratorRunner::create(mQmProgram));
        mRunner->set(data);
    }

    mHardware.set(data);


    if(data.contains("max time minutes"))
        mMaxTimeMinutes = data["max time minutes"].get<int>();

    ChooseStructures::readChosenMol(mStructureName, mMolIdxInStructure);

    //    std::vector<std::string>&structureName,
    //    std::vector<int>&mol_idx)

    //input.open("chosen_mol");
    //vector<string> words;
    //string line;
    //do 
    //{
    //    getline(input, line);
    //    string_utilities::split(line, words);
    //    if (words.size() > 2)
    //    {
    //        mStructureName.push_back(words[0]);
    //        mMolIdxInStructure.push_back(stoi(words[1]));
    //    }
    //}
    //while (!words.empty());
    //input.close();

}
void WfnCalc::readChargeSpinHint(
    const std::string& filename,
    std::map<std::pair<std::string, int>, std::pair<int, int> >& chargeSpinHint)
{
    chargeSpinHint.clear();
    ifstream input(filename);
    if (!input.is_open())
        on_error::throwException("cannot read file " + filename, __FILE__, __LINE__);
    std::string line;
    while (std::getline(input, line))
    {
        std::vector<std::string> words;
        string_utilities::split(line, words);
        if (words.size() == 4)
        {
            chargeSpinHint[std::make_pair(words[0], std::stoi(words[1]))] = std::make_pair(std::stoi(words[2]), std::stoi(words[3]));
        }
    }
    input.close();
}

void WfnCalc::setQmSystem(
    int idx,
    const std::filesystem::path& molDir,
    const std::map<std::pair<std::string, int>, std::pair<int, int> >& chargeSpinHint,
    discamb::QmSystem& qmSystem)
    const
{
    string mol2FileName = (molDir / (mStructureName[idx] + ".mol2")).string();
    mol2_io::Mol2Data data;
    mol2_io::read(mol2FileName, data);

    vector<int> z;
    int charge = 0;

    mol2_io::atomicNumbers(data, z);
    qmSystem.atomicNumbers.clear();
    qmSystem.positions.clear();

    for (int j = 0; j < data.atomId.size(); j++)
        if (data.substructureIdx[j] == mMolIdxInStructure[idx])
        {
            qmSystem.atomicNumbers.push_back(z[j]);
            qmSystem.positions.push_back(data.atomPosition[j]);

            charge += data.atomicCharge[j];
        }

    structural_properties::normalizeXhBondLengths(qmSystem.positions, qmSystem.atomicNumbers);

    auto hint = chargeSpinHint.find(make_pair(mStructureName[idx], mMolIdxInStructure[idx]));
    if (hint != chargeSpinHint.end())
    {
        qmSystem.charge = hint->second.first;
        qmSystem.spin_multilicity = hint->second.second;
    }
    else
    {
        qmSystem.charge = charge;
        qmSystem.spin_multilicity = 1;
    }
}

bool WfnCalc::spinCompatible(
    int nElectrons,
    int spinMultiplicity)
{
    int nUnpaired = spinMultiplicity - 1;
    return nElectrons > 0 && nUnpaired >= 0 && nUnpaired <= nElectrons && (nElectrons - nUnpaired) % 2 == 0;
}

void WfnCalc::checkSpin(
    const std::map<std::pair<std::string, int>, std::pair<int, int> >& chargeSpinHint)
    const
{
    const string fileName = "spin_check.txt";
    ofstream out(fileName);
    if (!out.good())
        on_error::throwException("cannot write to file '" + fileName + "'", __FILE__, __LINE__);

    out << "# systems with incompatible charge and spin multiplicity\n"
        << "# structure, molecule index, charge, spin multiplicity, number of electrons\n";

    int nIncompatible = 0;
    QmSystem qmSystem;
    for (int i = 0; i < mStructureName.size(); i++)
    {
        setQmSystem(i, "chosen_mol_dir", chargeSpinHint, qmSystem);

        int nElectrons = -qmSystem.charge;
        for (int z : qmSystem.atomicNumbers)
            nElectrons += z;

        if (!spinCompatible(nElectrons, qmSystem.spin_multilicity))
        {
            nIncompatible++;
            out << mStructureName[i] << " " << mMolIdxInStructure[i] << " " << qmSystem.charge << " "
                << qmSystem.spin_multilicity << " " << nElectrons << "\n";
        }
    }
    out.close();

    cout << "charge and spin multiplicity checked for " << mStructureName.size() << " systems, "
         << nIncompatible << " incompatible, see " << fileName << "\n";
}

void WfnCalc::run()
{
    map< pair<string, int>, pair<int, int> > chargeSpinHint;
    if (mChargeSpinHintFile != "")
        readChargeSpinHint(mChargeSpinHintFile, chargeSpinHint);

    if (mOnlyCheckSpin)
    {
        checkSpin(chargeSpinHint);
        return;
    }

    WallClockTimer timer;
    timer.start();
    WaveFunctionCalculationData wfnData;
    wfnData.hardware = mHardware;
    wfnData.qmSettings = mQmSettings;
    

    filesystem::path initialPath = filesystem::current_path();
    filesystem::path calcFolder = filesystem::current_path() / "wfnCalc";
    filesystem::create_directory(calcFolder);
    filesystem::current_path(calcFolder);
    vector<string> failedCalc;

    int nPrecalculated = 0;
    int nCalculated = 0;
    bool timebreak = false;
    for (int i = 0; i < mStructureName.size(); i++)
    {
        wfnData.jobName = mStructureName[i] + "_" + to_string(mMolIdxInStructure[i]);
        
        if (filesystem::exists(filesystem::path(wfnData.jobName + ".wfx")))
        {
            nPrecalculated++;
            continue;
        }

        if(filesystem::exists(filesystem::path("stop_wfn_calc")))
            break;

        setQmSystem(i, "../chosen_mol_dir", chargeSpinHint, wfnData.qmSystem);

        string fileName = wfnData.jobName + ".inp";
        if (!mRunner->run(wfnData))
        {
            failedCalc.push_back(wfnData.jobName);
            ofstream failedJobsFile(initialPath / "failed_jobs.txt", ios::app);
            failedJobsFile << wfnData.jobName << "\n";
        }
        else
            nCalculated++;

        if (timer.elapsedTime() > mMaxTimeMinutes * 60000.0)
        {
            cout << "time " << timer.elapsedTime() / 60000 << " minutes, calculations terminated\n";
            timebreak = true;
            break;
        }
    }
    filesystem::current_path(initialPath);

    ofstream out("wfn_calc.log");
    if (mStructureName.empty())
        out << "no systems for wfn calculations\n";
    else
    {
        if(timebreak)
            out << "time limit reached, calculations terminated\n";

        out << "run calculations for " << mStructureName.size() << " systems\n";
        out << nPrecalculated << " systems already had wfn file\n";
        out << nCalculated << " systems calculated\n";
        out << failedCalc.size() << " systems failed\n";
        out << mStructureName.size() - nPrecalculated - nCalculated - failedCalc.size() << " remaining systems not calculated\n";

        if (failedCalc.empty())
            out << "all calculations terminated normally\n";
        else
        {
            out << failedCalc.size() << " calculations not finished succesfully:\n";
            for (string& s : failedCalc)
                out << s << "\n";
        }
    }
    out.close();

}
