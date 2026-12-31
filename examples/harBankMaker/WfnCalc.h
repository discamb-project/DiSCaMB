#include "Program.h"
#include "discamb/QuantumChemistry/WaveFunctionDataGeneratorRunner.h"



#include <filesystem>
#include <vector>
#include <string>
#include <map>
#include <memory>
#include <limits>

class WfnCalc : public Program
{
public:
    WfnCalc();
    virtual ~WfnCalc();
    virtual void set();
    virtual void run();
    static void readChargeSpinHint(const std::string& filename, std::map<std::pair<std::string, int>, std::pair<int, int> >& chargeSpinHint);
private:
    discamb::QmSettings mQmSettings;
    std::vector<std::string> mStructureName;
    
    std::string mChargeSpinHintFile;
    std::vector<int> mMolIdxInStructure;
    std::string mQmProgram = std::string("orca");
    discamb::HardwareResources mHardware;
    std::shared_ptr<discamb::WaveFunctionDataGeneratorRunner> mRunner;
    int mMaxTimeMinutes = std::numeric_limits<int>::max();
    // if true ("only check spin" in settings.json) wave functions are not calculated, only compatibility
    // of charge and spin multiplicity is checked, incompatible systems are listed in spin_check.txt
    bool mOnlyCheckSpin = false;

    // sets atoms, charge and spin multiplicity of the idx-th chosen molecule
    void setQmSystem(
        int idx,
        const std::filesystem::path& molDir,
        const std::map<std::pair<std::string, int>, std::pair<int, int> >& chargeSpinHint,
        discamb::QmSystem& qmSystem) const;
    static bool spinCompatible(int nElectrons, int spinMultiplicity);
    void checkSpin(const std::map<std::pair<std::string, int>, std::pair<int, int> >& chargeSpinHint) const;
};

