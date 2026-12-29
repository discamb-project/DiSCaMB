#pragma once
#include "discamb/Scattering/SfCalculator.h"
#include "discamb/AtomTyping/AtomType.h"
#include "discamb/AtomTyping/StructureWithDescriptors.h"
#include "discamb/Scattering/AtomTypeHC_Parameters.h"
#include "discamb/HC_Model/HC_ModelParameters.h"
#include "discamb/HC_Model/SlaterOrbitalWfnData.h"
#include "discamb/Scattering/CombinedStructureFactorCalculator.h"
#include "discamb/CrystalStructure/AtomInCrystalID.h"
#include "discamb/AtomTyping/LocalCoordinateSystem.h"

#include <functional>
#include <memory>

namespace discamb {

    /**
    * \addtogroup Scattering Scattering
    * @{
    */


    class HcAtomBankStructureFactorCalculator : public SfCalculator
    {
        // indices of atoms for which there were no data in Clementi-Roetti dataset
        std::vector<int> mIamAtoms;
        std::shared_ptr<SfCalculator> mHcCalculator, mIamCalculator;
        std::shared_ptr<CombinedStructureFactorCalculator> mCalculator;
        //
        // One calculator per thread for calculateFormFactors(hkls, ...). Each holds
        // the whole model, so they are made only when that function needs them.
        mutable std::vector<std::shared_ptr<CombinedStructureFactorCalculator> > mCalculators;
        std::function<std::shared_ptr<CombinedStructureFactorCalculator>()> mMakeCalculator;
        // Atoms from the last update(), for the calculators made after it
        std::vector<AtomInCrystal> mUpdatedAtoms;
        int mN_Threads = 1;
        double mTotalCharge = 0.0;
        std::vector<std::pair<std::string, std::string> > mModelInfo;
        std::string mAlgorithm = "standard";
        std::string mEngine = "CPU";
        //std::string mAssignmentInfo;
    public:
        /**
        if assignemntInfoFile is empty the assignment info is not printed
        if structureWithDescriptors is not empty, the atom types are assigned based 
        on the descriptors and not on the atomic numbers and positions
        structureDescriptorsNonAsymmetricUnitAtoms - first N atoms in structureWithDescriptors
        should correspond to atoms in crystal asymmetric unit, 
        the remaining ones should be included in this list in the same order as in structureWithDescriptors
        */
        HcAtomBankStructureFactorCalculator(
            const Crystal &crystal,
            const std::vector<AtomType> &atomTypes,
            const std::vector<AtomTypeHC_Parameters> &parameters,
            SlaterOrbitalWfnData::WfnDataBank slaterWavefunctionsDatabankId,
            bool electronScattering = false,
            const DescriptorsSettings &settings= DescriptorsSettings(),
            const std::string &assignemntInfoFile = std::string(),
            const std::string &assignmentCsvFile = std::string(),
            const std::string& parametersInfoFile = std::string(),
            const std::string& multipolarCif = std::string(),
            int nThreads = 1,
            double unitCellCharge = 0,
            bool scaleToMatchCharge = true,
            const std::string& iamTable = std::string(),
            bool iamElectronScattering = false,
            bool frozen_lcs = false,
            const std::string &algorithm = "standard",
            bool def_val_symm = false,
            const std::string &engine = "CPU",
            const StructureWithDescriptors& structureWithDescriptors = StructureWithDescriptors(),
            const std::vector<AtomInCrystalID>& structureDescriptorsNonAsymmetricUnitAtoms = std::vector<AtomInCrystalID>(),
            const std::vector<int>& predefinedTypeID = std::vector<int>(), 
            const std::vector<LocalCoordinateSystem<AtomInCrystalID> >& predefinedLcs = std::vector<LocalCoordinateSystem<AtomInCrystalID> >());
        
        HcAtomBankStructureFactorCalculator(const Crystal &crystal, const nlohmann::json &data);

        HcAtomBankStructureFactorCalculator(
            const Crystal& crystal,
            const nlohmann::json& data,
            const std::string & bankString/*,
            std::string &assignemntInfo,
            bool generateAssignementInfo*/);

        virtual void getModelInformation(std::vector<std::pair<std::string, std::string> >& modelInfo) const;

        void set(const Crystal& crystal,
            const nlohmann::json& data,
            const std::string& bankString/*,
            bool generateAssignementInfo=false*/);


        void set(
            const Crystal &crystal,
            const std::vector<AtomType> &atomTypes,
            const std::vector<AtomTypeHC_Parameters> &parameters,
            SlaterOrbitalWfnData::WfnDataBank slaterWavefunctionsDatabankId,
            bool electronScattering = false,
            const DescriptorsSettings &settings = DescriptorsSettings(),
            const std::string &assignemntInfoFile = std::string(),
            const std::string &assignmentCsvFile = std::string(),
            const std::string& parametersInfoFile = std::string(),
            const std::string& multipolarCif = std::string(),
            int nThreads = 1,
            double unitCellCharge = 0,
            bool scaleToMatchCharge = true,
            const std::string& iamTable = std::string(),
            bool iamElectronScattering = false,
            bool frozen_lcs = false,
            const std::string& algorithm = "standard",
            bool def_val_symm = false,
            const std::string& engine = "CPU",
            const StructureWithDescriptors& structureWithDescriptors = StructureWithDescriptors(),
            const std::vector<AtomInCrystalID>& structureDescriptorsNonAsymmetricUnitAtoms = std::vector<AtomInCrystalID>(),
            const std::vector<int>& predefinedTypeID = std::vector<int>(),
            const std::vector<LocalCoordinateSystem<AtomInCrystalID> >& predefinedLcs = std::vector<LocalCoordinateSystem<AtomInCrystalID> >()            /*,
            bool generateAssignmentInfo = false*/);
        

        virtual ~HcAtomBankStructureFactorCalculator();
        virtual void setAnomalous(const std::vector<std::complex<double> > & anomalous);
        virtual void setN_threads(int n) override;
        virtual Crystal const& getCrystal() const { return mHcCalculator->getCrystal(); };
        virtual void calculateStructureFactorsAndDerivatives(
            const std::vector<AtomInCrystal> &atoms,
            const std::vector<Vector3i> &hkl,
            std::vector<std::complex<double> > &f,
            std::vector<TargetFunctionAtomicParamDerivatives> &dTarget_dparam,
            const std::vector<std::complex<double> > &dTarget_df,
            const std::vector<bool> &countAtomContribution);

        virtual void calculateStructureFactorsAndDerivatives(
            const std::vector<AtomInCrystal>& atoms,
            const std::vector<Vector3i>& hkl,
            std::vector<std::complex<double> >& f,
            std::vector<TargetFunctionAtomicParamDerivatives>& dTarget_dparam,
            const std::vector<std::complex<double> >& dTarget_df,
            const std::vector<bool>& countAtomContribution,
            const DerivativesSelector& selector);


        virtual void calculateStructureFactors(
            const std::vector<AtomInCrystal> &atoms,
            const std::vector<Vector3i> &hkl,
            std::vector<std::complex<double> > &f,
            const std::vector<bool> &countAtomContribution);

        virtual void update(const std::vector<AtomInCrystal> &atoms);

        virtual void calculateStructureFactorsAndDerivatives(
            const Vector3i &hkl,
            std::complex<double> &scatteringFactor,
            discamb::SfDerivativesAtHkl &derivatives,
            const std::vector<bool> &countAtomContribution);


		virtual void calculateFormFactors(const Vector3i& hkl, std::vector<std::complex<double> >& formFactors, const std::vector<bool>& includeAtom) const;
        virtual void calculateFormFactors(const std::vector<Vector3i>& hkl, std::vector< std::vector<std::complex<double> > >& formFactors, const std::vector<bool>& includeAtom) const;
        virtual void calculateFormFactorsCart(const Vector3d& hkl, std::vector<std::complex<double> >& formFactors, const std::vector<bool>& includeAtom) const;
        //virtual void calculateFormFactors(const std::vector<Vector3d>& hkl, std::vector< std::vector<std::complex<double> > >& formFactors, const std::vector<bool>& includeAtom) const;
        virtual std::string name() const { return std::string("MATTS"); }

    private:
        HC_ModelParameters mHcParameters;

        void printAssignedMultipolarParameters(
            const std::string& fName, 
            const Crystal& crystal,
            const std::vector < LocalCoordinateSystem<AtomInCrystalID> > &lcs,
            const std::vector<AtomType>& atomTypes, 
            const std::vector<AtomTypeHC_Parameters>& bankParameters, 
            const HC_ModelParameters &multipoleModelPalameters,
            const std::vector<int> &assignedTypeIdx);

        //void printHcParameters(std::ofstream &out, const AtomTypeHC_Parameters& bankParameters);
        void printHcParameters(std::ofstream& out, const HC_ModelParameters& multipoleModelPalameters, int atomIdx);
    };
    /** @}*/
}