#include "discamb/Scattering/StockholderAtomBankFormFactorCalculationManager.h"

#include "discamb/discamb_config.h"
#include "discamb/BasicUtilities/on_error.h"
#include "discamb/BasicUtilities/constants.h"
#include "discamb/IO/atom_type_io.h"
#include "discamb/IO/tham_io.h"
#include "discamb/MathUtilities/radial_grid.h"
#include "discamb/MathUtilities/lebedev_laikov.h"
#include "discamb/MathUtilities/math_utilities.h"
#include "discamb/MathUtilities/real_spherical_harmonics.h"
#include "discamb/Scattering/scattering_utilities.h"
#include "discamb/CrystalStructure/crystal_structure_utilities.h"



#include <set>
#include <cmath>
#include <fstream>
#include <omp.h>

using namespace std;

namespace discamb {

    StockholderAtomBankFormFactorCalculationManager::StockholderAtomBankFormFactorCalculationManager(
        const Crystal& crystal,
        const std::string& bankFileName,
        int nThreadas,
        bool useSphericalHarmonicsExpansion,
        bool zerosForMissingAtomTypes,
        const std::string& bankDataFileName,
        bool freezeLcs)
    {
        mFreezeLcs = freezeLcs;
        mUseGaussianDensity = !bankDataFileName.empty();
        mUseSphericalHarmonicsExpansion = useSphericalHarmonicsExpansion && !mUseGaussianDensity;
        mZerosForMissingAtomTypes = zerosForMissingAtomTypes;
#ifndef HAS_SPH_BESSEL
        if (mUseSphericalHarmonicsExpansion)
            on_error::throwException("this compilation does not support multipole expansion for HAR", __FILE__, __LINE__);
#endif


        mN_Threads = nThreadas;
        mCrystal = crystal;
        crystal_structure_utilities::atomicNumbers(crystal, mAtomicNumber);

        mReciprocalLatticeUnitCell.set(crystal.unitCell);

        // read bank
        vector<AtomType> types;
        DescriptorsSettings descriptorsSettings;
        atom_type_io::readAtomTypes(bankFileName, types, descriptorsSettings);

        // assign atom types
        CrystalAtomTypeAssigner assigner;
        //vector<int> typeIdx;
        vector<LocalCoordinateSystem<AtomInCrystalID> > lcs;
        assigner.setAtomTypes(types);
        assigner.setDescriptorsSettings(descriptorsSettings);
        assigner.assign(crystal, mTypeIdx, lcs);

        if (mZerosForMissingAtomTypes)
        {
            mMissingAtomTypes.resize(mTypeIdx.size(), false);
            for (int i = 0; i < mTypeIdx.size(); i++)
            {
                if (mTypeIdx[i] < 0)
                    mMissingAtomTypes[i] = true;
            }
        }
        
        if (*std::min_element(mTypeIdx.begin(), mTypeIdx.end()) < 0 && !mZerosForMissingAtomTypes)
            on_error::throwException("THAM implementation works only if all atoms have atom type assigned, which is not the case", __FILE__, __LINE__);

        int atomIdx, nAtoms = mTypeIdx.size();
        mLcsCalculators.resize(nAtoms);
        for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
            if (mTypeIdx[atomIdx] >= 0) // no valid LCS for atoms without assigned type
                mLcsCalculators[atomIdx].set(lcs[atomIdx], crystal);
        updateLcsMatrices();

        if (mUseGaussianDensity)
        {
            setGaussianDensity(types, bankDataFileName);
            return;
        }

        //

        mTypeElectronDensities.resize(types.size());
        mElementIntegationGrid.resize(120);
        mElementGridWeight.resize(120);

        mRadialIntegrationWeights.resize(120);
        mR2RW.resize(120);
        mRadialGrid.resize(120);

        // + mutable std::vector<std::vector <double> > mRadialIntegrationMultiplier_t;
        // + mutable std::vector < std::map<int, std::vector< std::vector <double> > > > mRadialIntegrationMultipliers_t;
        //mutable std::vector < std::vector <double> > mAuxRadial_t;


        // read atom type electron densities

        std::set<int> uniqueTypeIds(mTypeIdx.begin(), mTypeIdx.end());
        // atoms without assigned type have type index -1, there is no electron density for them
        uniqueTypeIds.erase(-1);
        if (uniqueTypeIds.empty())
            on_error::throwException("no atom has atom type assigned", __FILE__, __LINE__);


        for (int uniqueTypeIdx : uniqueTypeIds)
        {
            std::string fileName = tham_io::typeId2FileName(types[uniqueTypeIdx].id);
        
            int angularGridSize, radialGridSize, atomicNumber;
            tham_io::readAtomTypeElectronDensity(fileName, mTypeElectronDensities[uniqueTypeIdx],
                mIntegrationGrid.angularGridSize, mIntegrationGrid.radialGridSize, atomicNumber);
        }

        //

        if (mUseSphericalHarmonicsExpansion)
        {

            mRadialIntegrationMultiplier.resize(mIntegrationGrid.radialGridSize);
            mRadialIntegrationMultiplier_t.resize(mN_Threads, vector<double>(mIntegrationGrid.radialGridSize));
            mUniqueAtomicNumbers.insert(mAtomicNumber.begin(), mAtomicNumber.end());
            for (int z : mUniqueAtomicNumbers)
                mRadialIntegrationMultipliers[z].assign(8, vector<double>(mIntegrationGrid.radialGridSize));
            mRadialIntegrationMultipliers_t.resize(mN_Threads, mRadialIntegrationMultipliers);

            mAuxRadial_1.resize(mIntegrationGrid.radialGridSize);
            mAuxRadial_2.resize(mIntegrationGrid.radialGridSize);
            mAuxRadial_3.resize(mIntegrationGrid.radialGridSize);
            mAuxRadial_4.resize(mIntegrationGrid.radialGridSize);
            mAuxRadial_5.resize(mIntegrationGrid.radialGridSize);
            mAuxRadial_t.resize(mN_Threads, vector<double>(mIntegrationGrid.radialGridSize));
            //

            lebedev_laikov::get_grid(mIntegrationGrid.angularGridSize, mAngularGrid, mAngularWeights);

            std::set<int> uniqueAtomicNumbers(mAtomicNumber.begin(), mAtomicNumber.end());
            for (int z : uniqueAtomicNumbers)
            {
                radial_grid::mura_knowles(z, mIntegrationGrid.radialGridSize,
                    mRadialGrid[z], mRadialIntegrationWeights[z]);


                int gridSize = mIntegrationGrid.angularGridSize * mIntegrationGrid.radialGridSize;
                mElementGridWeight[z].resize(gridSize);
                mElementIntegationGrid[z].resize(gridSize);
                mR2RW[z].resize(mIntegrationGrid.radialGridSize);

                int idx = 0;

                for (int angularIdx = 0; angularIdx < mIntegrationGrid.angularGridSize; angularIdx++)
                    for (int radialIdx = 0; radialIdx < mIntegrationGrid.radialGridSize; radialIdx++)
                    {
                        mElementIntegationGrid[z][idx] = mRadialGrid[z][radialIdx] * mAngularGrid[angularIdx];
                        mElementGridWeight[z][idx] = mRadialIntegrationWeights[z][radialIdx] * mAngularWeights[angularIdx] * 4 * M_PI * mRadialGrid[z][radialIdx] * mRadialGrid[z][radialIdx];
                        idx++;
                    }
                for (int radialIdx = 0; radialIdx < mIntegrationGrid.radialGridSize; radialIdx++)
                    mR2RW[z][radialIdx] = mRadialIntegrationWeights[z][radialIdx] * mRadialGrid[z][radialIdx] * mRadialGrid[z][radialIdx];
            }
            setSphericalHarmonicsExpansionData();
        }
        else
        {

            lebedev_laikov::get_grid(mIntegrationGrid.angularGridSize, mAngularGrid, mAngularWeights);

            std::set<int> uniqueAtomicNumbers(mAtomicNumber.begin(), mAtomicNumber.end());
            for (int z : uniqueAtomicNumbers)
            {
                radial_grid::mura_knowles(z, mIntegrationGrid.radialGridSize,
                    mRadialGrid[z], mRadialIntegrationWeights[z]);


                int gridSize = mIntegrationGrid.angularGridSize * mIntegrationGrid.radialGridSize;
                mElementGridWeight[z].resize(gridSize);
                mElementIntegationGrid[z].resize(gridSize);
                mR2RW[z].resize(mIntegrationGrid.radialGridSize);

                int idx = 0;

                for (int angularIdx = 0; angularIdx < mIntegrationGrid.angularGridSize; angularIdx++)
                    for (int radialIdx = 0; radialIdx < mIntegrationGrid.radialGridSize; radialIdx++)
                    {
                        mElementIntegationGrid[z][idx] = mRadialGrid[z][radialIdx] * mAngularGrid[angularIdx];
                        mElementGridWeight[z][idx] = mRadialIntegrationWeights[z][radialIdx] * mAngularWeights[angularIdx] * 4 * M_PI * mRadialGrid[z][radialIdx] * mRadialGrid[z][radialIdx];
                        idx++;
                    }
                for (int radialIdx = 0; radialIdx < mIntegrationGrid.radialGridSize; radialIdx++)
                    mR2RW[z][radialIdx] = mRadialIntegrationWeights[z][radialIdx] * mRadialGrid[z][radialIdx] * mRadialGrid[z][radialIdx];
            }
            

        }
    }

    StockholderAtomBankFormFactorCalculationManager::~StockholderAtomBankFormFactorCalculationManager()
    {
    }

    void StockholderAtomBankFormFactorCalculationManager::setSphericalHarmonicsExpansionData()
    {
        const int angularGridSize = mIntegrationGrid.angularGridSize;
        const int radialGridSize = mIntegrationGrid.radialGridSize;

        vector<vector<double> > sphericalHarmonics(8);
        for (int l = 0; l < 8; l++)
            sphericalHarmonics[l].resize(2 * l + 1);

        mTypeSphericalHarmonicsCoefficients.clear();
        mTypeSphericalHarmonicsCoefficients.resize(mTypeElectronDensities.size());

        for (size_t typeIdx = 0; typeIdx < mTypeElectronDensities.size(); typeIdx++)
        {
            const vector<double>& density = mTypeElectronDensities[typeIdx];
            // density is available only for types of atoms present in the structure
            if (density.empty())
                continue;

            auto& coefficients = mTypeSphericalHarmonicsCoefficients[typeIdx];
            coefficients.resize(8);
            for (int l = 0; l < 8; l++)
                coefficients[l].assign(2 * l + 1, vector<double>(radialGridSize, 0.0));

            for (int angularIdx = 0; angularIdx < angularGridSize; angularIdx++)
            {
                real_spherical_harmonics::getWfnNormalized<7>(mAngularGrid[angularIdx], sphericalHarmonics);
                const double* angularSlice = &density[size_t(angularIdx) * radialGridSize];

                for (int l = 0; l < 8; l++)
                    for (int i = 0; i < 2 * l + 1; i++)
                    {
                        double weight = 4 * M_PI * mAngularWeights[angularIdx] * sphericalHarmonics[l][i];
                        vector<double>& radialFunction = coefficients[l][i];
                        for (int radialIdx = 0; radialIdx < radialGridSize; radialIdx++)
                            radialFunction[radialIdx] += weight * angularSlice[radialIdx];
                    }
            }
        }

        updateSphericalHarmonicsCoefficients();
    }

    void StockholderAtomBankFormFactorCalculationManager::updateSphericalHarmonicsCoefficients()
    {
        const int radialGridSize = mIntegrationGrid.radialGridSize;
        int nAtoms = mAtomicNumber.size();
        SphConverter converter;
        converter.setMaxL(7);
        vector<vector<vector<double> > > conversion;

        mSphericalHarmonicsCoefficients.resize(nAtoms, vector<vector<vector<double> > >(8));

        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            auto& global = mSphericalHarmonicsCoefficients[atomIdx];
            for (int l = 0; l < 8; l++)
                global[l].assign(2 * l + 1, vector<double>(radialGridSize, 0.0));

            // missing atom type - coefficients stay zero, so form factor is zero
            if (mTypeIdx[atomIdx] < 0)
                continue;

            const auto& local = mTypeSphericalHarmonicsCoefficients[mTypeIdx[atomIdx]];
            calculateLocalToGlobalConversion(atomIdx, converter, conversion);

            for (int l = 0; l < 8; l++)
                for (int i = 0; i < 2 * l + 1; i++)
                    for (int j = 0; j < 2 * l + 1; j++)
                    {
                        double c = conversion[l][j][i];
                        for (int radialIdx = 0; radialIdx < radialGridSize; radialIdx++)
                            global[l][i][radialIdx] += c * local[l][j][radialIdx];
                    }
        }
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateLocalToGlobalConversion(
        int atomIdx,
        SphConverter& converter,
        std::vector<std::vector<std::vector<double> > >& conversion)
        const
    {
        // columns of lcs are the directions of the local coordinate system
        const Matrix3d& lcs = mLcsMatrices[atomIdx];
        vector<vector<double> > local(3, vector<double>(3)), global(3, vector<double>(3, 0.0));
        for (int i = 0; i < 3; i++)
        {
            global[i][i] = 1.0;
            for (int j = 0; j < 3; j++)
                local[i][j] = lcs(j, i);
        }
        converter.convert(local, global, conversion);
    }

    void StockholderAtomBankFormFactorCalculationManager::getGrid(
        int angularGridSize,
        int radialGridSize,
        int atomicNumber,
        std::vector<Vector3d>& gridPoints,
        std::vector<double>& gridWeights)
    {
        vector<double> radialGrid, weightsRadial, weightsAngular;
        std::vector<Vector3d> angularGrid;
        radial_grid::mura_knowles(atomicNumber, radialGridSize, radialGrid, weightsRadial);
        lebedev_laikov::get_grid(angularGridSize, angularGrid, weightsAngular);
        
        int gridSize = angularGridSize * radialGridSize;
        gridWeights.resize(gridSize);
        gridPoints.resize(gridSize);

        int idx = 0;

        for (int angularIdx = 0; angularIdx < angularGridSize; angularIdx++)
            for (int radialIdx = 0; radialIdx < radialGridSize; radialIdx++)
            {
                gridPoints[idx] = radialGrid[radialIdx] * angularGrid[angularIdx];
                gridWeights[idx] = weightsRadial[radialIdx] * weightsAngular[angularIdx] * 4 * M_PI * radialGrid[radialIdx] * radialGrid[radialIdx];
                idx++;
            }

    }


    //void StockholderAtomBankFormFactorCalculationManager::readAtomTypeElectronDensity(
    //    const std::string& fName,
    //    std::vector<double>& electronDensity,
    //    int& angularGridSize,
    //    int& radialGridSize,
    //    int& atomicNumber)
    //{
    //    ifstream in(fName);
    //    if (!in.good())
    //        on_error::throwException("cannot read file '" + fName + "'", __FILE__, __LINE__);
    //    string s;
    //    in >> s >> s >> atomicNumber >> s >> s >> angularGridSize >> s >> s >> radialGridSize;
    //    int gridSize = angularGridSize * radialGridSize;
    //    electronDensity.clear();
    //    electronDensity.resize(gridSize);

    //    for (int i = 0; i < gridSize; i++)
    //        in >> electronDensity[i];

    //    in.close();
    //}


    void StockholderAtomBankFormFactorCalculationManager::update(const std::vector<AtomInCrystal>& atoms)
    {
        mCrystal.atoms = atoms;
        if (mFreezeLcs)
            return;

        // orientations of local coordinate systems could change
        updateLcsMatrices();
        if (mUseGaussianDensity)
            updateGaussianAtoms();
        else if (mUseSphericalHarmonicsExpansion)
            updateSphericalHarmonicsCoefficients();
    }

    void StockholderAtomBankFormFactorCalculationManager::updateLcsMatrices()
    {
        mLcsMatrices.resize(mTypeIdx.size());
        for (size_t atomIdx = 0; atomIdx < mTypeIdx.size(); atomIdx++)
            if (mTypeIdx[atomIdx] >= 0)
                mLcsCalculators[atomIdx].calculate(mLcsMatrices[atomIdx], mCrystal);
    }

    void StockholderAtomBankFormFactorCalculationManager::setGaussianDensity(
        const std::vector<AtomType>& types,
        const std::string& bankDataFileName)
    {
        tham_io::readGaussianDensityBank(bankDataFileName, mGaussianDensityBank);

        map<string, int> densities;
        for (int i = 0; i < int(mGaussianDensityBank.types.size()); i++)
            densities[mGaussianDensityBank.types[i].typeId] = i;

        int nAtoms = mTypeIdx.size();
        mGaussianAtoms.assign(nAtoms, GaussianAtom());
        mGaussianBasis.clear();
        mGaussianMaxL = 0;
        mNGaussianAtomTransforms = 0;
        map<int, int> atomicNumberToBasisIdx;

        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            if (mTypeIdx[atomIdx] < 0)
                continue;

            const string& typeId = types[mTypeIdx[atomIdx]].id;
            auto densityIt = densities.find(typeId);
            if (densityIt == densities.end())
                on_error::throwException("no electron density for atom type '" + typeId + "' (atom " + mCrystal.atoms[atomIdx].label +
                    ") in file '" + bankDataFileName + "'", __FILE__, __LINE__);

            GaussianAtom& atom = mGaussianAtoms[atomIdx];
            atom.densityIdx = densityIt->second;

            int z = mGaussianDensityBank.types[atom.densityIdx].atomicNumber;
            int nL = mGaussianDensityBank.basis[z].size();
            atom.firstTransform = mNGaussianAtomTransforms;
            mNGaussianAtomTransforms += nL * nL;

            auto insertion = atomicNumberToBasisIdx.insert({ z, int(mGaussianBasis.size()) });
            atom.basisIdx = insertion.first->second;
            if (!insertion.second)
                continue;

            const auto& basis = mGaussianDensityBank.basis[z];
            int maxL = int(basis.size()) - 1;
            // the highest l available in real_spherical_harmonics
            if (maxL > 7)
                on_error::throwException("too high angular momentum (l = " + to_string(maxL) + ") in file '" + bankDataFileName +
                    "', maximum is 7", __FILE__, __LINE__);
            mGaussianMaxL = max(mGaussianMaxL, maxL);

            TransformedElementBasis transformedBasis;
            transformedBasis.functions.resize(maxL + 1);
            for (int l = 0; l <= maxL; l++)
            {
                transformedBasis.firstFunction.push_back(transformedBasis.nFunctions);
                transformedBasis.nFunctions += basis[l].size();
                for (const auto& f : basis[l])
                {
                    vector<TransformedPrimitive> primitives;
                    for (size_t i = 0; i < f.exponents.size(); i++)
                        primitives.push_back({
                            4 * M_PI * f.radialCoefficients[i] * sqrt(M_PI) / (pow(2.0, l + 2) * pow(f.exponents[i], l + 1.5)),
                            1.0 / (4 * f.exponents[i]) });
                    transformedBasis.functions[l].push_back(primitives);
                }
            }
            mGaussianBasis.push_back(transformedBasis);
        }

        updateGaussianAtoms();
    }

    void StockholderAtomBankFormFactorCalculationManager::updateGaussianAtoms()
    {
        SphConverter converter;
        // SphConverter always sets matrix for l = 1
        converter.setMaxL(max(1, mGaussianMaxL));
        vector<vector<vector<double> > > conversion;

        for (size_t atomIdx = 0; atomIdx < mGaussianAtoms.size(); atomIdx++)
        {
            GaussianAtom& atom = mGaussianAtoms[atomIdx];
            if (atom.basisIdx < 0)
                continue;

            calculateLocalToGlobalConversion(int(atomIdx), converter, conversion);

            atom.coefficients.clear();
            const auto& localCoefficients = mGaussianDensityBank.types[atom.densityIdx].coefficients;
            for (int l = 0; l < int(localCoefficients.size()); l++)
            {
                int n = 2 * l + 1;
                int nFunctions = localCoefficients[l][0].size();
                for (int i = 0; i < n; i++)
                    for (int k = 0; k < nFunctions; k++)
                    {
                        double sum = 0;
                        for (int j = 0; j < n; j++)
                            sum += conversion[l][j][i] * localCoefficients[l][j][k];
                        atom.coefficients.push_back(sum);
                    }
            }
        }
    }

    void StockholderAtomBankFormFactorCalculationManager::initGaussianWorkspace(
        GaussianWorkspace& workspace)
        const
    {
        workspace.transforms.resize(mGaussianBasis.size());
        for (size_t i = 0; i < mGaussianBasis.size(); i++)
            workspace.transforms[i].resize(mGaussianBasis[i].nFunctions);

        workspace.atomTransforms.resize(mNGaussianAtomTransforms);

        workspace.sphericalHarmonics.resize(8);
        for (int l = 0; l < 8; l++)
            workspace.sphericalHarmonics[l].resize(2 * l + 1);

        workspace.hLength = -1;
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateGaussianRadialPart(
        double hLength,
        GaussianWorkspace& workspace,
        const std::vector<bool>& includeAtom)
        const
    {
        workspace.hLength = hLength;

        // exponents in the basis set are in atomic units
        double k = 2 * M_PI * hLength / constants::Angstrom;
        double k2 = k * k;

        for (size_t basisIdx = 0; basisIdx < mGaussianBasis.size(); basisIdx++)
        {
            const TransformedElementBasis& basis = mGaussianBasis[basisIdx];
            double* transform = workspace.transforms[basisIdx].data();
            double kPowL = 1;
            for (const auto& functions : basis.functions)
            {
                for (const auto& primitives : functions)
                {
                    double sum = 0;
                    for (const TransformedPrimitive& primitive : primitives)
                        sum += primitive.multiplier * exp(-primitive.minusExponent * k2);
                    *transform++ = kPowL * sum;
                }
                kPowL *= k;
            }
        }

        for (size_t atomIdx = 0; atomIdx < mGaussianAtoms.size(); atomIdx++)
        {
            const GaussianAtom& atom = mGaussianAtoms[atomIdx];
            if (atom.basisIdx < 0 || !includeAtom[atomIdx])
                continue;
            const TransformedElementBasis& basis = mGaussianBasis[atom.basisIdx];
            const double* coefficients = atom.coefficients.data();
            double* atomTransforms = workspace.atomTransforms.data() + atom.firstTransform;

            for (int l = 0; l < int(basis.functions.size()); l++)
            {
                const double* transform = workspace.transforms[atom.basisIdx].data() + basis.firstFunction[l];
                int nFunctions = basis.functions[l].size();
                for (int i = 0; i < 2 * l + 1; i++)
                {
                    double sum = 0;
                    for (int f = 0; f < nFunctions; f++)
                        sum += coefficients[f] * transform[f];
                    *atomTransforms++ = sum;
                    coefficients += nFunctions;
                }
            }
        }
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateGaussian(
        const Vector3d& hkl,
        std::vector<std::complex<double> >& formFactors,
        const std::vector<bool>& includeAtom,
        GaussianWorkspace& workspace)
        const
    {
        double hLength = sqrt(hkl * hkl);
        // the difference can be larger than numerical noise only if the vectors are not equivalent
        // e.g. when unit cell parameters do not obey symmetry restrictions
        if (workspace.hLength < 0 || fabs(hLength - workspace.hLength) > 1e-10 * hLength)
            calculateGaussianRadialPart(hLength, workspace, includeAtom);

        Vector3d direction(1, 0, 0);
        if (hLength > 0)
            direction = hkl / hLength;
        real_spherical_harmonics::getWfnNormalized<7>(direction, workspace.sphericalHarmonics);

        // form factor = 4 pi sum_l i^l sum_m <j_l>_lm Y_lm

        int nAtoms = mGaussianAtoms.size();
        formFactors.resize(nAtoms);
        for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
        {
            const GaussianAtom& atom = mGaussianAtoms[atomIdx];
            if (atom.basisIdx < 0 || !includeAtom[atomIdx])
            {
                formFactors[atomIdx] = 0.0;
                continue;
            }
            // real and imaginary part
            double parts[2] = { 0, 0 };
            const double* atomTransforms = workspace.atomTransforms.data() + atom.firstTransform;
            int nL = mGaussianBasis[atom.basisIdx].functions.size();
            for (int l = 0; l < nL; l++)
            {
                const double* sphericalHarmonics = workspace.sphericalHarmonics[l].data();
                double sum = 0;
                for (int i = 0; i < 2 * l + 1; i++)
                    sum += *atomTransforms++ * sphericalHarmonics[i];
                parts[l % 2] += (l % 4 < 2 ? sum : -sum);
            }
            formFactors[atomIdx] = complex<double>(parts[0], parts[1]);
        }
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateGaussian(
        const std::vector<Vector3d>& hkl,
        const std::vector<std::vector<int> >& hklSets,
        std::vector<std::vector<std::complex<double> > >& formFactors,
        const std::vector<bool>& includeAtom)
        const
    {
        formFactors.resize(hkl.size());
        int nSets = hklSets.size();

#pragma omp parallel num_threads(mN_Threads)
        {
            GaussianWorkspace workspace;
            initGaussianWorkspace(workspace);

#pragma omp for schedule(dynamic, 16)
            for (int setIdx = 0; setIdx < nSets; setIdx++)
                for (int hklIdx : hklSets[setIdx])
                    calculateGaussian(hkl[hklIdx], formFactors[hklIdx], includeAtom, workspace);
        }
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateCartEqualLength(
        const std::vector <Vector3d>& hkl,
        std::vector < std::vector<std::complex<double> > >& formFactors,
        const std::vector<bool>& includeAtom)
        const
    {
        if (!mUseGaussianDensity)
        {
            AtomicFormFactorCalculationsManager::calculateCartEqualLength(hkl, formFactors, includeAtom);
            return;
        }

        GaussianWorkspace workspace;
        initGaussianWorkspace(workspace);
        for (size_t hklIdx = 0; hklIdx < hkl.size(); hklIdx++)
            calculateGaussian(hkl[hklIdx], formFactors[hklIdx], includeAtom, workspace);
    }

    std::complex<double> StockholderAtomBankFormFactorCalculationManager::calculateFrac(int atomIdx, const Vector3i& hkl) 
        const 
    {
        Vector3d h_cart;
        mReciprocalLatticeUnitCell.fractionalToCartesian(hkl, h_cart);
        return calculateCart(atomIdx, h_cart);
    }
    
    std::complex<double> StockholderAtomBankFormFactorCalculationManager::calculateCart(
        int atomIdx, 
        const Vector3d& hkl) 
        const
    {
        if (mUseGaussianDensity)
        {
            vector<bool> includeAtom(mGaussianAtoms.size(), false);
            includeAtom[atomIdx] = true;
            vector<complex<double> > formFactors;
            calculateCart(hkl, formFactors, includeAtom);
            return formFactors[atomIdx];
        }

        //return calculateCartSphExp(atomIdx, hkl);

        if(mZerosForMissingAtomTypes)
            if(mMissingAtomTypes[atomIdx])
                return complex<double>(0, 0);

        Matrix3d lcs_t = mLcsMatrices[atomIdx];
        lcs_t.transpose();
        Vector3d h_rot = lcs_t * hkl / constants::Angstrom;

        double real = 0;
        double imaginary = 0;
        const vector<Vector3d>& grid = mElementIntegationGrid[mAtomicNumber[atomIdx]];
        const vector<double> &weights = mElementGridWeight[mAtomicNumber[atomIdx]];
        const vector<double>& densities = mTypeElectronDensities[mTypeIdx[atomIdx]];
        double density;
        double m = 2.0 * M_PI;
        for (int i = 0; i < grid.size(); i++)
        {
            //density = exp(-2.0 * grid[i] * grid[i]);
            density = densities[i];
            double d = m * h_rot * grid[i];
            real += cos(d) * weights[i] * density;
            imaginary += sin(d) * weights[i] * density;
            //real += cos(d) * weights[i] * densities[i];
            //imaginary += sin(d) * weights[i] * densities[i];
        }

        //for (int i = 0; i < grid.size(); i++)
        //{
        //    //density = exp(-2.0 * grid[i] * grid[i]);
        //    density = densities[i];
        //    Vector3d r = lcs * grid[i];
        //    double d = 2.0 * M_PI * hkl * r / constants::Angstrom;
        //    real += cos(d) * weights[i] * density;
        //    imaginary += sin(d) * weights[i] * density;
        //    //real += cos(d) * weights[i] * densities[i];
        //    //imaginary += sin(d) * weights[i] * densities[i];
        //}


        return complex<double>(real, imaginary);
    }


    std::complex<double> StockholderAtomBankFormFactorCalculationManager::calculateCartSphExp(
        int atomIdx,
        const Vector3d& hkl)
        const
    {
#ifndef HAS_SPH_BESSEL
    on_error::throwException("this compilation does not support multipole expansion for HAR", __FILE__, __LINE__);
#endif

        vector<vector<double> > sphericalHarmonics(8);
        int l, m;

        for (l = 0; l < 8; l++)
            sphericalHarmonics[l].resize(2 * l + 1);
        double h_length = sqrt(hkl * hkl);
        double h_length_atomic_units = h_length / constants::Angstrom;
        Vector3d h_normalized(1, 0, 0);

        if (h_length > 0)
            h_normalized = hkl / h_length;

        real_spherical_harmonics::getWfnNormalized<7>(h_normalized, sphericalHarmonics);

        vector<double> iPowL = { 1, 1, -1, -1, 1, 1, -1, -1 };

        double realPart = 0;
        double imagPart = 0;
        for (l = 0; l < 8; l++)
        {

            int z = mAtomicNumber[atomIdx];
            int i, n = mRadialGrid[z].size();
#ifdef HAS_SPH_BESSEL
            for (i = 0; i < n; i++)
                mRadialIntegrationMultiplier[i] = 
                sph_bessel(l, h_length_atomic_units * 2.0 * M_PI * mRadialGrid[z][i]) *
                mRadialGrid[z][i] * mRadialGrid[z][i] * mRadialIntegrationWeights[mAtomicNumber[atomIdx]][i];
#endif

            for (m = -l; m <= l; m++)
            {
                double sphericalBesselTransform = 0;
                for (i = 0; i < n; i++)
                    sphericalBesselTransform += mRadialIntegrationMultiplier[i] * mSphericalHarmonicsCoefficients[atomIdx][l][l + m][i];
                    

                if (l % 2 == 0)
                    realPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
                else
                    imagPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
            }
        }
        return complex<double>(realPart, imagPart);
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateFrac(
        const Vector3i& hkl,
        std::vector<std::complex<double> >& formFactors,
        const std::vector<bool>& includeAtom)
        const
    {
        Vector3d cart;
        mReciprocalLatticeUnitCell.fractionalToCartesian(hkl, cart);
        calculateCart(cart, formFactors, includeAtom);
    }

    void StockholderAtomBankFormFactorCalculationManager::calculateCart(
        const Vector3d& hkl,
        std::vector<std::complex<double> >& formFactors,
        const std::vector<bool>& includeAtom) 
        const
    {
        if (mUseGaussianDensity)
        {
            GaussianWorkspace workspace;
            initGaussianWorkspace(workspace);
            calculateGaussian(hkl, formFactors, includeAtom, workspace);
            return;
        }

        if (!mUseSphericalHarmonicsExpansion)
        {
            int nAtoms = mAtomicNumber.size();
            formFactors.assign(nAtoms, 0.0);
            for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
                if (includeAtom[atomIdx])
                    formFactors[atomIdx] = calculateCart(atomIdx, hkl);
            return;
        }

        calculateCartSphExp(hkl, formFactors, includeAtom);
    }



void StockholderAtomBankFormFactorCalculationManager::calculateCart000(
    std::vector< std::complex<double> >& ff, 
    const std::vector<bool>& includeAtom) 
    const
{
    int atomIdx, nAtoms = mAtomicNumber.size();
    ff.assign(nAtoms, 0.0);
    // number of electrons, only l = 0 contributes, 4 pi Y_00 = sqrt(4 pi)
    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        const vector<double>& r2rw = mR2RW[mAtomicNumber[atomIdx]];
        const vector<double>& radialFunction = mSphericalHarmonicsCoefficients[atomIdx][0][0];
        double sum = 0;
        for (size_t i = 0; i < radialFunction.size(); i++)
            sum += r2rw[i] * radialFunction[i];
        ff[atomIdx] = sqrt(4 * M_PI) * sum;
    }
}



void StockholderAtomBankFormFactorCalculationManager::calculateCartSphExp_RecBessel(
    const Vector3d& hkl,
    std::vector< std::complex<double> >& ff,
    const std::vector<bool>& includeAtom)
    const
{
#ifndef HAS_SPH_BESSEL
    on_error::throwException("this compilation does not support multipole expansion for HAR", __FILE__, __LINE__);
#endif

    double h_length = sqrt(hkl * hkl);
    if (h_length == 0.0)
        return calculateCart000(ff, includeAtom);
    //cout << "*\n";
    int atomIdx, nAtoms = mAtomicNumber.size();
    ff.resize(nAtoms);
    vector<vector<double> > sphericalHarmonics(8);
    int l, m;

    for (l = 0; l < 8; l++)
        sphericalHarmonics[l].resize(2 * l + 1);

    double h_length_atomic_units = h_length / constants::Angstrom;
    Vector3d h_normalized(1, 0, 0);

    if (h_length > 0)
        h_normalized = hkl / h_length;

    real_spherical_harmonics::getWfnNormalized<7>(h_normalized, sphericalHarmonics);

    vector<double> iPowL = { 1, 1, -1, -1, 1, 1, -1, -1 };

    int gridPointIdx, gridSize = mIntegrationGrid.radialGridSize;

    vector<vector<double> > sph_bess_rec(8, vector<double>(gridSize));
    vector<vector<double> > sph_bess_reg(8, vector<double>(gridSize));
    vector<vector<double> > diff(8, vector<double>(gridSize));
    for (int z : mUniqueAtomicNumbers)
    {
        vector<vector<double> >& v = mRadialIntegrationMultipliers[z];
        vector<double>& two_pi_h_r = mAuxRadial_1;
        vector<double>& sph_bessel_7 = mAuxRadial_2;
        vector<double>& sph_bessel_6 = mAuxRadial_3;

        for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
        {
            double x = h_length_atomic_units * 2.0 * M_PI * mRadialGrid[z][gridPointIdx];
            two_pi_h_r[gridPointIdx] = x;
#ifdef HAS_SPH_BESSEL
            sph_bessel_7[gridPointIdx] = sph_bessel(7, x); // sin(x) / x;
            sph_bessel_6[gridPointIdx] = sph_bessel(6, x); //sph_bessel_0[gridPointIdx] / x - cos(x) / x;
#endif
        }

        vector<double>& sph_bessel_n_plus_2 = sph_bessel_7;
        vector<double>& sph_bessel_n_plus_1 = sph_bessel_6;
        
        const vector<double>& r2rw = mR2RW[z];


        // l=7
        {
            vector<double>& vv = v[7];

            for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
                vv[gridPointIdx] = sph_bessel_7[gridPointIdx] * r2rw[gridPointIdx];


        }

        // l=6
        {
            vector<double>& vv = v[6];

            for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
                vv[gridPointIdx] = sph_bessel_6[gridPointIdx] * r2rw[gridPointIdx];
        }


        for (l = 5; l >= 0; l--)
        {
            vector<double>& vv = v[l];
            double sb_l, x;
            for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
            {
                x = two_pi_h_r[gridPointIdx];
                sb_l = (2.0 * l + 3.0) / x * sph_bessel_n_plus_1[gridPointIdx] - sph_bessel_n_plus_2[gridPointIdx];
                vv[gridPointIdx] = sb_l * r2rw[gridPointIdx];
                sph_bess_rec[l][gridPointIdx] = sb_l;
                sph_bessel_n_plus_2[gridPointIdx] = sph_bessel_n_plus_1[gridPointIdx];
                sph_bessel_n_plus_1[gridPointIdx] = sb_l;
            }
        }


    }


    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        int z = mAtomicNumber[atomIdx];
        double realPart = 0;
        double imagPart = 0;
        vector<vector<double> >& v = mRadialIntegrationMultipliers[z];
        for (l = 0; l < 8; l++)
        {

            vector<double>& vv = v[l];
            for (m = -l; m <= l; m++)
            {
                double sphericalBesselTransform = 0;
                const vector<double>& sphCoeff = mSphericalHarmonicsCoefficients[atomIdx][l][l + m];
                for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
                    sphericalBesselTransform += vv[gridPointIdx] * sphCoeff[gridPointIdx];


                if (l % 2 == 0)
                    realPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
                else
                    imagPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
            }
        }
        ff[atomIdx] = complex<double>(realPart, imagPart);
    }

}

void StockholderAtomBankFormFactorCalculationManager::calculateCartSphExp(
    const Vector3d& hkl,
    std::vector< std::complex<double> >& ff,
    const std::vector<bool>& includeAtom)
    const
{
#ifndef HAS_SPH_BESSEL
    on_error::throwException("this compilation does not support multipole expansion for HAR", __FILE__, __LINE__);
#endif

    double h_length = sqrt(hkl * hkl);
    if (h_length == 0.0)
        return calculateCart000(ff, includeAtom);
    //cout << "*\n";
    int atomIdx, nAtoms = mAtomicNumber.size();
    ff.resize(nAtoms);
    vector<vector<double> > sphericalHarmonics(8);
    int l, m;

    for (l = 0; l < 8; l++)
        sphericalHarmonics[l].resize(2 * l + 1);

    double h_length_atomic_units = h_length / constants::Angstrom;
    Vector3d h_normalized(1, 0, 0);

    if (h_length > 0)
        h_normalized = hkl / h_length;

    real_spherical_harmonics::getWfnNormalized<7>(h_normalized, sphericalHarmonics);

    vector<double> iPowL = { 1, 1, -1, -1, 1, 1, -1, -1 };

    int gridPointIdx, gridSize = mIntegrationGrid.radialGridSize;

    for (int z : mUniqueAtomicNumbers)
    {
        vector<vector<double> >& v = mRadialIntegrationMultipliers[z];
        vector<double>& two_pi_h_r = mAuxRadial_1;

        for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
        {
            double x = h_length_atomic_units * 2.0 * M_PI * mRadialGrid[z][gridPointIdx];
            two_pi_h_r[gridPointIdx] = x;
        }

        const vector<double>& r2rw = mR2RW[z];

        for (l = 0; l <8; l++)
        {
            vector<double>& vv = v[l];
            double sb_l, x;
            for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
            {
                x = two_pi_h_r[gridPointIdx];
#ifdef HAS_SPH_BESSEL
                sb_l = sph_bessel(l, x);
#endif
                vv[gridPointIdx] = sb_l * r2rw[gridPointIdx];
            }
        }
    }


    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        int z = mAtomicNumber[atomIdx];
        double realPart = 0;
        double imagPart = 0;
        vector<vector<double> >& v = mRadialIntegrationMultipliers[z];

        for (l = 0; l < 8; l++)
        {

            vector<double>& vv = v[l];
            for (m = -l; m <= l; m++)
            {
                double sphericalBesselTransform = 0;
                const vector<double>& sphCoeff = mSphericalHarmonicsCoefficients[atomIdx][l][l + m];
                for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
                    sphericalBesselTransform += vv[gridPointIdx] * sphCoeff[gridPointIdx];
                

                if (l % 2 == 0)
                    realPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
                else
                    imagPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
            }
        }
        ff[atomIdx] = complex<double>(realPart, imagPart);
    }

}

void StockholderAtomBankFormFactorCalculationManager::calculateCartSphExp_in_thread(
    const Vector3d& hkl,
    std::vector< std::complex<double> >& ff,
    const std::vector<bool>& includeAtom)
    const
{
#ifndef HAS_SPH_BESSEL
    on_error::throwException("this compilation does not support multipole expansion for HAR", __FILE__, __LINE__);
#endif

    int threadIdx = 0;
#ifdef _OPENMP    
    threadIdx = omp_get_thread_num();
#endif

    double h_length = sqrt(hkl * hkl);
    if (h_length == 0.0)
        return calculateCart000(ff, includeAtom);
    //cout << "*\n";
    int atomIdx, nAtoms = mAtomicNumber.size();
    ff.resize(nAtoms);
    vector<vector<double> > sphericalHarmonics(8);
    int l, m;

    for (l = 0; l < 8; l++)
        sphericalHarmonics[l].resize(2 * l + 1);

    double h_length_atomic_units = h_length / constants::Angstrom;
    Vector3d h_normalized(1, 0, 0);

    if (h_length > 0)
        h_normalized = hkl / h_length;

    real_spherical_harmonics::getWfnNormalized<7>(h_normalized, sphericalHarmonics);

    vector<double> iPowL = { 1, 1, -1, -1, 1, 1, -1, -1 };

    int gridPointIdx, gridSize = mIntegrationGrid.radialGridSize;

    for (int z : mUniqueAtomicNumbers)
    {
        vector<vector<double> >& v = mRadialIntegrationMultipliers_t[threadIdx][z];
        vector<double>& two_pi_h_r = mAuxRadial_t[threadIdx];

        for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
        {
            double x = h_length_atomic_units * 2.0 * M_PI * mRadialGrid[z][gridPointIdx];
            two_pi_h_r[gridPointIdx] = x;
        }

        const vector<double>& r2rw = mR2RW[z];

        for (l = 0; l < 8; l++)
        {
            vector<double>& vv = v[l];
            double sb_l, x;
            for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
            {
                x = two_pi_h_r[gridPointIdx];
#ifdef HAS_SPH_BESSEL
                sb_l = sph_bessel(l, x);
#endif
                vv[gridPointIdx] = sb_l * r2rw[gridPointIdx];
            }
        }
    }


    for (atomIdx = 0; atomIdx < nAtoms; atomIdx++)
    {
        int z = mAtomicNumber[atomIdx];
        double realPart = 0;
        double imagPart = 0;
        vector<vector<double> >& v = mRadialIntegrationMultipliers_t[threadIdx][z];

        for (l = 0; l < 8; l++)
        {

            vector<double>& vv = v[l];
            for (m = -l; m <= l; m++)
            {
                double sphericalBesselTransform = 0;
                const vector<double>& sphCoeff = mSphericalHarmonicsCoefficients[atomIdx][l][l + m];
                for (gridPointIdx = 0; gridPointIdx < gridSize; gridPointIdx++)
                    sphericalBesselTransform += vv[gridPointIdx] * sphCoeff[gridPointIdx];


                if (l % 2 == 0)
                    realPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
                else
                    imagPart += sphericalBesselTransform * sphericalHarmonics[l][l + m] * 4.0 * M_PI * iPowL[l];
            }
        }
        ff[atomIdx] = complex<double>(realPart, imagPart);
    }

}


void StockholderAtomBankFormFactorCalculationManager::calculateFrac(
    const vector<Vector3i>& hkl,
    vector < vector<complex<double> > >& formFactors,
    const vector<bool>& includeAtom) const
{
    int hklIdx, nHkl = hkl.size();

    vector<Vector3d> hkl_cart(nHkl);
    
    for (hklIdx = 0; hklIdx < nHkl; hklIdx++)
        mReciprocalLatticeUnitCell.fractionalToCartesian(hkl[hklIdx], hkl_cart[hklIdx]);

    if (mUseGaussianDensity)
    {
        // symmetry equivalent vectors have the same length, so the radial part is calculated once for all of them
        vector<vector<Vector3i> > hklSets;
        vector<vector<int> > hklSetsIndices;
        scattering_utilities::divideIntoSymmetryEquivalentSets(mCrystal.spaceGroup, hkl, hklSets, hklSetsIndices);
        calculateGaussian(hkl_cart, hklSetsIndices, formFactors, includeAtom);
        return;
    }

    calculateCart(hkl_cart, formFactors, includeAtom);
}

/**
formFactors[hkl idx][atom idx]
*/
void StockholderAtomBankFormFactorCalculationManager::calculateCart(
    const vector <Vector3d>& hkl,
    vector < vector<complex<double> > >& formFactors,
    const vector<bool>& includeAtom) const
{
    int nHkl = hkl.size();

    if (mUseGaussianDensity)
    {
        vector<vector<int> > hklSets(nHkl);
        for (int i = 0; i < nHkl; i++)
            hklSets[i].push_back(i);
        calculateGaussian(hkl, hklSets, formFactors, includeAtom);
        return;
    }

    int nAtoms = mAtomicNumber.size();
    formFactors.resize(nHkl, vector<complex<double> >(nAtoms));

    if (mUseSphericalHarmonicsExpansion)
    {
        cout << "parallel version with " << mN_Threads << " thread(s)\n";
        
#ifdef _OPENMP            
        omp_set_dynamic(0);
        omp_set_num_threads(mN_Threads);
#endif

#pragma omp parallel for
        for (int i = 0; i < nHkl; i++)
            calculateCartSphExp_in_thread(hkl[i], formFactors[i], includeAtom);
    }
    else
    {
        for (int i = 0; i < nHkl; i++)
            for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
                formFactors[i][atomIdx] = calculateCart(atomIdx, hkl[i]);
    }

}


}


