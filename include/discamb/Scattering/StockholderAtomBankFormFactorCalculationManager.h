#pragma once

#include "AtomicFormFactorCalculationsManager.h"
#include "discamb/AtomTyping/CrystalAtomTypeAssigner.h"
#include "discamb/AtomTyping/LocalCoordinateSystemCalculator.h"
#include "discamb/IO/tham_io.h"
#include "discamb/MathUtilities/SphConverter.h"
#include "discamb/Scattering/HirshfeldAtomModelSettings.h"

namespace discamb {

class StockholderAtomBankFormFactorCalculationManager : public AtomicFormFactorCalculationsManager {
public:
    /**
    \param bankDataFileName if not empty - name of the file with electron densities of atom types expanded
    in real spherical harmonics and functions Gaussian * r^l (see tham_io::readGaussianDensityBank), form factors
    are then calculated analytically and useSphericalHarmonicsExpansion is ignored. Otherwise the densities
    on grids are read from the files 'type_*', one per atom type.
    \param freezeLcs if true, local coordinate systems of atoms are calculated only once, for the structure given
    in the constructor, and they are not recalculated in update()
    */
    StockholderAtomBankFormFactorCalculationManager(
        const Crystal& crystal,
        const std::string &bankFileName, 
        int nThreadas, 
        bool useSphericalHarmonicsExpansion,
        bool zerosForMissingAtomTypes,
        const std::string& bankDataFileName = std::string(),
        bool freezeLcs = false);

    ~StockholderAtomBankFormFactorCalculationManager();

    virtual void update(const std::vector<AtomInCrystal>& atoms);
    virtual std::complex<double> calculateFrac(int atomIdx, const Vector3i& hkl) const;
    virtual std::complex<double> calculateCart(int atomIdx, const Vector3d& hkl) const;

    virtual void calculateFrac(
        const Vector3i& hkl,
        std::vector<std::complex<double> >& formFactors,
        const std::vector<bool>& includeAtom) const;

    virtual void calculateCart(
        const Vector3d& hkl,
        std::vector<std::complex<double> >& formFactors,
        const std::vector<bool>& includeAtom) const;

    /**
    formFactors[hkl idx][atom idx]
    */
    virtual void calculateFrac(
        const std::vector<Vector3i>& hkl,
        std::vector < std::vector<std::complex<double> > >& formFactors,
        const std::vector<bool>& includeAtom) const;

    /**
    formFactors[hkl idx][atom idx]
    */
    virtual void calculateCart(
        const std::vector <Vector3d>& hkl,
        std::vector < std::vector<std::complex<double> > >& formFactors,
        const std::vector<bool>& includeAtom) const;

    /**
    formFactors[hkl idx][atom idx]
    */
    virtual void calculateCartEqualLength(
        const std::vector <Vector3d>& hkl,
        std::vector < std::vector<std::complex<double> > >& formFactors,
        const std::vector<bool>& includeAtom) const;


    //static void readAtomTypeElectronDensity(
    //    const std::string &fName, 
    //    std::vector<double> &electronDensity,
    //    int & angularGridSize,
    //    int & radialGridSize,
    //    int & atomicNumber);

    static void getGrid(
        int angularGridSize,
        int radialGridSize,
        int atomicNumber,
        std::vector<Vector3d> &gridPoints,
        std::vector<double> &gridWeights);


private:
    int mN_Threads = 1;
    Crystal mCrystal;
    bool mZerosForMissingAtomTypes = false;
    std::vector<bool> mMissingAtomTypes;
    
    ReciprocalLatticeUnitCell mReciprocalLatticeUnitCell;
    std::vector<int> mTypeIdx;
    std::vector<int> mAtomicNumber;
    std::vector<LocalCoordinateSystem<AtomInCrystalID> > mLcs;
    std::vector<std::vector<double> > mTypeElectronDensities;
    std::vector<std::vector<Vector3d> > mElementIntegationGrid;
    std::vector<std::vector<double> > mElementGridWeight;
    std::vector<LocalCoordinateSystemCalculator> mLcsCalculators;
    bool mFreezeLcs = false;
    // current local coordinate systems, columns are the directions of the axes, not set for atoms without atom type
    std::vector<Matrix3d> mLcsMatrices;
    void updateLcsMatrices();
    ham_settings::IntegrationGrid mIntegrationGrid;


    bool mUseSphericalHarmonicsExpansion = true;
    // in the global coordinate system, [atom idx][l][l+m][radialIdx]
    std::vector < std::vector <std::vector < std::vector <double> > > > mSphericalHarmonicsCoefficients;
    // in the local coordinate system of the atom type, [type idx][l][l+m][radialIdx]
    std::vector < std::vector <std::vector < std::vector <double> > > > mTypeSphericalHarmonicsCoefficients;
    ////[atom idx][l][l+m][pointIdx]
    //std::vector<std::vector<std::vector<std::vector<double> > > > mRadialFunctions;
    //[element][idx] 
    std::vector < std::vector <double> > mRadialIntegrationWeights;
    // precalculated mRadialIntegrationWeights[z][i]*mRadialGrid[z][i]*mRadialGrid[z][i]
    std::vector < std::vector <double> > mR2RW;
    std::vector < std::vector <double> > mRadialGrid;
    
    // preallocated vectors for use in calculations
    
    mutable std::vector <double> mRadialIntegrationMultiplier;
    mutable std::vector<std::vector <double> > mRadialIntegrationMultiplier_t;
    mutable std::map<int, std::vector< std::vector <double> > > mRadialIntegrationMultipliers;
    mutable std::vector < std::map<int, std::vector< std::vector <double> > > > mRadialIntegrationMultipliers_t;
    // a vector of size of radial grid
    mutable std::vector <double> mAuxRadial_1, mAuxRadial_2, mAuxRadial_3, mAuxRadial_4, mAuxRadial_5;
    mutable std::vector < std::vector <double> > mAuxRadial_t;
    mutable std::vector < std::vector <double> > mSphBessel;
    
    //--------
    std::set<int> mUniqueAtomicNumbers;
    std::vector <double> mAngularWeights;
    std::vector <Vector3d> mAngularGrid;
    std::complex<double> calculateCartSphExp(int atomIdx, const Vector3d& hkl) const;
    void calculateCartSphExp(const Vector3d& hkl, std::vector< std::complex<double> > &ff, const std::vector<bool>& includeAtom) const;
    void calculateCartSphExp_in_thread(const Vector3d& hkl, std::vector< std::complex<double> >& ff, const std::vector<bool>& includeAtom) const;
    void calculateCartSphExp_RecBessel(const Vector3d& hkl, std::vector< std::complex<double> >& ff, const std::vector<bool>& includeAtom) const;

    // expands electron densities of atom types in spherical harmonics
    void setSphericalHarmonicsExpansionData();
    // transforms the expansions to the global coordinate system, for the current structure
    void updateSphericalHarmonicsCoefficients();

    // matrices for conversion of spherical harmonics coefficients from local coordinate system of the atom
    // to the global one: global[l+m'] = sum_m conversion[l][l+m][l+m'] * local[l+m],
    // converter - with max l set (at least 1)
    void calculateLocalToGlobalConversion(int atomIdx, SphConverter& converter,
        std::vector<std::vector<std::vector<double> > >& conversion) const;

    //-------- densities expanded in spherical harmonics and functions Gaussian * r^l

    bool mUseGaussianDensity = false;

    // Contribution of a primitive to Fourier-Bessel transform of basis function multiplied by 4 pi:
    // 4 pi d int j_l(k r) r^l exp(-a r^2) r^2 dr = k^l multiplier * exp(-minusExponent * k^2), k = 2 pi |h|
    struct TransformedPrimitive {
        double multiplier;
        double minusExponent;
    };

    struct TransformedElementBasis {
        // [l][function idx][primitive idx]
        std::vector<std::vector<std::vector<TransformedPrimitive> > > functions;
        // index of the first function with given l
        std::vector<int> firstFunction;
        int nFunctions = 0;
    };

    struct GaussianAtom {
        // index of basis in mGaussianBasis, -1 for atoms with no atom type assigned
        int basisIdx = -1;
        // index in mGaussianDensityBank.types
        int densityIdx = -1;
        // index of the first element for the atom in GaussianWorkspace::atomTransforms
        int firstTransform = 0;
        // coefficients of the density in the global coordinate system, order: l, m, function (from the slowest index)
        std::vector<double> coefficients;
    };

    tham_io::GaussianDensityBank mGaussianDensityBank;
    std::vector<TransformedElementBasis> mGaussianBasis;
    std::vector<GaussianAtom> mGaussianAtoms;
    // the highest l in the basis functions
    int mGaussianMaxL = 0;
    // size of GaussianWorkspace::atomTransforms
    int mNGaussianAtomTransforms = 0;

    // work arrays, one set per thread
    struct GaussianWorkspace {
        // [basis idx][function idx]
        std::vector<std::vector<double> > transforms;
        // Fourier-Bessel transforms of atomic radial functions R_lm (multiplied by 4 pi),
        // [GaussianAtom::firstTransform + l * l + l + m]
        std::vector<double> atomTransforms;
        // [l][l+m]
        std::vector<std::vector<double> > sphericalHarmonics;
        // hLength for which the transforms were calculated, negative if they were not
        double hLength = -1;
    };

    void setGaussianDensity(const std::vector<AtomType>& types, const std::string& bankDataFileName);
    // transforms coefficients of the densities to global coordinate system
    void updateGaussianAtoms();
    void initGaussianWorkspace(GaussianWorkspace& workspace) const;
    void calculateGaussianRadialPart(double hLength, GaussianWorkspace& workspace, const std::vector<bool>& includeAtom) const;
    // the radial part is recalculated only if length of hkl differs from the one in workspace
    void calculateGaussian(const Vector3d& hkl, std::vector<std::complex<double> >& formFactors,
        const std::vector<bool>& includeAtom, GaussianWorkspace& workspace) const;
    // hklSets - indices of vectors in hkl, vectors in one set should have the same length
    void calculateGaussian(const std::vector<Vector3d>& hkl, const std::vector<std::vector<int> >& hklSets,
        std::vector<std::vector<std::complex<double> > >& formFactors, const std::vector<bool>& includeAtom) const;

    //--------

    void calculateCart000(std::vector< std::complex<double> >& ff, const std::vector<bool>& includeAtom) const;
};

}
