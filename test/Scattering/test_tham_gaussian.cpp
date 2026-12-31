/*
Tests of THAM form factors calculated from electron densities expanded in real spherical harmonics
and functions Gaussian * r^l ("bank data" option). The reference are the values from numerical integration
of the same (artificial) densities tabulated on grids. Also the version with spherical harmonics expansion and
numerical radial functions is tested.
*/

#include "discamb/discamb_config.h"
#include "discamb/BasicUtilities/on_error.h"
#include "discamb/CrystalStructure/structure_library.h"
#include "discamb/IO/tham_io.h"
#include "discamb/MathUtilities/lebedev_laikov.h"
#include "discamb/MathUtilities/radial_grid.h"
#include "discamb/MathUtilities/real_spherical_harmonics.h"
#include "discamb/Scattering/AnyScattererStructureFactorCalculator.h"
#include "discamb/Scattering/StockholderAtomBankFormFactorCalculationManager.h"
#include "discamb/Scattering/StockholderAtomBankSfCalculator.h"
#include "discamb/Scattering/scattering_utilities.h"

#include "json.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <set>

using namespace std;
using namespace discamb;

namespace {

    const string bankJson = R"json({
    "default atomic properties": { "in 3 ring": "undefined", "in 4 ring": "undefined", "in 5 or 6 ring": "undefined", "planar": "undefined" },
    "default central atom properties": { "in 3 ring": "false", "in 4 ring": "false", "in 5 or 6 ring": "undefined", "planar": "undefined" },
    "element groups": { "Nc": "C,N", "R": "C,H,Si", "X": "1-120" },
    "settings": { "max bond length in aromatic ring": { "C,C": 1.45, "C,N": 1.41 }, "upgrade unnamed atoms": [ 1 ] },
    "types": {
        "C_in_N-C(=O)-N":   { "atoms and bonds": [ "N2(*)-C1=O3 ", "      |     ", "      N4(*)" ] },
        "O=C(R)-2N(2R)":    { "atoms and bonds": [ "O1=C2-N3(2R)  ", "   |          ", "   N4(2R)     " ] },
        "N_in_NH2-C{!Ar}<": { "atoms and bonds": [ ">C2{!Ar}-N1{!Ar}(H)-H3" ] },
        "H_in_C(sp2)-NH2":  { "atoms and bonds": [ "H1-N2(H)-C3(2X)" ] }
    } })json";

    const vector<pair<string, int> > types{ {"C_in_N-C(=O)-N", 6}, {"O=C(R)-2N(2R)", 8}, {"N_in_NH2-C{!Ar}<", 7}, {"H_in_C(sp2)-NH2", 1} };

    bool passed = true;

    void check(const string& name, double value, double threshold)
    {
        bool ok = value <= threshold; // false also for nan
        cout << (ok ? "ok      " : "FAILED  ") << name << ": " << value << " (max " << threshold << ")\n";
        passed = passed && ok;
    }

    double gaussianIntegral(int l, double a)
    {
        return tgamma(l + 1.5) / (2.0 * pow(a, l + 1.5));
    }

    tham_io::GaussianRadialFunction basisFunction(int l, const vector<double>& exponents, const vector<double>& contraction)
    {
        tham_io::GaussianRadialFunction f;
        f.exponents = exponents;
        f.contractionCoefficients = contraction;
        double selfOverlap = 0;
        for (size_t i = 0; i < exponents.size(); i++)
            f.radialCoefficients.push_back(contraction[i] / sqrt(gaussianIntegral(l, 2 * exponents[i])));
        for (size_t i = 0; i < exponents.size(); i++)
            for (size_t j = 0; j < exponents.size(); j++)
                selfOverlap += f.radialCoefficients[i] * f.radialCoefficients[j] * gaussianIntegral(l, exponents[i] + exponents[j]);
        for (double& c : f.radialCoefficients)
            c /= sqrt(selfOverlap);
        return f;
    }

    // artificial densities with all multipoles up to l=7 (l=4 for hydrogen), no l=3 functions for oxygen
    tham_io::GaussianDensityBank makeBank()
    {
        tham_io::GaussianDensityBank bank;
        bank.basisSetName = "test basis (uncontracted)";
        mt19937 generator(7);
        uniform_real_distribution<double> random(-1.0, 1.0);

        for (const auto& type : types)
        {
            int z = type.second;
            int maxL = (z == 1 ? 4 : 7);
            auto& basis = bank.basis[z];
            basis.resize(maxL + 1);
            tham_io::AtomTypeGaussianDensity density;
            density.typeId = type.first;
            density.atomicNumber = z;
            density.coefficients.resize(maxL + 1);
            for (int l = 0; l <= maxL; l++)
            {
                density.coefficients[l].resize(2 * l + 1);
                if (z == 8 && l == 3)
                    continue;
                basis[l].push_back(basisFunction(l, { 6.0 + 0.1 * z, 1.7 }, { 0.4, 0.7 }));
                basis[l].push_back(basisFunction(l, { 0.9 + 0.05 * z }, { 1.0 }));
                if (l < 3)
                    basis[l].push_back(basisFunction(l, { 0.6 }, { 1.0 }));
                for (auto& row : density.coefficients[l])
                    for (size_t k = 0; k < basis[l].size(); k++)
                        row.push_back(random(generator));
            }
            bank.types.push_back(density);
        }
        return bank;
    }

    void writeNumericalDensity(const tham_io::GaussianDensityBank& bank, const tham_io::AtomTypeGaussianDensity& density)
    {
        const int angularGridSize = 590, radialGridSize = 90;
        vector<Vector3d> angularGrid;
        vector<double> angularWeights, radialGrid, radialWeights;
        lebedev_laikov::get_grid(angularGridSize, angularGrid, angularWeights);
        radial_grid::mura_knowles(density.atomicNumber, radialGridSize, radialGrid, radialWeights);
        const auto& basis = bank.basis.at(density.atomicNumber);

        ofstream out(tham_io::typeId2FileName(density.typeId));
        out << "atomic number " << density.atomicNumber << "\nangular grid " << angularGridSize
            << "\nradial grid " << radialGridSize << "\n" << scientific;
        out.precision(14);

        vector<vector<double> > y(8);
        for (int l = 0; l < 8; l++)
            y[l].resize(2 * l + 1);

        for (const Vector3d& direction : angularGrid)
        {
            real_spherical_harmonics::getWfnNormalized<7>(direction, y);
            for (double r : radialGrid)
            {
                double rho = 0;
                for (size_t l = 0; l < basis.size(); l++)
                    for (size_t k = 0; k < basis[l].size(); k++)
                    {
                        const auto& f = basis[l][k];
                        double chi = 0;
                        for (size_t i = 0; i < f.exponents.size(); i++)
                            chi += f.radialCoefficients[i] * exp(-f.exponents[i] * r * r);
                        chi *= pow(r, double(l));
                        for (size_t m = 0; m < 2 * l + 1; m++)
                            rho += density.coefficients[l][m][k] * y[l][m] * chi;
                    }
                out << rho << "\n";
            }
        }
    }

    double maxDifference(const vector<vector<complex<double> > >& a, const vector<vector<complex<double> > >& b)
    {
        if (a.size() != b.size())
            return numeric_limits<double>::infinity();
        double result = 0;
        for (size_t i = 0; i < a.size(); i++)
            for (size_t j = 0; j < a[i].size(); j++)
                result = max(result, abs(a[i][j] - b[i].at(j)));
        return result;
    }

    void testInputOutput(const tham_io::GaussianDensityBank& bank, const string& fileName)
    {
        tham_io::GaussianDensityBank bank2;
        tham_io::readGaussianDensityBank(fileName, bank2);
        tham_io::writeGaussianDensityBank("copy.txt", bank2);

        auto content = [](const string& f) { ifstream in(f); return string(istreambuf_iterator<char>(in), {}); };
        check("file unchanged after reading and writing", content(fileName) == content("copy.txt") ? 0 : 1, 0);
        check("basis set name", bank.basisSetName == bank2.basisSetName ? 0 : 1, 0);

        double difference = (bank.types.size() == bank2.types.size() ? 0 : 1);
        for (size_t i = 0; i < bank2.types.size(); i++)
        {
            if (bank.types[i].typeId != bank2.types[i].typeId || bank.types[i].atomicNumber != bank2.types[i].atomicNumber)
                difference = 1;
            for (size_t l = 0; l < bank.types[i].coefficients.size(); l++)
                for (size_t m = 0; m < 2 * l + 1; m++)
                    for (size_t k = 0; k < bank.types[i].coefficients[l][m].size(); k++)
                        difference = max(difference, fabs(bank.types[i].coefficients[l][m][k] - bank2.types[i].coefficients.at(l).at(m).at(k)));
        }
        check("coefficients read from file", difference, 1e-8);

        // spaces are allowed in the ids
        bank2.types[0].typeId = "id with spaces ";
        tham_io::writeGaussianDensityBank("copy.txt", bank2);
        tham_io::readGaussianDensityBank("copy.txt", bank2);
        check("type id with spaces", bank2.types[0].typeId == "id with spaces " ? 0 : 1, 0);
    }

    void testHklSets(const Crystal& crystal, const vector<Vector3i>& hkl)
    {
        vector<vector<Vector3i> > subsets;
        vector<vector<int> > indices;
        scattering_utilities::divideIntoSymmetryEquivalentSets(crystal.spaceGroup, hkl, subsets, indices);

        int nErrors = (subsets.size() == indices.size() ? 0 : 1);
        vector<int> count(hkl.size(), 0);
        set<Vector3i> allEquivalents;
        for (size_t i = 0; i < subsets.size(); i++)
        {
            vector<Vector3i> equivalents;
            scattering_utilities::generate_symmetry_equivalent_hkls(crystal.spaceGroup, { subsets[i][0] }, equivalents);
            for (size_t j = 0; j < subsets[i].size(); j++)
            {
                count[indices[i][j]]++;
                if (!(hkl[indices[i][j]] == subsets[i][j]) ||
                    find(equivalents.begin(), equivalents.end(), subsets[i][j]) == equivalents.end())
                    nErrors++;
            }
            // equivalent vectors can not be in different subsets
            for (const Vector3i& h : equivalents)
                if (!allEquivalents.insert(h).second)
                    nErrors++;
        }
        for (int c : count)
            if (c != 1)
                nErrors++;
        cout << hkl.size() << " hkl vectors in " << subsets.size() << " sets\n";
        check("division into symmetry equivalent sets, n errors", nErrors, 0);
        // point group -42m, so there are up to 16 equivalent vectors
        check("ratio of n sets to n hkl", double(subsets.size()) / hkl.size(), 0.2);
    }

    void test()
    {
        Crystal crystal;
        structure_library::getStructure("urea", crystal);
        int nAtoms = crystal.atoms.size();
        vector<bool> all(nAtoms, true);

        ofstream("bank.json") << bankJson;
        const string dataFile = "gaussian_densities.txt";
        tham_io::GaussianDensityBank bank = makeBank();
        tham_io::writeGaussianDensityBank(dataFile, bank);
        for (const auto& density : bank.types)
            writeNumericalDensity(bank, density);

        testInputOutput(bank, dataFile);

        vector<Vector3i> hkl;
        for (int h = -4; h <= 4; h++)
            for (int k = -4; k <= 4; k++)
                for (int l = -4; l <= 4; l++)
                    hkl.push_back(Vector3i(h, k, l));
        testHklSets(crystal, hkl);
        hkl.push_back(hkl[5]); // repeated vector

        // form factors vs numerical integration

        nlohmann::json settings = { {"model", "tham"}, {"bank file", "bank.json"}, {"bank data", dataFile}, {"n cores", 2} };
        StockholderAtomBankSfCalculator gaussian(crystal, settings);
        StockholderAtomBankFormFactorCalculationManager numerical(crystal, "bank.json", 1, false, false);
        StockholderAtomBankFormFactorCalculationManager manager(crystal, "bank.json", 2, false, false, dataFile);

        vector<vector<complex<double> > > ff, ffCart, reference, referenceSubset, ffSubset;
        vector<Vector3i> hklSubset;
        gaussian.calculateFormFactors(hkl, ff, all);
        // the numerical integration is slow
        for (size_t i = 0; i < hkl.size(); i += 7)
        {
            hklSubset.push_back(hkl[i]);
            ffSubset.push_back(ff[i]);
        }
        numerical.calculateFrac(hklSubset, referenceSubset, all);
        check("form factors vs numerical integration", maxDifference(referenceSubset, ffSubset), 1e-5);

        double maxImaginary = 0;
        for (const auto& v : referenceSubset)
            for (const auto& x : v)
                maxImaginary = max(maxImaginary, fabs(x.imag()));
        check("minus max. imaginary part (test is meaningful if large)", -maxImaginary, -0.1);

        vector<complex<double> > oneHkl;
        numerical.calculateFrac(hklSubset[1], oneHkl, all);
        check("numerical integration, one hkl", maxDifference({ referenceSubset[1] }, { oneHkl }), 1e-11);

#ifdef HAS_SPH_BESSEL
        StockholderAtomBankFormFactorCalculationManager expansion(crystal, "bank.json", 2, true, false);
        auto testExpansion = [&](const string& description)
        {
            vector<vector<complex<double> > > ffExpansion, ffOneByOne(hklSubset.size());
            expansion.calculateFrac(hklSubset, ffExpansion, all);
            for (size_t i = 0; i < hklSubset.size(); i++)
                expansion.calculateFrac(hklSubset[i], ffOneByOne[i], all);
            check("numerical radial functions" + description, maxDifference(referenceSubset, ffExpansion), 1e-8);
            check("numerical radial functions, one hkl at a time" + description, maxDifference(referenceSubset, ffOneByOne), 1e-8);
        };
        check("000 present in the test set", count(hklSubset.begin(), hklSubset.end(), Vector3i(0, 0, 0)) == 1 ? 0 : 1, 0);
        testExpansion("");
#endif

        // all variants of the calculations should give the same values

        ReciprocalLatticeUnitCell reciprocalCell(crystal.unitCell);
        vector<Vector3d> hklCart(hkl.size());
        for (size_t i = 0; i < hkl.size(); i++)
            reciprocalCell.fractionalToCartesian(hkl[i], hklCart[i]);
        manager.calculateCart(hklCart, ffCart, all);
        check("symmetry equivalent sets vs. individual vectors", maxDifference(ff, ffCart), 1e-11);

        vector<vector<complex<double> > > oneByOne(hkl.size()), atomByAtom(hkl.size(), vector<complex<double> >(nAtoms));
        for (size_t i = 0; i < hkl.size(); i++)
        {
            manager.calculateFrac(hkl[i], oneByOne[i], all);
            for (int atomIdx = 0; atomIdx < nAtoms; atomIdx++)
                atomByAtom[i][atomIdx] = manager.calculateFrac(atomIdx, hkl[i]);
        }
        check("one hkl at a time", maxDifference(ff, oneByOne), 1e-11);
        check("one atom at a time", maxDifference(ff, atomByAtom), 1e-11);

        // update of atomic positions - local coordinate systems change

        vector<AtomInCrystal> atoms = crystal.atoms;
        for (auto& atom : atoms)
            if (atom.label != "C" && atom.label != "O")
                atom.coordinates[2] += 0.03 * (atom.label == "N" ? 1 : -1);
        gaussian.update(atoms);
        numerical.update(atoms);
        gaussian.calculateFormFactors(hklSubset, ffSubset, all);
        vector<vector<complex<double> > > previous = referenceSubset;
        numerical.calculateFrac(hklSubset, referenceSubset, all);
        check("form factors after update of the structure", maxDifference(referenceSubset, ffSubset), 1e-5);
        check("minus change caused by the update (test is meaningful if large)", -maxDifference(previous, referenceSubset), -0.01);

#ifdef HAS_SPH_BESSEL
        expansion.update(atoms);
        testExpansion(", after update");
#endif

        // "freeze lcs" - form factors do not change after update, checked for all versions of the calculations

        vector<nlohmann::json> frozenSettings{ settings, settings };
        frozenSettings[1].erase("bank data");
#ifdef HAS_SPH_BESSEL
        frozenSettings.push_back(frozenSettings[1]);
        frozenSettings[2]["spherical harmonics expansion"] = true;
#endif
        const vector<Vector3i> hklFrozen{ {0, 0, 0}, {1, 0, 0}, {1, 2, 3}, {-3, 1, 2} };
        for (auto& s : frozenSettings)
            for (bool freeze : { true, false })
            {
                s["freeze lcs"] = freeze;
                StockholderAtomBankSfCalculator calculator(crystal, s);
                vector<vector<complex<double> > > before, after;
                calculator.calculateFormFactors(hklFrozen, before, all);
                calculator.update(atoms);
                calculator.calculateFormFactors(hklFrozen, after, all);
                double change = maxDifference(before, after);
                if (freeze)
                    check("frozen lcs, change after update", change, 0);
                else
                    check("not frozen lcs, minus change after update", -change, -0.01);
            }

        // structure factors, reference - explicit sum over atoms in the unit cell with symmetry transformed hkl

        vector<complex<double> > f, f2, dTarget_df(hkl.size(), 1.0);
        vector<TargetFunctionAtomicParamDerivatives> derivatives;
        gaussian.calculateStructureFactors(atoms, hkl, f, all);
        gaussian.calculateStructureFactorsAndDerivatives(atoms, hkl, f2, derivatives, dTarget_df, all);
        double difference = (f.size() == hkl.size() ? 0 : 1), differenceOneHkl = 0, maxF = 0;
        SfDerivativesAtHkl derivativesAtHkl;
        for (size_t i = 0; i < f.size(); i++)
        {
            difference = max(difference, abs(f[i] - f2[i]));
            maxF = max(maxF, abs(f[i]));
            complex<double> f3;
            gaussian.calculateStructureFactorsAndDerivatives(hkl[i], f3, derivativesAtHkl, all);
            differenceOneHkl = max(differenceOneHkl, abs(f[i] - f3));
        }
        check("structure factors calculated without and with derivatives", difference, 1e-10);
        check("structure factors, one hkl at a time", differenceOneHkl, 1e-10);
        check("minus max. structure factor (test is meaningful if large)", -maxF, -0.1);

        // the same with the manager which does not use calculateCartEqualLength

        struct Wrapper : public AtomicFormFactorCalculationsManager {
            shared_ptr<StockholderAtomBankFormFactorCalculationManager> m;
            void update(const vector<AtomInCrystal>& a) { m->update(a); }
            complex<double> calculateFrac(int atomIdx, const Vector3i& h) const { return m->calculateFrac(atomIdx, h); }
            complex<double> calculateCart(int atomIdx, const Vector3d& h) const { return m->calculateCart(atomIdx, h); }
        };
        auto wrapper = make_shared<Wrapper>();
        wrapper->m = make_shared<StockholderAtomBankFormFactorCalculationManager>(crystal, "bank.json", 1, false, false);
        shared_ptr<AtomicFormFactorCalculationsManager> wrapperBase = wrapper;
        AnyScattererStructureFactorCalculator referenceCalculator(crystal);
        referenceCalculator.setAtomicFormfactorManager(wrapperBase);
        referenceCalculator.update(atoms);
        vector<Vector3i> hklFew{ {1, 0, 0}, {1, 1, 0}, {2, 1, 0}, {1, 2, 3}, {-3, 1, 2}, {0, 0, 1} };
        gaussian.calculateStructureFactors(atoms, hklFew, f, all);
        referenceCalculator.calculateStructureFactors(hklFew, f2, all);
        difference = 0;
        for (size_t i = 0; i < hklFew.size(); i++)
            difference = max(difference, abs(f[i] - f2[i]));
        check("structure factors vs numerical integration", difference, 1e-4);

        // missing density

        bank.types.pop_back();
        tham_io::writeGaussianDensityBank("incomplete.txt", bank);
        bool thrown = false;
        try {
            StockholderAtomBankFormFactorCalculationManager m(crystal, "bank.json", 1, false, false, "incomplete.txt");
        }
        catch (const exception&) {
            thrown = true;
        }
        check("exception for type absent in the file with densities", thrown ? 0 : 1, 0);
    }
}

int main()
{
    filesystem::path initialPath = filesystem::current_path();
    filesystem::path testPath = filesystem::temp_directory_path() / "discamb_test_tham_gaussian";
    try {
        filesystem::create_directories(testPath);
        filesystem::current_path(testPath);
        test();
    }
    catch (const exception& e) {
        cout << e.what() << endl;
        passed = false;
    }
    filesystem::current_path(initialPath);
    filesystem::remove_all(testPath);
    cout << (passed ? "passed" : "FAILED") << endl;
    return passed ? 0 : 1;
}
