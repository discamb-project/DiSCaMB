#include "RadialFit.h"
#include "AssignAtomTypes.h"

#include "discamb/BasicChemistry/periodic_table.h"
#include "discamb/BasicUtilities/on_error.h"
#include "discamb/BasicUtilities/string_utilities.h"
#include "discamb/IO/tham_io.h"
#include "discamb/MathUtilities/lebedev_laikov.h"
#include "discamb/MathUtilities/math_utilities.h"
#include "discamb/MathUtilities/radial_grid.h"
#include "discamb/MathUtilities/real_spherical_harmonics.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>

using namespace discamb;
using namespace std;

namespace {

    // the highest l available in real_spherical_harmonics
    const int MAX_L = 7;
    const string SHELL_SYMBOLS = "SPDFGHIK";

    double dotProduct(const vector<double>& a, const vector<double>& b)
    {
        double sum = 0;
        for (size_t i = 0; i < a.size(); i++)
            sum += a[i] * b[i];
        return sum;
    }

    // integral of r^(2l+2) exp(-a r^2) from 0 to infinity
    double gaussianIntegral(int l, double a)
    {
        return tgamma(l + 1.5) / (2.0 * pow(a, l + 1.5));
    }

    // accepts also Fortran style exponents (e.g. 1.0D+01)
    bool toDouble(string s, double& value)
    {
        for (char& c : s)
            if (c == 'D' || c == 'd')
                c = 'E';
        try
        {
            size_t nProcessed;
            value = stod(s, &nProcessed);
            return nProcessed == s.size();
        }
        catch (const exception&)
        {
            return false;
        }
    }

    // file with the fitted functions for all atom types
    const string COMPACT_FILE_NAME = "radial_fit_all_types.txt";
}

RadialFit::RadialFit()
{
}

RadialFit::~RadialFit()
{
}

void RadialFit::set()
{
    nlohmann::json settings;
    readSettings(settings);

    mBankFile = settings.value("bank file", string(""));
    if (mBankFile.empty())
        on_error::throwException("expected \"bank file\" field in settings.json", __FILE__, __LINE__);

    mSelectedAtomTypesFile = settings.value("selected atom type ids file", string(""));

    mAuxBasisFile = settings.value("aux basis", string(""));
    if (mAuxBasisFile.empty())
        on_error::throwException("expected \"aux basis\" field in settings.json", __FILE__, __LINE__);

    mUncontractAuxBasis = settings.value("uncontract aux basis", mUncontractAuxBasis);

    mPrintRadialFunctions = settings.value("print radial function fit vs numerical", mPrintRadialFunctions);
}

void RadialFit::BasisFunction::normalize(
    int l)
{
    size_t i, j, n = exponents.size();

    radialCoefficients.resize(n);
    for (i = 0; i < n; i++)
        radialCoefficients[i] = contractionCoefficients[i] / sqrt(gaussianIntegral(l, 2 * exponents[i]));

    double selfOverlap = 0;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            selfOverlap += radialCoefficients[i] * radialCoefficients[j] * gaussianIntegral(l, exponents[i] + exponents[j]);

    if (!(selfOverlap > 0))
        on_error::throwException("cannot normalize function from auxiliary basis set", __FILE__, __LINE__);

    for (double& c : radialCoefficients)
        c /= sqrt(selfOverlap);
}

double RadialFit::BasisFunction::value(
    int l,
    double r)
    const
{
    double sum = 0;
    for (size_t i = 0; i < exponents.size(); i++)
        sum += radialCoefficients[i] * exp(-exponents[i] * r * r);
    return pow(r, l) * sum;
}

void RadialFit::readAuxBasis()
{
    mAuxBasis.clear();
    mAuxBasisName.clear();

    ifstream in(mAuxBasisFile);
    if (!in.good())
        on_error::throwException("cannot read auxiliary basis set file '" + mAuxBasisFile + "'", __FILE__, __LINE__);

    string line;
    int lineNumber = 0;
    bool inBasisBlock = false;

    // data for the currently read shell
    int atomicNumber = 0;
    string shellType;
    // [primitive], [primitive][column]
    vector<double> exponents;
    vector<vector<double> > coefficients;

    auto error = [&](const string& message)
    {
        on_error::throwException(message + ", line " + to_string(lineNumber) + " of file '" + mAuxBasisFile + "'", __FILE__, __LINE__);
    };

    auto addShell = [&]()
    {
        if (shellType.empty())
            return;
        if (exponents.empty())
            error("no primitives in the shell preceding");

        size_t nColumns = coefficients[0].size();
        bool isSP = (shellType == "SP");
        if (isSP && nColumns != 2)
            error("expected two columns of coefficients for SP shell preceding");

        // each column of coefficients defines one contracted function
        for (size_t column = 0; column < nColumns; column++)
        {
            int l = isSP ? int(column) : int(SHELL_SYMBOLS.find(shellType));
            BasisFunction f;
            for (size_t i = 0; i < exponents.size(); i++)
                if (coefficients[i][column] != 0.0)
                {
                    f.exponents.push_back(exponents[i]);
                    f.contractionCoefficients.push_back(coefficients[i][column]);
                }
            if (f.exponents.empty())
                error("contracted function with all coefficients equal to 0 preceding");
            f.normalize(l);

            ElementBasis& basis = mAuxBasis[atomicNumber];
            if (int(basis.size()) <= l)
                basis.resize(l + 1);
            basis[l].push_back(f);
        }
        shellType.clear();
        exponents.clear();
        coefficients.clear();
    };

    while (getline(in, line))
    {
        lineNumber++;

        size_t commentStart = line.find('#');
        if (commentStart != string::npos)
        {
            // header from www.basissetexchange.org
            const string nameTag = "Basis set:";
            size_t tagPosition = line.find(nameTag, commentStart);
            if (tagPosition != string::npos && mAuxBasisName.empty())
            {
                stringstream ss(line.substr(tagPosition + nameTag.size()));
                ss >> mAuxBasisName;
            }
            line = line.substr(0, commentStart);
        }

        vector<string> words;
        stringstream ss(line);
        string word;
        while (ss >> word)
            words.push_back(word);

        if (words.empty())
            continue;

        string keyword = string_utilities::toUpper(words[0]);

        // anything outside of the basis block (e.g. ECP) is ignored

        if (!inBasisBlock)
        {
            inBasisBlock = (keyword == "BASIS");
            continue;
        }

        if (keyword == "END")
        {
            addShell();
            inBasisBlock = false;
            continue;
        }

        if (isalpha(static_cast<unsigned char>(words[0][0])))
        {
            addShell();
            if (words.size() != 2)
                error("expected chemical element symbol and shell type");

            string symbol = string_utilities::toLower(words[0]);
            symbol[0] = static_cast<char>(toupper(static_cast<unsigned char>(symbol[0])));
            atomicNumber = periodic_table::atomicNumber(symbol);
            if (atomicNumber <= 0)
                error("unknown chemical element '" + words[0] + "'");

            shellType = string_utilities::toUpper(words[1]);
            if (shellType != "SP" && (shellType.size() != 1 || SHELL_SYMBOLS.find(shellType) == string::npos))
                error("unsupported shell type '" + words[1] + "'");
            continue;
        }

        if (shellType.empty())
            error("unexpected data");
        if (words.size() < 2)
            error("expected exponent and contraction coefficient(s)");

        vector<double> values(words.size());
        for (size_t i = 0; i < words.size(); i++)
            if (!toDouble(words[i], values[i]))
                error("cannot convert '" + words[i] + "' to number");
        if (values[0] <= 0)
            error("expected positive exponent");
        if (!coefficients.empty() && coefficients[0].size() != values.size() - 1)
            error("inconsistent number of contraction coefficients");

        exponents.push_back(values[0]);
        coefficients.push_back(vector<double>(values.begin() + 1, values.end()));
    }

    if (inBasisBlock)
        on_error::throwException("missing END of basis block in file '" + mAuxBasisFile + "'", __FILE__, __LINE__);
    if (mAuxBasis.empty())
        on_error::throwException("no basis functions found in file '" + mAuxBasisFile + "'", __FILE__, __LINE__);
    if (mAuxBasisName.empty())
        mAuxBasisName = filesystem::path(mAuxBasisFile).filename().string();
}

void RadialFit::uncontractAuxBasis()
{
    for (auto& elementBasis : mAuxBasis)
        for (int l = 0; l < int(elementBasis.second.size()); l++)
        {
            vector<BasisFunction>& functions = elementBasis.second[l];
            vector<BasisFunction> primitives;
            std::set<double> usedExponents;
            for (const BasisFunction& f : functions)
                for (double exponent : f.exponents)
                    if (usedExponents.insert(exponent).second)
                    {
                        BasisFunction primitive;
                        primitive.exponents.push_back(exponent);
                        primitive.contractionCoefficients.push_back(1.0);
                        primitive.normalize(l);
                        primitives.push_back(primitive);
                    }
            functions.swap(primitives);
        }
    mAuxBasisName += " (uncontracted)";
}

void RadialFit::calcRadialFunctions(
    const std::vector<double>& density,
    int angularGridSize,
    int radialGridSize,
    int maxL,
    std::vector<std::vector<std::vector<double> > >& radialFunctions)
{
    vector<Vector3d> angularGrid;
    vector<double> angularWeights;
    lebedev_laikov::get_grid(angularGridSize, angularGrid, angularWeights);

    vector<vector<double> > sphericalHarmonics(MAX_L + 1);
    for (int l = 0; l <= MAX_L; l++)
        sphericalHarmonics[l].resize(2 * l + 1);

    radialFunctions.resize(maxL + 1);
    for (int l = 0; l <= maxL; l++)
        radialFunctions[l].assign(2 * l + 1, vector<double>(radialGridSize, 0.0));

    // the densities are averaged in local coordinate systems of the atoms,
    // so the angular grid is already given in the coordinate system of the atom type

    for (int angularIdx = 0; angularIdx < angularGridSize; angularIdx++)
    {
        real_spherical_harmonics::getWfnNormalized<MAX_L>(angularGrid[angularIdx], sphericalHarmonics);
        const double* angularSlice = &density[size_t(angularIdx) * radialGridSize];

        for (int l = 0; l <= maxL; l++)
            for (int idx = 0; idx < 2 * l + 1; idx++)
            {
                double w = 4 * M_PI * angularWeights[angularIdx] * sphericalHarmonics[l][idx];
                for (int radialIdx = 0; radialIdx < radialGridSize; radialIdx++)
                    radialFunctions[l][idx][radialIdx] += w * angularSlice[radialIdx];
            }
    }
}

void RadialFit::solveLeastSquares(
    std::vector<std::vector<double> > columns,
    const std::vector<std::vector<double> >& rhs,
    std::vector<std::vector<double> >& solutions)
{
    const int maxSweeps = 100;
    const double orthogonalityThreshold = 1e-14;
    const double singularValueThreshold = 1e-10;

    int i, j, k, n = columns.size();

    solutions.assign(rhs.size(), vector<double>(n, 0.0));

    // scale the columns to unit length

    vector<double> scale(n, 1.0);
    for (i = 0; i < n; i++)
    {
        double norm = sqrt(dotProduct(columns[i], columns[i]));
        if (norm > 0)
            scale[i] = 1.0 / norm;
        for (double& x : columns[i])
            x *= scale[i];
    }

    // one-sided Jacobi SVD, A V = U S, U S is stored in columns

    vector<vector<double> > v(n, vector<double>(n, 0.0)); // v[i] is i-th column of V
    for (i = 0; i < n; i++)
        v[i][i] = 1.0;

    auto rotate = [](vector<double>& a, vector<double>& b, double c, double s)
    {
        for (size_t idx = 0; idx < a.size(); idx++)
        {
            double x = a[idx];
            a[idx] = c * x - s * b[idx];
            b[idx] = s * x + c * b[idx];
        }
    };

    bool converged = false;
    for (int sweep = 0; sweep < maxSweeps && !converged; sweep++)
    {
        converged = true;
        for (i = 0; i < n; i++)
            for (j = i + 1; j < n; j++)
            {
                double aa = dotProduct(columns[i], columns[i]);
                double bb = dotProduct(columns[j], columns[j]);
                double ab = dotProduct(columns[i], columns[j]);
                // the second condition - negligible column (singular value equal to 0 within numerical precision)
                if (fabs(ab) <= orthogonalityThreshold * sqrt(aa * bb) || min(aa, bb) < 1e-30)
                    continue;
                converged = false;
                double zeta = (bb - aa) / (2 * ab);
                double t = (zeta >= 0 ? 1.0 : -1.0) / (fabs(zeta) + sqrt(1 + zeta * zeta));
                double c = 1 / sqrt(1 + t * t);
                rotate(columns[i], columns[j], c, c * t);
                rotate(v[i], v[j], c, c * t);
            }
    }
    if (!converged)
        cout << "WARNING: singular value decomposition not fully converged\n";

    // x = V S^-1 U^T b

    vector<double> squaredSingularValues(n);
    for (i = 0; i < n; i++)
        squaredSingularValues[i] = dotProduct(columns[i], columns[i]);
    double threshold = singularValueThreshold * singularValueThreshold *
        *max_element(squaredSingularValues.begin(), squaredSingularValues.end());

    for (size_t rhsIdx = 0; rhsIdx < rhs.size(); rhsIdx++)
        for (i = 0; i < n; i++)
            if (squaredSingularValues[i] > threshold)
            {
                double c = dotProduct(columns[i], rhs[rhsIdx]) / squaredSingularValues[i];
                for (k = 0; k < n; k++)
                    solutions[rhsIdx][k] += c * v[i][k] * scale[k];
            }
}

void RadialFit::printRadialFunctions(
    const std::string& fileName,
    const std::string& typeId,
    int atomicNumber,
    const std::vector<double>& radialGrid,
    const std::vector<std::vector<std::vector<double> > >& radialFunctions,
    const std::vector<std::vector<std::vector<double> > >& fittedRadialFunctions)
{
    ofstream out(fileName);
    if (!out.good())
        on_error::throwException("cannot write to file '" + fileName + "'", __FILE__, __LINE__);

    const int columnWidth = 21;
    int maxL = int(radialFunctions.size()) - 1;

    out << "# atom type " << typeId << "\n"
        << "# atomic number " << atomicNumber << "\n"
        << "# r in bohr, radial functions R_lm(r) in e/bohr^3 (not multiplied by r^2)\n"
        << "# num_l_m - numerical R_lm, fit_l_m - R_lm fitted with auxiliary basis set\n";

    out << setw(columnWidth) << "r";
    for (int l = 0; l <= maxL; l++)
        for (int m = -l; m <= l; m++)
        {
            string lm = "_" + to_string(l) + "_" + to_string(m);
            out << setw(columnWidth) << "num" + lm << setw(columnWidth) << "fit" + lm;
        }
    out << "\n";

    out << scientific << setprecision(12);
    for (size_t i = 0; i < radialGrid.size(); i++)
    {
        out << setw(columnWidth) << radialGrid[i];
        for (int l = 0; l <= maxL; l++)
            for (int idx = 0; idx < 2 * l + 1; idx++)
                out << setw(columnWidth) << radialFunctions[l][idx][i]
                    << setw(columnWidth) << fittedRadialFunctions[l][idx][i];
        out << "\n";
    }

    out.close();
    if (out.fail())
        on_error::throwException("error when writing file '" + fileName + "'", __FILE__, __LINE__);
}

void RadialFit::processType(
    const std::string& typeId,
    const std::string& densityFile,
    tham_io::GaussianDensityBank& densityBank)
    const
{
    vector<double> density;
    int angularGridSize = 0, radialGridSize = 0, atomicNumber = 0;
    tham_io::readAtomTypeElectronDensity(densityFile, density, angularGridSize, radialGridSize, atomicNumber);
    if (density.empty() || atomicNumber <= 0)
        on_error::throwException("invalid content of file '" + densityFile + "'", __FILE__, __LINE__);

    auto basisIt = mAuxBasis.find(atomicNumber);
    if (basisIt == mAuxBasis.end())
        on_error::throwException("no functions for " + periodic_table::symbol(atomicNumber) + " in auxiliary basis set file '" +
            mAuxBasisFile + "', they are needed for atom type " + typeId, __FILE__, __LINE__);

    const ElementBasis& basis = basisIt->second;
    int maxL = int(basis.size()) - 1;

    vector<double> radialGrid, radialWeights;
    radial_grid::mura_knowles(atomicNumber, radialGridSize, radialGrid, radialWeights);

    // [l][l+m][radial point index]
    vector<vector<vector<double> > > radialFunctions;
    calcRadialFunctions(density, angularGridSize, radialGridSize, maxL, radialFunctions);

    string outputFile = densityFile + ".aux";
    ofstream out(outputFile);
    if (!out.good())
        on_error::throwException("cannot write to file '" + outputFile + "'", __FILE__, __LINE__);

    out << "# rho(r,theta,phi) = sum_l sum_m R_lm(r) Y_lm(theta,phi), Y_lm - real spherical harmonics normalized to 1, atomic units\n"
        << "# R_lm(r) = sum_k c_lmk chi_lk(r)\n"
        << "# chi_lk(r) = r^l sum_i d_i exp(-a_i r^2), integral of chi_lk^2 r^2 dr is equal to 1\n"
        << "# primitives are listed as: a_i, contraction coefficient from the basis set file, d_i\n"
        << "# rows of coefficients: m, c_lm1, c_lm2, ...\n"
        << "# rows of fit quality: m, sqrt(integral of R_lm^2 r^2 dr), sqrt(integral of (R_lm - fitted R_lm)^2 r^2 dr)\n"
        << "atom type " << typeId << "\n"
        << "atomic number " << atomicNumber << "\n"
        << "auxiliary basis set " << mAuxBasisName << "\n"
        << "max l " << maxL << "\n";
    out << scientific << setprecision(12);

    if (densityBank.basis.count(atomicNumber) == 0)
    {
        auto& bankBasis = densityBank.basis[atomicNumber];
        for (const vector<BasisFunction>& functions : basis)
            bankBasis.push_back(vector<tham_io::GaussianRadialFunction>(functions.begin(), functions.end()));
    }
    tham_io::AtomTypeGaussianDensity fittedDensity;
    fittedDensity.typeId = typeId;
    fittedDensity.atomicNumber = atomicNumber;

    // square roots of the weights for integration over r^2 dr
    vector<double> sqrtWeights(radialGridSize);
    for (int i = 0; i < radialGridSize; i++)
        sqrtWeights[i] = radialGrid[i] * sqrt(radialWeights[i]);

    // [l][l+m][radial point index], used only if the radial functions are printed
    vector<vector<vector<double> > > fittedRadialFunctions(maxL + 1);

    double totalError2 = 0;
    // number of electrons
    double charge = 0, fittedCharge = 0;

    for (int l = 0; l <= maxL; l++)
    {
        const vector<BasisFunction>& functions = basis[l];
        int nFunctions = functions.size();

        out << "\nl " << l << "\n"
            << "number of functions " << nFunctions << "\n";
        for (int k = 0; k < nFunctions; k++)
        {
            const BasisFunction& f = functions[k];
            out << "function " << k + 1 << " number of primitives " << f.exponents.size() << "\n";
            for (size_t i = 0; i < f.exponents.size(); i++)
                out << setw(21) << f.exponents[i] << setw(21) << f.contractionCoefficients[i] << setw(21) << f.radialCoefficients[i] << "\n";
        }

        vector<vector<double> > columns(nFunctions, vector<double>(radialGridSize));
        for (int k = 0; k < nFunctions; k++)
            for (int i = 0; i < radialGridSize; i++)
                columns[k][i] = sqrtWeights[i] * functions[k].value(l, radialGrid[i]);

        vector<vector<double> > rhs = radialFunctions[l];
        for (auto& b : rhs)
            for (int i = 0; i < radialGridSize; i++)
                b[i] *= sqrtWeights[i];

        // [l+m][function index]
        vector<vector<double> > coefficients(2 * l + 1);
        if (nFunctions > 0)
            solveLeastSquares(columns, rhs, coefficients);

        if (mPrintRadialFunctions)
        {
            fittedRadialFunctions[l].assign(2 * l + 1, vector<double>(radialGridSize, 0.0));
            for (int k = 0; k < nFunctions; k++)
                for (int i = 0; i < radialGridSize; i++)
                {
                    double chi = functions[k].value(l, radialGrid[i]);
                    for (int idx = 0; idx < 2 * l + 1; idx++)
                        fittedRadialFunctions[l][idx][i] += coefficients[idx][k] * chi;
                }
        }

        out << "coefficients\n";
        for (int m = -l; m <= l; m++)
        {
            out << setw(3) << m;
            for (double c : coefficients[l + m])
                out << setw(21) << c;
            out << "\n";
        }

        fittedDensity.coefficients.push_back(coefficients);

        out << "fit quality\n";
        for (int m = -l; m <= l; m++)
        {
            double norm2 = 0, error2 = 0;
            for (int i = 0; i < radialGridSize; i++)
            {
                double fitted = 0;
                for (int k = 0; k < nFunctions; k++)
                    fitted += coefficients[l + m][k] * columns[k][i];
                double value = rhs[l + m][i];
                norm2 += value * value;
                error2 += (value - fitted) * (value - fitted);
                if (l == 0)
                {
                    // integral of Y_00 over the sphere is sqrt(4 pi)
                    charge += sqrt(4 * M_PI) * value * sqrtWeights[i];
                    fittedCharge += sqrt(4 * M_PI) * fitted * sqrtWeights[i];
                }
            }
            totalError2 += error2;
            out << setw(3) << m << setw(21) << sqrt(norm2) << setw(21) << sqrt(error2) << "\n";
        }
    }

    out.close();
    if (out.fail())
        on_error::throwException("error when writing file '" + outputFile + "'", __FILE__, __LINE__);

    densityBank.types.push_back(fittedDensity);

    if (mPrintRadialFunctions)
        printRadialFunctions(densityFile + ".radial", typeId, atomicNumber, radialGrid, radialFunctions, fittedRadialFunctions);

    cout << typeId << ": max l " << maxL << ", number of electrons " << charge << ", from fit " << fittedCharge
         << ", fit error " << sqrt(totalError2) << "\n";
}

void RadialFit::run()
{
    readAuxBasis();
    if (mUncontractAuxBasis)
        uncontractAuxBasis();

    vector<AtomType> atomTypes;
    DescriptorsSettings descriptorsSettings;
    AssignAtomTypes::readBank(mBankFile, mSelectedAtomTypesFile, atomTypes, descriptorsSettings);

    tham_io::GaussianDensityBank densityBank;
    densityBank.basisSetName = mAuxBasisName;

    int nProcessed = 0;
    for (const AtomType& atomType : atomTypes)
    {
        string densityFile = tham_io::typeId2FileName(atomType.id);
        // CalcDensities does not save files for types with no occurences
        if (!filesystem::exists(densityFile))
        {
            cout << "no electron density file for atom type " << atomType.id << ", skipping\n";
            continue;
        }
        processType(atomType.id, densityFile, densityBank);
        nProcessed++;
    }

    tham_io::writeGaussianDensityBank(COMPACT_FILE_NAME, densityBank);

    cout << "radial functions fitted for " << nProcessed << " of " << atomTypes.size() << " atom types\n";
}
