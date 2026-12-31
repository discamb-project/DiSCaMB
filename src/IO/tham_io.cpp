#include "discamb/IO/tham_io.h"
#include "discamb/BasicUtilities/on_error.h"

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>
#include <utility>

using namespace std;

namespace discamb {

    namespace {

        const string BASIS_SET_NAME_TAG = "# Radial functions of atom types fitted with auxiliary basis set ";

        // numbers of significant digits in the file with Gaussian density bank, the basis set is saved
        // once per chemical element, so its higher precision has little effect on the file size
        const int BASIS_PRECISION = 13;
        const int COEFFICIENT_PRECISION = 8;

        // the shortest form of a number, e.g. 1.5e-5 instead of 1.5000000e-05
        string compactNumber(double value, int precision)
        {
            char buffer[64];
            snprintf(buffer, sizeof(buffer), "%.*g", precision, value);
            string s(buffer);
            size_t e = s.find('e');
            if (e == string::npos)
                return s;
            string exponentSign = (s[e + 1] == '-' ? "-" : "");
            size_t firstDigit = s.find_first_not_of("+-0", e + 1);
            return s.substr(0, e + 1) + exponentSign + s.substr(firstDigit);
        }

        // returns false if the line contains anything else than numbers
        bool lineToNumbers(const string& line, vector<double>& numbers)
        {
            numbers.clear();
            const char* position = line.c_str();
            while (true)
            {
                while (isspace(static_cast<unsigned char>(*position)))
                    position++;
                if (*position == '\0')
                    return true;
                char* end;
                double value = strtod(position, &end);
                if (end == position)
                    return false;
                numbers.push_back(value);
                position = end;
            }
        }
    }

    namespace tham_io {

        void writeGaussianDensityBank(
            const std::string& fName,
            const GaussianDensityBank& bank)
        {
            ofstream out(fName);
            if (!out.good())
                on_error::throwException("cannot write to file '" + fName + "'", __FILE__, __LINE__);

            out << BASIS_SET_NAME_TAG << bank.basisSetName << "\n"
                << "#\n"
                << "# rho(r,theta,phi) = sum_l sum_m R_lm(r) Y_lm(theta,phi), Y_lm - real spherical harmonics normalized to 1, atomic units\n"
                << "# R_lm(r) = sum_k c_lmk chi_lk(r)\n"
                << "# chi_lk(r) = r^l sum_i d_i exp(-a_i r^2), integral of chi_lk^2 r^2 dr is equal to 1\n"
                << "#\n"
                << "# Lines starting with # are comments. The file consists of records E and T, values are separated with single spaces.\n"
                << "#\n"
                << "# E - basis functions chi_lk for a chemical element, given once, before the first atom type of that element:\n"
                << "#   E Z n_0 n_1 ... n_L\n"
                << "#     Z - atomic number, n_l - number of functions with given l, L - the highest l\n"
                << "#   followed by n_0 + n_1 + ... + n_L lines, one per function, sorted by l and then by k:\n"
                << "#     a d                           (2 values) - function with one primitive\n"
                << "#     a_1 g_1 d_1 a_2 g_2 d_2 ...   (3 values per primitive) - contracted function\n"
                << "#     g_i - contraction coefficient from the basis set file, already included in d_i, not needed to calculate chi_lk\n"
                << "#\n"
                << "# T - coefficients c_lmk for an atom type:\n"
                << "#   T Z id\n"
                << "#     Z - atomic number (points to the record E), id - atom type id (the rest of the line)\n"
                << "#   followed by one line for each pair l,m, in the order l = 0,...,L and m = -l,...,l for each l\n"
                << "#   (0,0; 1,-1; 1,0; 1,1; 2,-2; ...), l with n_l = 0 are skipped:\n"
                << "#     c_lm1 c_lm2 ... c_lmn_l\n";

            std::set<int> elementsWritten;

            for (const AtomTypeGaussianDensity& type : bank.types)
            {
                auto basisIt = bank.basis.find(type.atomicNumber);
                if (basisIt == bank.basis.end())
                    on_error::throwException("no basis functions for atom type " + type.typeId, __FILE__, __LINE__);
                const vector<vector<GaussianRadialFunction> >& basis = basisIt->second;

                if (elementsWritten.insert(type.atomicNumber).second)
                {
                    out << "E " << type.atomicNumber;
                    for (const auto& functions : basis)
                        out << " " << functions.size();
                    out << "\n";

                    for (const auto& functions : basis)
                        for (const GaussianRadialFunction& f : functions)
                        {
                            bool contracted = f.exponents.size() > 1;
                            for (size_t i = 0; i < f.exponents.size(); i++)
                            {
                                out << (i > 0 ? " " : "") << compactNumber(f.exponents[i], BASIS_PRECISION);
                                if (contracted)
                                    out << " " << compactNumber(f.contractionCoefficients[i], BASIS_PRECISION);
                                out << " " << compactNumber(f.radialCoefficients[i], BASIS_PRECISION);
                            }
                            out << "\n";
                        }
                }

                if (type.coefficients.size() != basis.size())
                    on_error::throwException("inconsistent basis set and coefficients for atom type " + type.typeId, __FILE__, __LINE__);

                out << "T " << type.atomicNumber << " " << type.typeId << "\n";
                for (size_t l = 0; l < basis.size(); l++)
                {
                    if (basis[l].empty())
                        continue;
                    if (type.coefficients[l].size() != 2 * l + 1)
                        on_error::throwException("invalid number of coefficients for atom type " + type.typeId, __FILE__, __LINE__);
                    for (const vector<double>& row : type.coefficients[l])
                    {
                        if (row.size() != basis[l].size())
                            on_error::throwException("invalid number of coefficients for atom type " + type.typeId, __FILE__, __LINE__);
                        for (size_t k = 0; k < row.size(); k++)
                            out << (k > 0 ? " " : "") << compactNumber(row[k], COEFFICIENT_PRECISION);
                        out << "\n";
                    }
                }
            }

            out.close();
            if (out.fail())
                on_error::throwException("error when writing file '" + fName + "'", __FILE__, __LINE__);
        }

        void readGaussianDensityBank(
            const std::string& fName,
            GaussianDensityBank& bank)
        {
            bank = GaussianDensityBank();

            ifstream in(fName);
            if (!in.good())
                on_error::throwException("cannot read file '" + fName + "'", __FILE__, __LINE__);

            string line;
            int lineNumber = 0;

            auto error = [&](const string& message)
            {
                on_error::throwException(message + ", line " + to_string(lineNumber) + " of file '" + fName + "'", __FILE__, __LINE__);
            };

            // reads next line which is not a comment nor an empty line
            auto nextLine = [&]() -> bool
            {
                while (getline(in, line))
                {
                    lineNumber++;
                    // file with Windows line endings read on another system
                    if (!line.empty() && line.back() == '\r')
                        line.pop_back();
                    if (line.compare(0, BASIS_SET_NAME_TAG.size(), BASIS_SET_NAME_TAG) == 0)
                        bank.basisSetName = line.substr(BASIS_SET_NAME_TAG.size());
                    if (line.find_first_not_of(" \t") != string::npos && line[0] != '#')
                        return true;
                }
                return false;
            };

            vector<double> numbers;
            auto nextNumbers = [&]()
            {
                if (!nextLine())
                    error("unexpected end of file");
                if (!lineToNumbers(line, numbers))
                    error("expected numbers");
            };

            while (nextLine())
            {
                stringstream ss(line);
                string recordType;
                int atomicNumber = 0;
                ss >> recordType >> atomicNumber;
                if ((recordType != "E" && recordType != "T") || ss.fail() || atomicNumber <= 0)
                    error("expected record E or T with atomic number");

                if (recordType == "E")
                {
                    if (bank.basis.count(atomicNumber) > 0)
                        error("repeated basis functions for the same chemical element");
                    vector<int> nFunctions;
                    int n;
                    while (ss >> n)
                        nFunctions.push_back(n);
                    if (nFunctions.empty() || !ss.eof())
                        error("expected numbers of basis functions");

                    vector<vector<GaussianRadialFunction> >& basis = bank.basis[atomicNumber];
                    basis.resize(nFunctions.size());
                    for (size_t l = 0; l < nFunctions.size(); l++)
                        for (int k = 0; k < nFunctions[l]; k++)
                        {
                            nextNumbers();
                            GaussianRadialFunction f;
                            if (numbers.size() == 2)
                            {
                                f.exponents.push_back(numbers[0]);
                                f.contractionCoefficients.push_back(1.0);
                                f.radialCoefficients.push_back(numbers[1]);
                            }
                            else
                            {
                                if (numbers.empty() || numbers.size() % 3 != 0)
                                    error("invalid number of values in definition of basis function");
                                for (size_t i = 0; i < numbers.size(); i += 3)
                                {
                                    f.exponents.push_back(numbers[i]);
                                    f.contractionCoefficients.push_back(numbers[i + 1]);
                                    f.radialCoefficients.push_back(numbers[i + 2]);
                                }
                            }
                            for (double exponent : f.exponents)
                                if (!(exponent > 0))
                                    error("expected positive exponent");
                            basis[l].push_back(f);
                        }
                }
                else
                {
                    auto basisIt = bank.basis.find(atomicNumber);
                    if (basisIt == bank.basis.end())
                        error("no basis functions defined for the atom type");
                    const vector<vector<GaussianRadialFunction> >& basis = basisIt->second;

                    AtomTypeGaussianDensity type;
                    type.atomicNumber = atomicNumber;
                    // the id is the rest of the line after a single space, it can contain spaces (also at the end)
                    ss.get();
                    getline(ss, type.typeId);
                    if (type.typeId.empty())
                        error("missing atom type id");

                    type.coefficients.resize(basis.size());
                    for (size_t l = 0; l < basis.size(); l++)
                    {
                        type.coefficients[l].resize(2 * l + 1);
                        if (!basis[l].empty())
                            for (vector<double>& row : type.coefficients[l])
                            {
                                nextNumbers();
                                if (numbers.size() != basis[l].size())
                                    error("invalid number of coefficients");
                                row = numbers;
                            }
                    }
                    bank.types.push_back(type);
                }
            }
        }

        std::string fileName2AtomTypeId(const std::string& fName)
        {
            // strip directory part if present
            string name = fName;
            size_t lastSeparator = name.find_last_of("/\\");
            if (lastSeparator != string::npos)
                name = name.substr(lastSeparator + 1);

            // strip "type_" prefix
            const string prefix = "type_";
            if (name.compare(0, prefix.size(), prefix) == 0)
                name = name.substr(prefix.size());

            // replace encoded characters with original ones
            const vector<pair<string, char> > replacements = { {"(st)", '*'}, {"(ls)", '<'}, {"(gt)", '>'} };
            string typeId;
            size_t pos = 0;
            while (pos < name.size())
            {
                bool replaced = false;
                for (const auto& r : replacements)
                    if (name.compare(pos, r.first.size(), r.first) == 0)
                    {
                        typeId += r.second;
                        pos += r.first.size();
                        replaced = true;
                        break;
                    }
                if (!replaced)
                    typeId += name[pos++];
            }
            return typeId;
        }

        std::string typeId2FileName(const std::string& typeId)
        {
            string fileName = "type_";
            for (char c : typeId)
            {
                if (c == '*')
                    fileName += "(st)";
                else if (c == '<')
                    fileName += "(ls)";
                else if (c == '>')
                    fileName += "(gt)";
                else
                    fileName += c;
            }
            return fileName;
        }


        void readAtomTypeElectronDensity(
            const std::string& fName,
            std::vector<double>& electronDensity,
            int& angularGridSize,
            int& radialGridSize,
            int& atomicNumber)
        {
            ifstream in(fName);
            if (!in.good())
                on_error::throwException("cannot read file '" + fName + "'", __FILE__, __LINE__);
            string s;
            in >> s >> s >> atomicNumber >> s >> s >> angularGridSize >> s >> s >> radialGridSize;
            int gridSize = angularGridSize * radialGridSize;
            electronDensity.clear();
            electronDensity.resize(gridSize);

            for (int i = 0; i < gridSize; i++)
                in >> electronDensity[i];

            in.close();

        }

    }

}
