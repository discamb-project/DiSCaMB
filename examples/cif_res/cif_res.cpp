#include "discamb/IO/structure_io.h"
#include "discamb/CrystalStructure/Crystal.h"

#include <algorithm>
#include <cctype>
#include <exception>
#include <filesystem>
#include <iostream>
#include <string>

/*
Converts crystal structure between CIF and SHELX res formats.
The direction of conversion is chosen based on the input file extension:
    .cif        -> .res
    .res / .ins -> .cif

usage:
    cif_res <input file> [output file]

If the output file is not given, it is created next to the input file,
with the same name and the extension changed (.cif -> .res, .res/.ins -> .cif).
*/

using namespace discamb;
using namespace std;

namespace fs = std::filesystem;

namespace {

    string lowercaseExtension(
        const string& fileName)
    {
        string extension = fs::path(fileName).extension().string();
        transform(extension.begin(), extension.end(), extension.begin(),
            [](unsigned char c) { return static_cast<char>(tolower(c)); });
        return extension;
    }

    void printUsage(
        const string& programName)
    {
        cout << "Converts crystal structure from CIF to SHELX res format or from SHELX res/ins to CIF,\n"
             << "depending on the input file extension.\n\n"
             << "usage:\n"
             << "    " << programName << " <input file (.cif, .res or .ins)> [output file]\n\n"
             << "If the output file is not given, it is created next to the input file\n"
             << "with the extension changed (.cif -> .res, .res/.ins -> .cif).\n";
    }
}

int main(int argc, char* argv[])
{
    try
    {
        if (argc < 2 || argc > 3)
        {
            printUsage(fs::path(argv[0]).filename().string());
            return 1;
        }

        string inputFile = argv[1];
        string inputExtension = lowercaseExtension(inputFile);

        string defaultOutputExtension;
        if (inputExtension == ".cif")
            defaultOutputExtension = ".res";
        else if (inputExtension == ".res" || inputExtension == ".ins")
            defaultOutputExtension = ".cif";
        else
        {
            cerr << "Unsupported input file extension '" << inputExtension << "', expected .cif, .res or .ins\n";
            return 1;
        }

        if (!fs::exists(inputFile))
        {
            cerr << "Input file '" << inputFile << "' does not exist\n";
            return 1;
        }

        string outputFile;
        if (argc == 3)
            outputFile = argv[2];
        else
            outputFile = fs::path(inputFile).replace_extension(defaultOutputExtension).string();

        string outputExtension = lowercaseExtension(outputFile);
        if (outputExtension != defaultOutputExtension &&
            !(defaultOutputExtension == ".res" && outputExtension == ".ins"))
        {
            cerr << "Output file '" << outputFile << "' should have extension "
                 << (defaultOutputExtension == ".res" ? ".res or .ins" : ".cif") << "\n";
            return 1;
        }

        // structure_io chooses the format by (case sensitive) extension,
        // the extensions are already validated case-insensitively above
        if (fs::path(inputFile).extension().string() != inputExtension ||
            fs::path(outputFile).extension().string() != outputExtension)
        {
            cerr << "Please use lowercase file extensions (.cif, .res, .ins)\n";
            return 1;
        }

        Crystal crystal;
        structure_io::read_structure(inputFile, crystal);

        if (crystal.atoms.empty())
        {
            cerr << "No atoms found in '" << inputFile << "'\n";
            return 1;
        }

        structure_io::write_structure(outputFile, crystal);

        cout << "Converted '" << inputFile << "' (" << crystal.atoms.size() << " atoms) to '" << outputFile << "'\n";
    }
    catch (const exception& e)
    {
        cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
