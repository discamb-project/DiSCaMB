#include "discamb/IO/cif_io.h"
#include <iostream>
#include <fstream>
#include <filesystem>

using namespace discamb;
using namespace std;



int main(int argc, char *argv[])
{
    if(argc < 2)
    {
        cout << "Usage: " << argv[0] << " <cif_file>" << endl;
        return 1;
    }

    vector<cif_io::DataSet> dataSets;

    cif_io::readCif(argv[1], dataSets);

    if(dataSets.empty())
    {
        cout << "No data sets found in the CIF file." << endl;
        return 1;
    }

    if(dataSets[0].key_value_items.count("_shelx_res_file")==0)
    {
        cout << "No _shelx_res_file key found in the CIF file." << endl;
        return 1;
    }

    string resFile = dataSets[0].key_value_items["_shelx_res_file"];
    string resFileName = std::filesystem::path(argv[1]).stem().string() + ".res";
    ofstream out(resFileName);
    if(!out)
    {
        cout << "Failed to open output file: " << resFileName << endl;
        return 1;
    }
    out << resFile;
    out.close();
}
