#include <string>
#include "discamb/AtomTyping/atom_types_library.h"

namespace {

const char* const structure_library_atom_types_json_parts[] = {
// part 1 of 1
R"JSON(
{
    "settings": {
        "upgrade unnamed atoms": [
            1
        ],
        "max bond length in aromatic ring": {
            "C,C": 1.45,
            "C,N": 1.41
        }
    },
    "default atomic properties": {
        "planar": "undefined",
        "in 5 or 6 ring": "undefined",
        "in 4 ring": "undefined",
        "in 3 ring": "undefined"
    },
    "default central atom properties": {
        "planar": "undefined",
        "in 5 or 6 ring": "undefined",
        "in 4 ring": "false",
        "in 3 ring": "false"
    },
    "element groups": {
        "R": "C,H,Si",
        "X": "1-120",
        "Nc": "C,N"
    },
    "types": {
        "comment": "----------------------",
        "H_at_C(sp2,Ar)": {
            "atoms and bonds": [
                "H1-C2(X){Ar}-X3(*)"
            ]
        },
        "H_at_C(sp2,!Ar)": {
            "atoms and bonds": [
                "H1-C2(X){!Ar}-X3(*)"
            ]
        },
        "H_at_C_in_alkohole": {
            "atoms and bonds": [
                "H1-C2(2R)-O3-H"
            ]
        },
        "H_in_CX3": {
            "atoms and bonds": [
                "H1-C2(2X)-X3(*)"
            ]
        },
        "H_in_CH3C": {
            "atoms and bonds": [
                "H1-C2(2H,C)"
            ]
        },
        "H_at_C_in_amine": {
            "atoms and bonds": [
                "H1-C2(2R)-N3(2R)"
            ]
        },
        "H_in_C(sp2)-NH2": {
            "atoms and bonds": [
                "H1-N2(H)-C3(2X)"
            ]
        },
        "H_in_C(sp2)-NH-C(sp3)": {
            "atoms and bonds": [
                "H1-N2-C3(3X)       ",
                "   |                ",
                "   C4(2X)           "
            ]
        },
        "H_in_C(sp3)-NH3+": {
            "atoms and bonds": [
                "H1-N2(2H)-C3(3X)"
            ]
        },
        "H-O(*)": {
            "atoms and bonds": [
                "H1-O2(*)"
            ]
        },
        "C_in_C-C=O-N(3)": {
            "atoms and bonds": [
                "C2(*)-C1=O3 ",
                "      |     ",
                "      N4(2X)"
            ]
        },
        "C_in_C(3)-COO-X": {
            "atoms and bonds": [
                "O3(X)-C1=O4 ",
                "      |     ",
                "      C5(2X)"
            ]
        },
        "C_in_C(4)-C(=O)-O ": {
            "atoms and bonds": [
                " O3-C1=O4 ",
                "    |     ",
                "    C5(3X)"
            ]
        },
        "C_in_H-C(ar,6mr)<CC": {
            "atoms and bonds": [
                "H2-C1{6A}(C)-C2{6A,*}<"
            ]
        },
        "C_in_C=C(HC)": {
            "atoms and bonds": [
                ">C2=C1(H){!Ar}-C3(*)"
            ]
        },
        "C_in_>N(!Ar)-C(ar,6mr)<CC": {
            "atoms and bonds": [
                " >N2{!Ar}-C1{6A}-C3{6A,*}<",
                "          |               ",
                "          C4{6A,*}<       "
            ]
        },
        "C(6)-C<": {
            "atoms and bonds": [
                " >C2{6A,*}-C1{6A}-C3{6A,*}<   ",
                "           |                  ",
                "           C4<                "
            ]
        },
        "C_in_N-C(=O)-N": {
            "atoms and bonds": [
                "N2(*)-C1=O3 ",
                "      |     ",
                "      N4(*)"
            ]
        },
        "C_in_CCH2N": {
            "atoms and bonds": [
                "   H4         ",
                "   |          ",
                "H2-C1-N3(*)  ",
                "   |          ",
                "   C5(*)      "
            ]
        },
        "C_in_CH2C-OR": {
            "atoms and bonds": [
                "    H4         ",
                "    |          ",
                " H2-C1-C3(*)      ",
                "    |          ",
                "    O5-R     "
            ]
        },
        "C_in_CCH3": {
            "atoms and bonds": [
                "   H4         ",
                "   |          ",
                "H2-C1-H3      ",
                "   |          ",
                "   C5(*)     "
            ]
        },
        "C_in_H-CC2HN": {
            "atoms and bonds": [
                "     C4(*)      ",
                "     |          ",
                "  H2-C1-C3(*)   ",
                "     |          ",
                "     N5(*)         "
            ]
        },
        "C_in_CHC2-OR": {
            "atoms and bonds": [
                "    C4(*)      ",
                "    |          ",
                " H2-C1-C3(*)      ",
                "    |          ",
                "    O5-R     "
            ]
        },
        "N_C2H": {
            "atoms and bonds": [
                "C2(*)-N1(H){!Ar}-C3(*)"
            ]
        },
        "N_in_NH2-C{!Ar}<": {
            "atoms and bonds": [
                ">C2{!Ar}-N1{!Ar}(H)-H3"
            ]
        },
        "N_in_amine_3": {
            "atoms and bonds": [
                "         C2(*)       ",
                "         |              ",
                "   C6(*)-N1{!Ar}-C5(*) "
            ]
        },
        "N_in_C-NH3": {
            "atoms and bonds": [
                "C2(*)-N1(2H)-H3"
            ]
        },
        "O_in_O=C<": {
            "atoms and bonds": [
                " O1=C2(X)-X3(*)"
            ]
        },
        "O_in_O=C(C)-NX2": {
            "atoms and bonds": [
                "O1=C2-C3(*)   ",
                "   |          ",
                "   N4(2X)     "
            ]
        },
        "O=C(R)-2N": {
            "atoms and bonds": [
                "O1=C2-N3(*) ",
                "   |        ",
                "   N4(*)    "
            ]
        },
        "O(1)_in_carboxylic_acid": {
            "atoms and bonds": [
                " O1=C2(-R)-O3-H"
            ]
        },
        "O(2)_in_carboxylic_acid": {
            "atoms and bonds": [
                " H4-O1-C2{!Ar}(-R)=O3"
            ]
        },
        "O_in_HO-C(4)": {
            "atoms and bonds": [
                " H3-O1-C2(3X)"
            ]
        },
        "O_in_H2O": {
            "atoms and bonds": [
                " H2-O1-H3"
            ]
        }
    }
}
)JSON"
};

inline std::string structure_library_atom_types_json()
{
    std::string result;
    for (const char* part : structure_library_atom_types_json_parts)
        result += part;
    return result;
}


}

namespace discamb{

namespace atom_types_library{

void atom_types(
    std::vector<AtomType>& atomTypes,
    std::vector<nlohmann::json>& typeData,
    DescriptorsSettings& descriptorsSettings)
{
	auto j = nlohmann::json::parse(structure_library_atom_types_json());
}

void atom_types(
    std::vector<AtomType>& atomTypes,
    DescriptorsSettings& descriptorsSettings)
{
	std::vector<nlohmann::json> typeData;
	atom_types(atomTypes, typeData, descriptorsSettings);
	
}


} // namespace atom_types_library

} // namespace discamb
