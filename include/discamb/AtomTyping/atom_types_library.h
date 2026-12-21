#include "AtomType.h"
#include "discamb/AtomTyping/StructureWithDescriptors.h"
#include "json.hpp"


namespace discamb{

namespace atom_types_library{

void atom_types(
    std::vector<AtomType>& atomTypes,
    std::vector<nlohmann::json>& typeData,
    DescriptorsSettings& descriptorsSettings);

void atom_types(
    std::vector<AtomType>& atomTypes,
    DescriptorsSettings& descriptorsSettings);


} // namespace atom_types_library

} // namespace discamb
