#include <vector>
#include <string>

namespace discamb{
	namespace csv_io{
        std::vector<std::vector<std::string>> read(const std::string& filename, char delimiter = ',');
	}
}
