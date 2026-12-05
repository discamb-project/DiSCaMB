#include "discamb/IO/csv_io.h" 
#include "discamb/BasicUtilities/on_error.h"

#include <fstream>

using namespace std;

namespace discamb{
	namespace csv_io{
        vector< vector<string> > read(
            const string& filename,
            char delimiter)
        {
            std::ifstream in(filename, std::ios::binary);
            if (!in) 
                on_error::throwException("Cannot open file: " + filename, __FILE__, __LINE__);

            vector< vector<string> > table;
            vector<string> row;
            std::string field;
            bool inQuotes = false;
            bool fieldStarted = false;   // distinguishes an empty last line from an empty field
            char c;

            // Skip UTF-8 BOM if present
            if (in.peek() == 0xEF) {
                char bom[3];
                in.read(bom, 3);
                if (!(static_cast<unsigned char>(bom[1]) == 0xBB &&
                    static_cast<unsigned char>(bom[2]) == 0xBF)) {
                    in.seekg(0);
                }
            }

            auto endField = [&] {
                row.push_back(std::move(field));
                field.clear();
                fieldStarted = false;
                };
            auto endRow = [&] {
                endField();
                table.push_back(std::move(row));
                row.clear();
                };

            while (in.get(c)) {
                if (inQuotes) {
                    if (c == '"') {
                        if (in.peek() == '"') {      // escaped quote ""
                            field += '"';
                            in.get();
                        }
                        else {
                            inQuotes = false;        // closing quote
                        }
                    }
                    else {
                        field += c;                  // includes delimiters and newlines
                    }
                }
                else {
                    if (c == '"') {
                        inQuotes = true;
                        fieldStarted = true;
                    }
                    else if (c == delimiter) {
                        endField();
                        fieldStarted = true;         // the next field exists, even if empty
                    }
                    else if (c == '\r') {
                        if (in.peek() == '\n') in.get();
                        endRow();
                    }
                    else if (c == '\n') {
                        endRow();
                    }
                    else {
                        field += c;
                        fieldStarted = true;
                    }
                }
            }

            if (inQuotes) {
                on_error::throwException("Unterminated quoted field in: " + filename, __FILE__, __LINE__);
            }
            // Flush the last row if the file doesn't end with a newline
            if (fieldStarted || !field.empty() || !row.empty()) {
                endRow();
            }

            return table;
        }
	}
}
