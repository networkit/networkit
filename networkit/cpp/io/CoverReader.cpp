
#include <networkit/io/CoverReader.hpp>

#include <fstream>
#include <sstream>
#include <stdexcept>

namespace NetworKit {

Cover CoverReader::read(std::string_view path, Graph &G) {
    std::ifstream file;
    file.open(path.data());
    if (!file.good()) {
        throw std::runtime_error("unable to read from file");
    }
    Cover communities(G.upperNodeIdBound());
    std::string line;
    count i = 0;
    node current;

    while (std::getline(file, line)) {
        if (!line.starts_with('#')) {
            communities.setUpperBound(i + 1);
            std::stringstream linestream(line);
            while (linestream >> current) {
                if (current >= G.upperNodeIdBound()) {
                    // addToSubset's guard is debug-only; an out-of-range id
                    // would write out of bounds in release. EdgeListCoverReader
                    // validates the same way.
                    throw std::runtime_error("Node id in the input too large");
                }
                communities.addToSubset(i, current);
            }
            ++i;
        }
    }

    file.close();
    return communities;
}

} // namespace NetworKit
