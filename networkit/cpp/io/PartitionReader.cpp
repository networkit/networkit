/*
 * PartitionReader.cpp
 *
 *  Created on: 15.02.2013
 *      Author: Christian Staudt
 */

#include <charconv>
#include <stdexcept>

#include <networkit/io/PartitionReader.hpp>

namespace NetworKit {

Partition PartitionReader::read(std::string_view path) {

    std::ifstream file(path.data());

    // check if file readable
    if (!file) {
        throw std::runtime_error("invalid clustering file");
    }

    Partition zeta(0);

    std::string line;
    index omega = 0;
    while (std::getline(file, line)) {
        if (line.starts_with('*') || line.starts_with('#'))
            continue;

        const char *first = line.data();
        const char *last = first + line.size();
        while (first != last && (*first == ' ' || *first == '\t' || *first == '\r')) {
            ++first;
        }
        if (first != last && *first == '+') {
            ++first;
        }
        index c = 0;
        auto result = std::from_chars(first, last, c);
        if (result.ec != std::errc()
            || (result.ptr != last && *result.ptr != ' ' && *result.ptr != '\t'
                && *result.ptr != '\r')) {
            throw std::runtime_error("Error in parsing file - invalid cluster id");
        }
        // extend the partition by one entry and store the cluster id
        zeta[zeta.extend()] = c;
        if (c != none) {
            omega = std::max(c, omega);
        }
    }

    zeta.setUpperBound(omega + 1);

    return zeta;
}

} /* namespace NetworKit */
