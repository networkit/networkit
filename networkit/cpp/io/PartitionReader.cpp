/*
 * PartitionReader.cpp
 *
 *  Created on: 15.02.2013
 *      Author: Christian Staudt
 */

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <stdexcept>
#include <string_view>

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

        // The cluster id is the first token of the line; later columns are ignored.
        constexpr std::string_view whitespace = " \t\r";
        const std::string_view text = line;
        const std::size_t tokenBegin = std::min(text.find_first_not_of(whitespace), text.size());
        const std::string_view token =
            text.substr(tokenBegin, text.find_first_of(whitespace, tokenBegin) - tokenBegin);

        index c = none;
        // -1 marks an unassigned element, like none.
        if (token != "-1") {
            const std::string_view digits = token.starts_with('+') ? token.substr(1) : token;
            const char *digitsEnd = digits.data() + digits.size();
            const auto [ptr, ec] = std::from_chars(digits.data(), digitsEnd, c);
            if (ec != std::errc() || ptr != digitsEnd) {
                throw std::runtime_error("Error in parsing file - invalid cluster id");
            }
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
