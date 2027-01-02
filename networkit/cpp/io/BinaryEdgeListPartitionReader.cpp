#include <algorithm>
#include <fstream>
#include <limits>
#include <utility>
#include <vector>

#include <networkit/io/BinaryEdgeListPartitionReader.hpp>

namespace NetworKit {

BinaryEdgeListPartitionReader::BinaryEdgeListPartitionReader(node firstNode, uint8_t width)
    : firstNode(firstNode), width(width) {
    if (width != 4 && width != 8) {
        throw std::runtime_error("Error: width must be 4 or 8");
    }
}

Partition BinaryEdgeListPartitionReader::read(std::string_view path) {
    return read(std::vector<std::string>(1, path.data()));
}

Partition BinaryEdgeListPartitionReader::read(const std::vector<std::string> &paths) {
    Partition zeta(0);

    if (!paths.empty()) {
        std::ifstream is;

        count file_index = 0;

        auto next_input = [&]() {
            is.close();
            if (file_index < paths.size()) {
                is.open(paths[file_index++], std::ios_base::in | std::ios_base::binary);
                is.exceptions(std::ifstream::failbit | std::ifstream::badbit);

                if (!is) {
                    throw std::runtime_error("Error: partition file couldn't be opened");
                }
            }
        };

        auto read_little_endian = [](std::ifstream &is, uint8_t width) -> index {
            index result = 0;
            for (uint8_t i = 0; i < width; ++i) {
                index t = is.get();
                result |= (t << (i * 8));
            }

            return result;
        };

        next_input();

        // Collect the entries first: a node id of a malformed file must not decide the size of the
        // partition before the number of entries is known.
        std::vector<std::pair<index, index>> entries;
        index maxNode = 0;
        while (is.good() && is.is_open()) {
            index u = read_little_endian(is, width);
            index p = read_little_endian(is, width);

            if (u < firstNode) {
                throw std::runtime_error("Error: node smaller than the given firstNode found!");
            }

            u -= firstNode;

            if (width == 4 && p == std::numeric_limits<uint32_t>::max()) {
                // Reserved marker written by BinaryEdgeListPartitionWriter for
                // index::none.
                p = none;
            }

            entries.emplace_back(u, p);
            maxNode = std::max(maxNode, u);

            if (is.is_open() && (is.peek() == std::char_traits<char>::eof() || !is.good())) {
                next_input();
            }
        }

        if (maxNode >= entries.size()) {
            throw std::runtime_error(
                "Error, read less values than there are elements in the partition.");
        } else if (entries.size() > maxNode + 1) {
            throw std::runtime_error(
                "Error, read more values than there are elements in the partition.");
        }

        zeta = Partition(entries.size());
        for (const auto &[u, p] : entries) {
            if (p != none && p >= zeta.upperBound()) {
                zeta.setUpperBound(p + 1);
            }
            zeta[u] = p;
        }
    }

    return zeta;
}

} // namespace NetworKit
