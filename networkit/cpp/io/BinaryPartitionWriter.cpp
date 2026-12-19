#include <fstream>
#include <limits>

#include <networkit/io/BinaryPartitionWriter.hpp>

namespace NetworKit {

BinaryPartitionWriter::BinaryPartitionWriter(uint8_t width) : width(width) {
    if (width != 4 && width != 8) {
        throw std::runtime_error("Only width 4 and 8 are supported");
    }
}

void BinaryPartitionWriter::write(const Partition &zeta, std::string_view path) const {
    if (width == 4 && zeta.upperBound() > std::numeric_limits<uint32_t>::max()) {
        throw std::runtime_error(
            "Error, the upper bound of the given partition cannot be represented by an unsigned "
            "int of width 4. Please use a width of 8.");
    }

    std::ofstream os(path.data(), std::ios::trunc | std::ios::binary);

    os.exceptions(std::ofstream::badbit | std::ofstream::failbit);

    for (index i = 0; i < zeta.numberOfElements(); ++i) {
        index p = zeta[i];
        if (width == 4 && p == none) {
            // index::none does not fit into 4 bytes; use the largest representable
            // id as a reserved "unassigned" marker (the writer above guarantees
            // upperBound <= 2^32 - 1, so real ids are strictly smaller).
            p = std::numeric_limits<uint32_t>::max();
        }

        for (uint8_t w = 0; w < width; ++w) {
            os.put(uint8_t(p));
            p >>= 8;
        }
    }
}

} // namespace NetworKit
