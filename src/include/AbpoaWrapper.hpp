#ifndef AbpoaWrapper_hpp
#define AbpoaWrapper_hpp

#include <vector>
#include <string>

// abPOA (partial order alignment) is used for CLR and ONT reads to build the allele sequence
// from all cut reads of a cluster instead of picking one read as the consensus read.
// the abPOA headers are in src/include/abpoa/ (the bioconda package of abpoa only has the library)

namespace tandemtwister {

    std::vector<std::string> abpoa_consensus(const std::vector<std::string>& sequences, int max_cons = 2);

}

#endif
