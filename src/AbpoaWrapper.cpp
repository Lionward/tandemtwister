#include "include/AbpoaWrapper.hpp"
#include <cstdlib>
#include <cstdint>

// abpoa.h is a C header and has some static functions that we don't use, so I switch off this warning only for it
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-function"
extern "C" {
#include "abpoa.h"
}
#pragma GCC diagnostic pop


namespace tandemtwister {

    static uint8_t base_to_abpoa(char base) {
        /**
         * Convert a base to the abPOA encoding
         * @param base: The base
         * @return: 0 for A, 1 for C, 2 for G, 3 for T (and U), 4 for everything else
         */
        switch (base) {
            case 'A':
            case 'a':
                return 0;
            case 'C':
            case 'c':
                return 1;
            case 'G':
            case 'g':
                return 2;
            case 'T':
            case 't':
            case 'U':
            case 'u':
                return 3;
            default:
                return 4;
        }
    }


    std::vector<std::string> abpoa_consensus(const std::vector<std::string>& sequences, int max_cons) {
        /**
         * Build the consensus sequence(s) of a set of sequences with abPOA
         * @param sequences: The cut reads
         * @param max_cons: The maximum number of consensus sequences (1 or 2)
         * @return: The consensus sequences (empty if there are no sequences or abPOA fails)
         */
        std::vector<std::string> consensus_seqs;
        if (sequences.empty() || max_cons < 1) {
            return consensus_seqs;
        }

        // encode the sequences for abPOA
        const int n_seqs = static_cast<int>(sequences.size());
        std::vector<int> seq_lens(n_seqs);
        std::vector<uint8_t*> bseqs(n_seqs);
        for (int i = 0; i < n_seqs; ++i) {
            seq_lens[i] = static_cast<int>(sequences[i].size());
            bseqs[i] = static_cast<uint8_t*>(std::malloc(sequences[i].size()));
            if (!bseqs[i]) {
                for (int j = 0; j < i; ++j) {
                    std::free(bseqs[j]);
                }
                return consensus_seqs;
            }
            for (size_t j = 0; j < sequences[i].size(); ++j) {
                bseqs[i][j] = base_to_abpoa(sequences[i][j]);
            }
        }

        abpoa_t* ab = abpoa_init();
        abpoa_para_t* abpt = abpoa_init_para();
        if (!ab || !abpt) {
            for (int i = 0; i < n_seqs; ++i) {
                std::free(bseqs[i]);
            }
            if (ab) {
                abpoa_free(ab);
            }
            if (abpt) {
                abpoa_free_para(abpt);
            }
            return consensus_seqs;
        }

        // the default scoring of abPOA is used, we only ask for the consensus and not for the msa
        // with max_n_cons = 2 abPOA splits the reads in two groups if there are two alleles,
        // min_freq is the minimum fraction of reads a group needs to get its own consensus
        abpt->out_msa = 0;
        abpt->out_cons = 1;
        abpt->use_qv = 0;
        abpt->progressive_poa = 0;
        abpt->max_n_cons = (max_cons > 2) ? 2 : max_cons;
        abpt->min_freq = 0.25;
        abpt->verbose = 0;
        abpoa_post_set_para(abpt);

        int ret = abpoa_msa(ab, abpt, n_seqs, nullptr, seq_lens.data(), bseqs.data(), nullptr, nullptr);
        for (int i = 0; i < n_seqs; ++i) {
            std::free(bseqs[i]);
        }

        if (ret == 0 && ab->abc && ab->abc->n_cons > 0) {
            // decode the consensus back to bases
            const char abpoa_to_base[5] = {'A', 'C', 'G', 'T', 'N'};
            for (int i = 0; i < ab->abc->n_cons; ++i) {
                std::string consensus_seq;
                consensus_seq.reserve(ab->abc->cons_len[i]);
                for (int j = 0; j < ab->abc->cons_len[i]; ++j) {
                    uint8_t base = ab->abc->cons_base[i][j];
                    consensus_seq += (base < 5) ? abpoa_to_base[base] : 'N';
                }
                consensus_seqs.push_back(std::move(consensus_seq));
            }
        }

        abpoa_free(ab);
        abpoa_free_para(abpt);
        return consensus_seqs;
    }

}
