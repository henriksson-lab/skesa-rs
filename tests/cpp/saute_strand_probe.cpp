#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <fstream>
#include <functional>
#include <future>
#include <iostream>
#include <limits>
#include <list>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "DBGraph.hpp"
#include "concurrenthash.hpp"
#include "readsgetter.hpp"

using namespace DeBruijn;

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: saute_strand_probe <reads1.fastq> <reads2.fastq>\n";
        return 2;
    }

    try {
        std::vector<std::string> sra_list;
        std::vector<std::string> file_list{std::string(argv[1]) + "," + argv[2]};
        CReadsGetter reads_getter(sra_list, file_list, 4, false, true);
        auto& reads = reads_getter.Reads();

        CKmerHashCounter counter(reads, 21, 2, 10 * 1000000, true, 4, false);
        counter.GetBranches();
        CDBHashGraph graph(std::move(counter.Kmers()), true);

        const std::vector<std::string> nodes{
            "ACTGCGCCCCGACACCCCGCC",
            "CTGCGCCCCGACACCCCGCCA",
            "TGGCGGGGTGTCGGGGCGCAG",
            "GGCGGGGTGTCGGGGCGCAGC",
            "GGCGGGGTGTCGGGGCGCAGT",
        };

        for (const auto& seq : nodes) {
            auto node = graph.GetNode(seq);
            std::cout << "node " << seq
                      << " valid=" << node.isValid()
                      << " minus=" << node.isMinus()
                      << " abundance=" << graph.Abundance(node)
                      << " plusf=" << graph.PlusFraction(node)
                      << "\n";
            auto successors = graph.GetNodeSuccessors(node);
            std::cout << " raw_successors";
            for (const auto& s : successors) {
                std::cout << " " << graph.GetNodeSeq(s.m_node)
                          << ":" << graph.Abundance(s.m_node)
                          << ":" << s.m_nt
                          << ":" << graph.PlusFraction(s.m_node);
            }
            std::cout << "\n";
        }

        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
