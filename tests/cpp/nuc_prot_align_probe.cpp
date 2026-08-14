#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "nuc_prot_align.hpp"

using namespace DeBruijn;

std::string escaped(std::string s) {
    std::string out;
    for (char c : s) {
        if (c == '\n') {
            out += "\\n";
        } else if (c == '\t') {
            out += "\\t";
        } else {
            out.push_back(c);
        }
    }
    return out;
}

void emit(const char* name, const std::string& query, const std::string& subject, int rho, int sigma, int rhofs, const SMatrix& matrix, const GeneticCode& gcode) {
    CCigar_NAtoAA cigar = LclAlignNAtoAA(query.c_str(), query.size(), subject.c_str(), subject.size(), rho, sigma, rhofs, matrix.matrix, gcode);
    TRange qrange = cigar.QueryRange();
    TRange srange = cigar.SubjectRange();
    TCharAlign align = cigar.ToAlign(query.c_str(), subject.c_str());
    std::ostringstream printed;
    cigar.PrintAlign(query.c_str(), subject.c_str(), matrix.matrix, gcode, printed);

    std::cout << name << "\t"
              << query << "\t"
              << subject << "\t"
              << rho << "\t"
              << sigma << "\t"
              << rhofs << "\t"
              << cigar.CigarString(0, query.size()) << "\t"
              << qrange.first << "\t"
              << qrange.second << "\t"
              << srange.first << "\t"
              << srange.second << "\t"
              << align.first << "\t"
              << align.second << "\t"
              << cigar.Score(query.c_str(), subject.c_str(), rho, sigma, rhofs, matrix.matrix, gcode) << "\t"
              << escaped(printed.str()) << "\n";
}

int main() {
    SMatrix blosum62;
    GeneticCode standard_code(1);
    GeneticCode alt_code(2);

    emit("exact_mak", "ATGGCTAAA", "MAK", 11, 1, 15, blosum62, standard_code);
    emit("local_prefix_suffix", "CCCATGGCTAAATTT", "MAK", 11, 1, 15, blosum62, standard_code);
    emit("mismatch_middle", "ATGGATAAA", "MAK", 11, 1, 15, blosum62, standard_code);
    emit("single_base_insertion_low_fs", "ATGCGCTAAA", "MAK", 11, 0, 1, blosum62, standard_code);
    emit("two_base_insertion_low_fs", "ATGCCGCTAAA", "MAK", 11, 0, 1, blosum62, standard_code);
    emit("single_base_deletion_low_fs", "ATGCTAAA", "MAK", 11, 0, 1, blosum62, standard_code);
    emit("alt_start_standard", "TTGGCTAAA", "MAK", 11, 1, 15, blosum62, standard_code);
    emit("alt_start_code2", "ATTGCTAAA", "MAK", 11, 1, 15, blosum62, alt_code);
}
