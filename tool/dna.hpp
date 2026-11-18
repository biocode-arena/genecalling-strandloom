#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using std::array;
using std::string;
using std::vector;
using Bases = vector<uint8_t>;
constexpr int TAA = 48, TAG = 50, TGA = 56;
constexpr int ATG = 14, GTG = 46, TTG = 62;
constexpr char amino_alphabet[] = "ACDEFGHIKLMNPQRSTVWY*";
constexpr char standard_code[] = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
const auto amino_class = [] {
    array<int,64> result{};
    for (int w = 0; w < 64; ++w)
        result[w] = std::find(amino_alphabet,amino_alphabet+21,standard_code[w])-amino_alphabet;
    return result;
}();
constexpr int reverse_codon(int w) {
    return ((3-(w&3))<<4) + ((3-((w>>2)&3))<<2) + (3-(w>>4));
}
const auto reverse_codons = [] {
    array<uint8_t,65> reverse{};
    for (int w = 0; w < 64; ++w) reverse[w] = reverse_codon(w);
    reverse[64] = 64;
    return reverse;
}();
bool is_stop(int c, int sense) { return c != sense && (c == TAA || c == TAG || c == TGA); }
// The remaining, low-prior initiators are CTG, ATT, ATC and ATA.
constexpr int start_codons[] = {ATG, GTG, TTG, 30, 15, 13, 12};
const auto start_types = [] {
    array<int8_t,65> types{};
    types.fill(-1);
    for (int t = 0; t < 7; ++t) types[start_codons[t]] = t;
    return types;
}();
int start_type(int c) { return start_types[c]; }

struct Contig {
    string name;
    int offset = 0, original_length = 0;
    Bases bases, codons[2];
    int length = 0;
    static constexpr int code_window = 2000;
    Bases standard_blocks;
    int inferred_sense = -1;
    bool stops(int o,int i,int sense) const {
        int w = codons[o][i];
        if (w != sense || standard_blocks.empty()) return is_stop(w,sense);
        int bp = o ? size()-1-i : i;
        return standard_blocks[bp/code_window] != 0;
    }
    int size() const { return length; }
    void prepare() {
        length = static_cast<int>(bases.size());
        for (auto &c : codons) c.assign(length+3,64);
        for (int i = 0; i+2 < length; ++i) {
            int w = (bases[i] | bases[i+1] | bases[i+2]) < 4 ?
                     16*bases[i]+4*bases[i+1]+bases[i+2] : 64;
            codons[0][i] = w;
            codons[1][length-i-3] = reverse_codons[w];
        }
        Bases().swap(bases);
    }
};
vector<Contig> read_fasta(const string &path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open input FASTA");
    array<uint8_t, 256> enc;
    enc.fill(4);
    for (int i = 0; i < 4; ++i) enc["ACGT"[i]] = enc["acgt"[i]] = i;
    vector<Contig> contigs;
    string line;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            auto b = line.find_first_not_of(" \t\r\v\f", 1);
            if (b == string::npos) throw std::runtime_error("empty contig identifier");
            contigs.emplace_back();
            contigs.back().name = line.substr(b, line.find_first_of(" \t\r\v\f", b)-b);
        } else {
            if (contigs.empty()) throw std::runtime_error("sequence before FASTA header");
            for (unsigned char ch : line)
                if (ch > 32) contigs.back().bases.push_back(enc[ch]);
        }
    }
    if (file.bad()) throw std::runtime_error("error reading FASTA");
    vector<Contig> pieces;
    pieces.reserve(contigs.size());
    for (auto &s : contigs) {
        int n = static_cast<int>(s.bases.size()), begin = 0;
        s.original_length = n;
        auto piece = [&](int end) {
            if (end <= begin) return;
            pieces.emplace_back();
            auto &p = pieces.back();
            p.name = s.name; p.offset = begin; p.original_length = n;
            p.bases.assign(s.bases.begin()+begin,s.bases.begin()+end);
        };
        for (int i = 0; i < n;) {
            if (s.bases[i] != 4) { ++i; continue; }
            int j = i+1;
            while (j < n && s.bases[j] == 4) ++j;
            if (j-i >= 24) { piece(i); begin = j; }
            i = j;
        }
        if (!begin) pieces.push_back(std::move(s));
        else piece(n);
    }
    for (auto &s : pieces) s.prepare();
    return pieces;
}

struct Gene {
    int l, r, ori;
    float score;
    int length() const { return r-l; }
    int begin(int n) const { return ori ? n-r : l; }
    int end(int n) const { return ori ? n-l : r; }
};
using Calls = vector<vector<Gene>>;

Gene make_gene(int b, int e, int o, int n, double score) {
    return {o ? n-e : b, o ? n-b : e, o, static_cast<float>(score)};
}
