#pragma once
#include "dna.hpp"

// Position-binned upstream 4-mers. A motif must discriminate starts from
// alternatives in the other half of the training genes before it is used.
constexpr int motif_sites = 16;
struct MotifExample {
    array<uint16_t,motif_sites> words;
    int fold;
};
int word4(const Bases &c,int p) {
    if (p < 0 || (c[p] | c[p+1]) >= 64) return 256;
    return (c[p]<<2)+(c[p+1]&3);
}
MotifExample read_motif(const Bases &c,int i,int gap,int fold) {
    MotifExample ex;
    ex.fold = fold;
    for (int k = 0; k < motif_sites; ++k) ex.words[k] = word4(c,i-gap-k-4);
    return ex;
}
using WordMask = array<array<uint8_t,257>,4>;
struct LearnedMotif {
    WordMask mask{};
    float hit = 0, miss = 0;
    int gap = 0;
    float score(const Bases &c,int i) const {
        if (!hit || i < gap+4) return 0;
        for (int k = 0; k < motif_sites; ++k)
            if (mask[k/4][word4(c,i-gap-k-4)]) return hit;
        return i >= gap+motif_sites+3 ? miss : 0;
    }
};
WordMask select_words(const vector<MotifExample> &pos,const vector<MotifExample> &neg,int fold) {
    using Histogram = array<array<int,257>,4>;
    Histogram counts[2]{};
    int n[2] = {};
    for (int t = 0; t < 2; ++t) {
        for (const auto &ex : (t ? pos : neg)) {
            if (fold >= 0 && ex.fold != fold) continue;
            ++n[t];
            for (int k = 0; k < motif_sites; ++k) ++counts[t][k/4][ex.words[k]];
        }
    }
    WordMask mask{};
    for (int j = 0; j < 4; ++j) {
        double ratio = double(4*n[1]-counts[1][j][256]+1)/(4*n[0]-counts[0][j][256]+1);
        for (int w = 0; w < 256; ++w) {
            double expected = (counts[0][j][w]+.7)*ratio;
            double excess = counts[1][j][w]-expected;
            if (counts[1][j][w] >= 4 && excess > 3.*std::sqrt((1+ratio)*(1+expected)) &&
                counts[1][j][w] > 1.8*expected)
                mask[j][w] = 1;
        }
    }
    return mask;
}
LearnedMotif fit_words(const vector<MotifExample> &pos,const vector<MotifExample> &neg,int gap) {
    LearnedMotif result;
    if (pos.size() < 100 || neg.size() < 140) return result;
    double hits[2] = {1.5,1.5};
    for (int fold = 0; fold < 2; ++fold) {
        auto mask = select_words(pos,neg,fold);
        for (int t = 0; t < 2; ++t)
            for (const auto &ex : (t ? pos : neg)) if (ex.fold != fold) {
                for (int k = 0; k < motif_sites; ++k)
                    if (mask[k/4][ex.words[k]]) { ++hits[t]; break; }
            }
    }
    double p = hits[1]/(pos.size()+3), q = hits[0]/(neg.size()+3);
    double se = std::sqrt(p*(1-p)/pos.size()+q*(1-q)/neg.size());
    if (p-q < std::max(.055,3.8*se) || p < 1.55*q) return result;
    result.gap = gap;
    result.hit = std::min(3.8,std::log(p/q));
    result.miss = std::max(-1.6,std::log((1-p)/(1-q)));
    result.mask = select_words(pos,neg,-1);
    return result;
}
