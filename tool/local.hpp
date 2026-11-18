#pragma once
#include "coding.hpp"

// Phase-independent composition in a neighborhood. Counts from both strands
// share one table. Global shrinkage keeps a single short fragment from
// serving as its own well-determined background.
struct LocalBackground {
    static constexpr int block = 512;
    vector<array<float,65>> adjustment;
    vector<float> stop_delta;
    LocalBackground(const Contig &s,const Distribution &whole,int sense) {
        int n = s.size();
        int bins = 1+n/block;
        adjustment.resize(bins);
        stop_delta.resize(bins);
        array<int,65> hist{};
        int l = 0, r = 0, total = 0;
        double p_stop = whole.single[TAA]+(sense==TAG ? 0 : whole.single[TAG])+
                                          (sense==TGA ? 0 : whole.single[TGA]);
        auto count = [&](int i,int d) {
            int w = s.codons[0][i];
            if (w < 64) { hist[w] += d; hist[reverse_codons[w]] += d; total += 2*d; }
        };
        for (int j = 0; j < bins; ++j) {
            int center = j*block+block/2;
            while (r < std::min(n-2,center+1500)) count(r++,1);
            while (l < r && l < center-1500) count(l++,-1);
            double local_stop = 0, kl = 0;
            for (int c = 0; c < 64; ++c) {
                double freq = (hist[c]+2000*whole.single[c])/(total+2000.);
                adjustment[j][c] = std::log(freq/whole.single[c]);
                kl += freq*adjustment[j][c];
                if (is_stop(c,sense)) local_stop += freq;
            }
            double excess = std::max(0.,kl*total/6.-5.);
            double reliability = .25+.75*excess/(excess+8.);
            for (auto &x : adjustment[j]) x *= reliability;
            stop_delta[j] = reliability*std::log((1-p_stop)/(1-local_stop));
        }
    }
};
