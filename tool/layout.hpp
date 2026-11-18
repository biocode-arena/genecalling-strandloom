#pragma once
#include "dna.hpp"

// The chain can score close neighbors exactly, with a constant baseline for
// distant predecessors. Rows distinguish tandem, convergent and divergent CDS.
constexpr int gap_span = 180, overlap_span = 125;
struct Layout {
    array<array<float,gap_span+overlap_span+1>,3> link{};
    double compact = 0;
    double count = 0;
    Layout() {
        for (int d = -overlap_span; d <= gap_span; ++d)
            for (int t = 0; t < 3; ++t)
                link[t][d+overlap_span] = (t == 0 ? 1.8*std::max(0.,1.-std::max(0,d)/60.) : 0)
                                          -.22*std::max(0,-d-4) - (t == 2 && d < 0 ? 2 : 0);
    }
};

Layout fit_layout(const Calls &calls, const vector<int> &group) {
    array<array<double,gap_span+overlap_span+1>,3> hist{};
    double total = 0, tandem = 0, count = 0;
    for (int k : group) {
        const auto &v = calls[k];
        count += v.size();
        for (size_t j = 1; j < v.size(); ++j) {
            int gap = v[j].l-v[j-1].r;
            int t = v[j].ori == v[j-1].ori ? 0 : 1+v[j-1].ori;
            ++total;
            tandem += t == 0;
            if (-overlap_span <= gap && gap <= gap_span) ++hist[t][gap+overlap_span];
        }
    }
    double same = (tandem+1.6)/(total+2.4);
    Layout fit;
    fit.count = count;
    fit.compact = std::clamp((same-.74)/.23,0.,1.)/(1.+count/180.);
    for (int t = 0; t < 3; ++t) {
        for (int d = -overlap_span; d <= gap_span; ++d) {
            double sign = std::log(2*(t == 0 ? same : 1-same));
            double link = sign*std::max(0.,1.-std::max(0,d)/double(gap_span));
            if (t == 0) link += 1.6*std::max(0.,1.-std::max(0,d)/65.);
            if (d < 0) {
                if (t == 2) link -= 2.4;
                link -= (t == 2 ? .23 : .15-.035*fit.compact)*std::max(0,-d-4);
            }
            if (d >= -24 && d <= 60) {
                int i = d+overlap_span;
                double local = std::accumulate(hist[t].begin()+i-6,hist[t].begin()+i+7,0.)/13.;
                double pseudo = t == 0 && (d == -1 || d == -4) ? 2.8 : 1.8;
                link += std::clamp(std::log((hist[t][i]+pseudo)/(local+1.8)),-1.,2.);
            }
            fit.link[t][d+overlap_span] = link;
        }
    }
    return fit;
}

struct LocalStrand {
    vector<array<float,2>> log_odds;
    LocalStrand(const vector<Gene> &genes,int n) {
        constexpr int block = 512;
        int bins = 1+n/block;
        vector<array<double,2>> counts(bins+1);
        for (const auto &g : genes) {
            int mid = (g.l+g.r)/2/block;
            counts[mid+1][g.ori] += std::clamp(g.length()/400.,.4,1.5);
        }
        for (int j = 0; j < bins; ++j)
            for (int o = 0; o < 2; ++o) counts[j+1][o] += counts[j][o];
        log_odds.resize(bins);
        for (int j = 0; j < bins; ++j) {
            double x[2];
            for (int o = 0; o < 2; ++o)
                x[o] = .8 + counts[std::min(bins,j+8)][o]-counts[std::max(0,j-7)][o];
            for (int o = 0; o < 2; ++o) log_odds[j][o] = std::log(2*x[o]/(x[0]+x[1]));
        }
    }
    float at(int l,int r,int o) const { return log_odds[(l+(r-l)/2)/512][o]; }
};
