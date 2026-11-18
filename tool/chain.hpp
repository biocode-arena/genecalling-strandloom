#pragma once
#include "layout.hpp"
#include "parallel.hpp"
vector<Gene> chain(vector<Gene> &genes, const Layout &layout) {
    std::sort(genes.begin(), genes.end(), [](const Gene &a, const Gene &b) {
        if (a.r != b.r) return a.r < b.r;
        if (a.l != b.l) return a.l < b.l;
        return a.ori < b.ori;
    });
    int m = genes.size();
    vector<double> dp(m);
    vector<int> prev(m,-1), best(m+1,-1), ends(m);
    for (int i = 0; i < m; ++i) ends[i] = genes[i].r;
    for (int i = 0; i < m; ++i) {
        const auto &g = genes[i];
        int k = std::lower_bound(ends.begin(), ends.begin()+i, g.l-gap_span) - ends.begin();
        int pred = best[k];
        double high = pred < 0 ? 0 : dp[pred];
        for (int j = k; j < i && ends[j] <= g.l+overlap_span; ++j) {
            const auto &h = genes[j];
            if (h.r == g.r || h.l >= g.l) continue;
            int gap = g.l - h.r;
            if (-gap*3 > 2*std::min(h.length(),g.length())) continue;
            int t = h.ori == g.ori ? 0 : 1+h.ori;
            double link = layout.link[t][gap+overlap_span];
            if (dp[j]+link > high) { high = dp[j]+link; pred = j; }
        }
        dp[i] = high + g.score;
        prev[i] = pred;
        int prior = best[i];
        best[i+1] = (prior < 0 ? dp[i] > 0 : dp[i] > dp[prior]) ? i : prior;
    }
    vector<Gene> selected;
    for (int k = best[m]; k >= 0; k = prev[k]) selected.push_back(genes[k]);
    std::reverse(selected.begin(), selected.end());
    return selected;
}

vector<Gene> initial_genes(const Contig &s, int sense, const array<float,65> &prior,double length_weight,int threads) {
    int n = s.size();
    auto genes = scan_frames(threads,[&](int o,int f,vector<Gene> &candidates) {
        const auto &c = s.codons[o];
        if (f+3 > n) return;
        int end = n-(n-f)%3;
        double bias = 0;
        for (int i = end-3; i >= f; i -= 3) {
            if (s.stops(o,i,sense)) { end = i; bias = 0; continue; }
            if (c[i] == 64) { bias -= .7; continue; }
            int k = start_type(c[i]);
            if (((k >= 0 && k < 3) || i == f) && end+3-i >= 90) {
                int e = std::min(end+3, n-(n-f)%3);
                int len = e-i;
                double v = len*length_weight + bias - 8 + (k==0 ? 1.4 : 0);
                if (v > -1) candidates.push_back(make_gene(i,e,o,n,v));
            }
            bias += .53*prior[c[i]]
                  + ((c[i]/16 == 0 || c[i]/16 == 2) ? .055 : -.055);
        }
    });
    static const Layout base;
    return chain(genes,base);
}
