#pragma once
#include "starts.hpp"
#include "layout.hpp"

// Null distribution for an open frame inside a CDS, conditional on the two
// amino-acid classes encoded by the primary frame. Each shifted triplet fits
// inside a pair of primary codons. Only aggregate codon-pair counts are used.
struct OverlayModel {
    array<array<float,64>,6> tilt{};
    array<array<float,6>,4096> correction{};
};
OverlayModel fit_overlay(const vector<Contig> &seqs,const vector<int> &group,
                         const Calls &calls,int sense,const Distribution &whole) {
    Words coding;
    for (int k : group) {
        const auto &s = seqs[k];
        for (const auto &g : calls[k]) coding.add(s.codons[g.ori],g.begin(s.size())+3,g.end(s.size())-3,3);
    }
    auto single = prior_from(whole,sense);
    for (double &x : single) x *= 700;
    for (int w = 0; w < 4096; ++w) single[w&63] += coding.pairs[w];
    double n = std::accumulate(single.begin(),single.end(),0.);
    for (double &x : single) x /= n;
    using Matrix = array<array<double,64>,6>;
    vector<Matrix> context(21*21);
    Matrix pooled{};
    for (int w = 0; w < 4096; ++w) {
        int a = w>>6, b = w&63;
        double count = coding.pairs[w]+3000*single[a]*single[b];
        auto &m = context[21*amino_class[a]+amino_class[b]];
        for (int shift = 0; shift < 3; ++shift) {
            int next = (w>>(6-2*shift))&63;
            for (int r = shift; r < 6; r += 3) {
                if (r >= 3) next = reverse_codon(next);
                m[r][next] += count;
                pooled[r][next] += count;
            }
        }
    }
    OverlayModel model;
    for (int r = 0; r < 6; ++r) {
        double total = std::accumulate(pooled[r].begin(),pooled[r].end(),0.);
        for (int c = 0; c < 64; ++c)
            model.tilt[r][c] = .23 * std::log(std::max(1.e-6,single[c])*(total+32)/(pooled[r][c]+.5));
    }
    vector<array<float,6>> norm(context.size());
    for (size_t k = 0; k < context.size(); ++k) {
        for (int r = 0; r < 6; ++r) {
            double sum = 0, mass = 0;
            for (int c = 0; c < 64; ++c) {
                double prob = context[k][r][c];
                mass += prob;
                if (!is_stop(c,sense)) sum += prob*std::exp(model.tilt[r][c]);
            }
            norm[k][r] = std::clamp(std::log((mass+.01)/(sum+.01)),-2.,4.);
        }
    }
    for (int w = 0; w < 4096; ++w)
        model.correction[w] = norm[21*amino_class[w>>6]+amino_class[w&63]];
    return model;
}

void add_overlaps(const Contig &s, vector<Gene> &primary, int sense,
                  const Coding &coding, const Starts &starts, const Layout &layout,
                  const OverlayModel &dual) {
    int n = s.size();
    if (primary.size() < 3) return;
    array<vector<float>,2> values;
    array<vector<uint8_t>,2> used;
    for (int o = 0; o < 2; ++o) {
        const auto &c = s.codons[o];
        values[o].resize(n);
        used[o].resize(n+1);
        for (int i = 0; i+2 < n; ++i)
            values[o][i] = i >= 3 && (c[i] | c[i-3]) < 64 ?
                           coding.broad_emission[64*c[i-3]+c[i]] : coding.broad_first[c[i]];
    }
    for (const auto &g : primary) {
        int o = g.ori, b = g.begin(n), e = g.end(n);
        used[o][e] = 1;
        const auto &c = s.codons[o];
        for (int p = b; p+5 < e; p += 3) {
            if ((c[p] | c[p+3]) >= 64) continue;
            const auto &adjust = dual.correction[64*c[p]+c[p+3]];
            for (int shift = 0; shift < 3; ++shift) {
                int i = p+shift, j = n-3-i;
                values[o][i] = adjust[shift]+dual.tilt[shift][c[i]];
                values[1-o][j] = adjust[3+shift]+dual.tilt[3+shift][s.codons[1-o][j]];
            }
        }
    }
    LocalStrand local(primary,n);
    double cutoff = 7.5+1.8*(1-layout.compact)+.65*std::log(std::clamp(layout.count/32.,.125,4.));
    vector<Gene> extra;
    for (int o = 0; o < 2; ++o) {
        const auto &c = s.codons[o];
        for (int f = 0; f < 3; ++f) {
            double tail = 0;
            int end = -1;
            Gene best{0,0,o,0};
            for (int i = n-(n-f)%3-3; i >= f; i-=3) {
                if (s.stops(o,i,sense)) {
                    if (best.score > 0) extra.push_back(best);
                    end = i+3;
                    tail = 0; best.score = 0;
                    continue;
                }
                int t = start_type(c[i]);
                if (end > 0 && !used[o][end] && t >= 0 && t < 3 && end-i >= 84) {
                    Gene g = make_gene(i,end,o,n,0);
                    double strand = local.at(g.l,g.r,o);
                    if (strand > .08) {
                        auto it = std::lower_bound(primary.begin(),primary.end(),g.l-65,
                            [](const auto &p, int left) { return p.r < left; });
                        int max_cov = 0, co = 0, anti = 0;
                        double adjacent = 0;
                        for (; it != primary.end() && it->l < g.r+65; ++it) {
                            int ov = std::max(0,std::min(g.r,it->r)-std::max(g.l,it->l));
                            max_cov = std::max(max_cov,ov);
                            if (it->ori != o) { anti += ov; continue; }
                            co += ov;
                            int gap = std::max(it->l-g.r,g.l-it->r);
                            if (gap >= -20 && gap < 50)
                                adjacent = std::max(adjacent,1.7*std::exp(-std::abs(gap+1.)/18.));
                        }
                        if (co >= 15 && anti < co/2+1) {
                            double init = starts.type[t]+starts.signal(c,i);
                            double overhang = std::min(1.,(g.length()-max_cov)/72.);
                            double sc = tail + init + coding.terminal[c[end-3]]*.55 + strand + adjacent
                                        + 2.*overhang - cutoff;
                            if (sc > best.score) { g.score = sc; best = g; }
                        }
                    }
                }
                tail += values[o][i];
            }
            if (best.score > 0) extra.push_back(best);
        }
    }
    std::sort(extra.begin(),extra.end(),[](auto &a,auto &b){ return a.score > b.score; });
    vector<Gene> accepted;
    for (const auto &g : extra) {
        bool clear = std::none_of(accepted.begin(),accepted.end(),[&](const auto &h){
            return std::min(g.r,h.r)-std::max(g.l,h.l) > 30;
        });
        if (clear) accepted.push_back(g);
    }
    primary.insert(primary.end(),accepted.begin(),accepted.end());
    std::sort(primary.begin(),primary.end(),[](const auto &a,const auto &b){
        return a.l != b.l ? a.l < b.l : a.r < b.r;
    });
}
