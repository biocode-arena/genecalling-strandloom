#pragma once
#include "coding.hpp"
#include "motifs.hpp"

constexpr int gap_first = 3, n_gaps = 14;
constexpr int offsets[] = {-39,-36,-33,-30,-27,-24,-21,-18,-15,-12,-9,-6,-3,3,6,9,12};
constexpr int n_blocks = sizeof(offsets)/sizeof(offsets[0]);
using Site = array<uint16_t,n_gaps>;

struct StartVicinity {
    array<Bases,2> coupled;
    StartVicinity(const Contig &s, const vector<Gene> &prior, int sense, bool enabled = true) {
        if (!enabled) return;
        for (auto &v : coupled) v.assign(s.size(),0);
        for (const auto &g : prior) {
            int e = g.end(s.size());
            if (s.stops(g.ori,e-3,sense))
                std::fill(coupled[g.ori].begin()+std::max(0,e-27),
                          coupled[g.ori].begin()+std::min(s.size(),e+36),1);
        }
    }
    int state(int o,int b) const { return coupled[o].empty() ? 0 : coupled[o][b] ? 1 : b < 35 ? 0 : 2; }
};
using Blocks = array<array<double,64>,n_blocks>;
struct SiteCounts {
    array<array<double,64>,n_blocks> flank{};
    array<double,4096> words{};
    array<double,7> types{};
    vector<Site> sites;
    vector<uint8_t> states;
    array<Blocks,3> by_flank{};
    array<vector<MotifExample>,2> examples;
    array<array<double,7>,3> by_type{};
    void add(const Bases &c, int i, bool positive,int state,int fold) {
        if (positive || (start_type(c[i]) < 3 && ((static_cast<uint32_t>(i)*2654435761u)>>30)==0)) {
            if (i >= 22) examples[0].push_back(read_motif(c,i,3,fold));
            if (state == 2 && i >= 36) examples[1].push_back(read_motif(c,i,17,fold));
        }
        int n = static_cast<int>(c.size())-3;
        ++types[start_type(c[i])];
        ++by_type[state][start_type(c[i])];
        for (int j = 0; j < n_blocks; ++j) {
            int p = i+offsets[j];
            if (p >= 0 && p+2 < n && c[p] < 64) {
                ++flank[j][c[p]]; ++by_flank[state][j][c[p]];
            }
        }
        Site site{};
        for (int j = 0; j < n_gaps; ++j) {
            int b = i-gap_first-j-6;
            int w = 4096;
            if (b >= 0 && (c[b] | c[b+3]) < 64) {
                w = 64*c[b]+c[b+3];
                ++words[w];
            }
            site[j] = w;
        }
        if (positive) { sites.push_back(site); states.push_back(state); }
    }
};

struct Starts {
    array<float,7> type{};
    array<array<array<float,65>,n_blocks>,3> flank{};
    array<array<float,7>,3> type_adjust{};
    array<float,4097> motif{};
    array<float,n_gaps> spacing{};
    array<float,3> binding{};
    LearnedMotif proximal, distal;
    bool conditional = false;

    // Integrated likelihood of one binding site with unknown spacing.
    float signal(const Bases &c, int i, int state = 0) const {
        int n = static_cast<int>(c.size())-3;
        float sum = 0;
        for (int j = 0; j < n_gaps; ++j) {
            int b = i-6-gap_first-j;
            float lr = b >= 0 && (c[b] | c[b+3]) < 64 ? motif[64*c[b]+c[b+3]] : 1.f;
            sum += spacing[j]*lr;
        }
        sum = 1-binding[state]+binding[state]*sum;
        float pos = 0;
        if (i >= 39 && i+15 <= n) {
            for (int j = 0; j < n_blocks; ++j) pos += flank[state][j][c[i+offsets[j]]];
        } else {
            for (int j = 0; j < n_blocks; ++j) {
                int p = i+offsets[j];
                if (p >= 0 && p+2 < n) pos += flank[state][j][c[p]];
            }
        }
        float learned = proximal.hit ? proximal.score(c,i) : 0.f;
        if (state == 2 && distal.hit) learned += distal.score(c,i);
        return std::log(sum) + std::clamp(pos,-6.f,6.f) + .66f*learned;
    }
};

// A weak purine-rich ribosome-binding consensus initializes the alignment.
// Every motif probability, spacer probability and mixture weight is updated.
void fit_motif(Starts &m, const SiteCounts &pos, const SiteCounts &neg,
               const Distribution &whole) {
    const int consensus[] = {0,2,2,0,2,2};
    array<array<double,4>,6> pwm{}, base_prior{};
    for (int p = 0; p < 6; ++p) {
        for (int b = 0; b < 4; ++b)
            base_prior[p][b] = (b == consensus[p] ? .66 : (b == 0 || b == 2) ? .20 : .07);
    }
    pwm = base_prior;
    array<double,n_gaps> spacer_prior{};
    double sumsp = 0;
    for (int j = 0; j < n_gaps; ++j) {
        spacer_prior[j] = .22+std::exp(-.5*std::pow((gap_first+j-7.0)/2.6,2));
        sumsp += spacer_prior[j];
    }
    for (int j = 0; j < n_gaps; ++j) m.spacing[j] = spacer_prior[j] /= sumsp;
    double nbg = std::accumulate(neg.words.begin(),neg.words.end(),0.);
    array<double,4096> bg{};
    for (int w = 0; w < 4096; ++w)
        bg[w] = (neg.words[w] + 12000*whole.single[w>>6]*whole.pair[w])/(nbg+12000);
    double pbound = .55;
    for (int it = 0; ; ++it) {
        array<double,64> left{}, right{};
        for (int c = 0; c < 64; ++c) {
            left[c] = pwm[0][c>>4]*pwm[1][(c>>2)&3]*pwm[2][c&3];
            right[c] = pwm[3][c>>4]*pwm[4][(c>>2)&3]*pwm[5][c&3];
        }
        for (int w = 0; w < 4096; ++w)
            m.motif[w] = std::min(left[w>>6]*right[w&63]/bg[w],5000.);
        m.motif[4096] = 1;
        if (it == 9 || pos.sites.empty()) break;
        array<double,4096> used{};
        array<double,n_gaps> gaps{};
        double bound = 0;
        for (const auto &site : pos.sites) {
            if (site[0]==4096) continue;
            double norm = (1-pbound)/pbound;
            for (int j = 0; j < n_gaps; ++j) norm += m.spacing[j]*m.motif[site[j]];
            for (int j = 0; j < n_gaps; ++j) if (site[j] < 4096) {
                double v = m.spacing[j]*m.motif[site[j]]/norm;
                used[site[j]] += v;
                gaps[j] += v;
                bound += v;
            }
        }
        array<array<double,4>,6> nuc{};
        for (int w = 0; w < 4096; ++w) if (used[w] != 0)
            for (int j = 0; j < 6; ++j) nuc[j][(w>>(10-2*j))&3] += used[w];
        for (int j = 0; j < 6; ++j)
            for (int b = 0; b < 4; ++b) pwm[j][b] = (nuc[j][b]+10*base_prior[j][b])/(bound+10);
        for (int j = 0; j < n_gaps; ++j) m.spacing[j] = (gaps[j]+15*spacer_prior[j])/(bound+15);
        pbound = std::clamp((bound+5.5)/(pos.sites.size()+10),.03,.97);
    }
    m.binding.fill(pbound);
    vector<double> ratios(pos.sites.size());
    for (size_t i = 0; i < pos.sites.size(); ++i)
        for (int j = 0; j < n_gaps; ++j)
            ratios[i] += m.spacing[j]*m.motif[pos.sites[i][j]];
    for (int it = 0; it < 6; ++it) {
        array<double,3> count{}, bound{};
        for (size_t i = 0; i < ratios.size(); ++i) {
            int k = pos.states[i];
            double p = m.binding[k];
            bound[k] += p*ratios[i]/(1-p+p*ratios[i]);
            ++count[k];
        }
        for (int k : {1,2}) m.binding[k] = (bound[k]+42*pbound)/(count[k]+42);
    }
}

Starts fit_starts(const vector<Contig> &contigs, const vector<int> &group,
                  const Calls &training, int sense, const Distribution &whole) {
    SiteCounts pos, neg;
    uint32_t gene_id = 0;
    for (int k : group) {
        const auto &s = contigs[k];
        StartVicinity near(s,training[k],sense);
        for (const auto &g : training[k]) {
            if (g.length() < 135) continue;
            const auto &c = s.codons[g.ori];
            int b = g.begin(s.size()), e = g.end(s.size());
            if (b < 3 || start_type(c[b]) < 0) continue;
            int fold = ((++gene_id)*2654435761u)>>31;
            pos.add(c,b,true,near.state(g.ori,b),fold);
            for (int j = b-3; j >= 0 && j >= b-90 && !s.stops(g.ori,j,sense); j-=3)
                if (start_type(c[j]) >= 0) neg.add(c,j,false,near.state(g.ori,j),fold);
            for (int j = b+3; j < e-3 && j < b+300; j+=3)
                if (start_type(c[j]) >= 0) neg.add(c,j,false,near.state(g.ori,j),fold);
        }
    }
    Starts model;
    constexpr double type_prior[] = {.835,.10,.058,.0025,.0015,.0015,.0015};
    double n = std::accumulate(pos.types.begin(),pos.types.end(),0.);
    double bg_sum = whole.single[ATG]+whole.single[GTG]+whole.single[TTG];
    for (int t = 0; t < 7; ++t) {
        double p = (pos.types[t]+90*type_prior[t])/(n+90);
        if (t >= 3) p = std::min(p,.012);
        model.type[t] = std::log(p * bg_sum / whole.single[start_codons[t]]);
        for (int k : {1,2}) {
            double count = std::accumulate(pos.by_type[k].begin(),pos.by_type[k].end(),0.);
            model.type_adjust[k][t] = .7*std::log((pos.by_type[k][t]+100*p)/((count+100)*p));
        }
    }
    for (int j = 0; j < n_blocks; ++j) {
        double a = std::accumulate(pos.flank[j].begin(),pos.flank[j].end(),0.);
        double b = std::accumulate(neg.flank[j].begin(),neg.flank[j].end(),0.);
        array<array<double,4>,3> cp{}, cn{};
        for (int t = 0; t < 3; ++t)
            for (int w = 0; w < 64; ++w) {
                cp[t][(w>>(4-2*t))&3] += pos.flank[j][w]+48*whole.single[w];
                cn[t][(w>>(4-2*t))&3] += neg.flank[j][w]+48*whole.single[w];
            }
        array<double,3> class_pos{}, class_neg{};
        for (int k : {1,2}) {
            class_pos[k] = std::accumulate(pos.by_flank[k][j].begin(),pos.by_flank[k][j].end(),0.);
            class_neg[k] = std::accumulate(neg.by_flank[k][j].begin(),neg.by_flank[k][j].end(),0.);
        }
        double strength = a/(a+100);
        for (int w = 0; w < 64; ++w) {
            double pp = 1, pn = 1;
            for (int t = 0; t < 3; ++t) {
                int x = (w>>(4-2*t))&3;
                pp *= cp[t][x]/(a+48);
                pn *= cn[t][x]/(b+48);
            }
            double pf = (pos.flank[j][w]+160*pp)/(a+160);
            double nf = (neg.flank[j][w]+320*pn)/(b+320);
            double scale = offsets[j] >= -3 ? .63 : offsets[j] >= -18 ? .34 : .40;
            model.flank[0][j][w] = strength*scale*std::log(pf/nf);
            for (int k : {1,2}) {
                double ratio_p = (pos.by_flank[k][j][w]+180*pf)/((class_pos[k]+180)*pf);
                double ratio_n = (neg.by_flank[k][j][w]+280*nf)/((class_neg[k]+280)*nf);
                model.flank[k][j][w] = model.flank[0][j][w]+.60*scale*std::log(ratio_p/ratio_n);
            }
        }
    }
    fit_motif(model,pos,neg,whole);
    if (model.binding[0] < .50) model.proximal = fit_words(pos.examples[0],neg.examples[0],3);
    model.distal = fit_words(pos.examples[1],neg.examples[1],17);
    model.conditional = std::abs(model.binding[1]-model.binding[2]) > .14;
    if (!model.conditional) {
        model.binding.fill(model.binding[0]);
        model.flank[1] = model.flank[2] = model.flank[0];
        model.type_adjust = {};
    }
    if (std::getenv("STRANDLOOM_TRACE"))
        std::cerr << "RBS occupancy " << model.binding[0] << '/' << model.binding[1] << '/' << model.binding[2] << '\n';
    return model;
}
