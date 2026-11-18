#pragma once
#include "composition.hpp"

// Rows count the preceding codon and columns the codon being emitted.
struct Words {
    array<double,4096> pairs{};
    void add(const Bases &codons, int begin, int end, int stride, double weight = 1.) {
        for (int j = begin+3; j+2 < end; j += stride) {
            int a = codons[j-3], b = codons[j];
            if ((a | b) < 64) pairs[(a<<6) + b] += weight;
        }
    }
};

struct Distribution {
    array<double,4096> pair{};
    array<double,65> single{};
    Distribution(const Words &counts, double shrink) {
        array<double,4096> joint{};
        array<double,1024> prior{};
        array<double,64> codon{};
        double total = 0;
        for (int i = 0; i < 4096; ++i) {
            total += counts.pairs[i];
            codon[i&63] += counts.pairs[i];
        }
        for (int c = 0; c < 64; ++c) single[c] = (codon[c]+0.5)/(total+32);
        pair.fill(1);
        for (int phase = 0; phase < 3; ++phase) {
            int shift = 2*(2-phase);
            int w = 4 << (2*(3+phase));
            joint.fill(0);
            for (int i = 0; i < 4096; ++i) joint[i>>shift] += counts.pairs[i];
            // Fit conditional base probabilities from short to long contexts.
            array<double,4096> prob{};
            for (int k = 0; k <= 3+phase; ++k) {
                int size = 4 << (2*k);
                array<double,4096> hist{};
                for (int i = 0; i < w; ++i) hist[i & (size-1)] += joint[i];
                for (int i = 0; i < size; i += 4) {
                    double n = hist[i]+hist[i+1]+hist[i+2]+hist[i+3];
                    double weight = k == 0 ? 8 : (k <= phase ? 12 : shrink);
                    for (int b = 0; b < 4; ++b) {
                        double p = k ? prior[(i+b) & ((size>>2)-1)] : 0.25;
                        prob[i+b] = (hist[i+b]+weight*p)/(n+weight);
                    }
                }
                if (k != 3+phase) std::copy_n(prob.begin(), size, prior.begin());
            }
            for (int i = 0; i < 4096; ++i) pair[i] *= prob[i>>shift];
        }
    }
};

array<double,65> prior_from(const Distribution &whole,int sense) {
    double gc = 0;
    for (int w = 0; w < 64; ++w)
        for (int shift : {0,2,4}) {
            int b = (w>>shift)&3;
            if (b == 1 || b == 2) gc += whole.single[w]/3;
        }
    auto prior = composition_prior(gc);
    if (sense >= 0) {
        for (double &p : prior) p *= 1-whole.single[sense];
        prior[sense] = whole.single[sense];
    }
    return prior;
}

struct Coding {
    array<float,4096> emission{};
    array<float,4096> broad_emission{};
    array<float,65> first{}, broad_first{}, signature{};
    float start_norm = 0, stop_norm = 0;
    array<array<float,2>,65> usage_delta{};
    array<float,65> terminal{};
    float step(const Bases &c, int i) const {
        int b = c[i];
        if (b >= 64) return -0.7f;
        if (i < 3 || c[i-3] >= 64) return first[b];
        return emission[64*c[i-3]+b];
    }
};

// Estimate the between-gene variance of synonymous third-position GC usage.
// The sampling variance of a finite CDS is subtracted before fitting the two
// tilted codon-usage components. Both retain the native amino-acid masses.
void fit_usage_variation(Coding &m,const vector<Contig> &seqs,const vector<int> &group,
                         const Calls &genes,const Distribution &coding) {
    array<double,21> gc{}, mass{};
    array<double,65> residual{}, variance{};
    for (int w = 0; w < 64; ++w) if (!is_stop(w,-1)) {
        int a = amino_class[w];
        mass[a] += coding.single[w];
        if ((w&3)==1 || (w&3)==2) gc[a] += coding.single[w];
    }
    for (int a = 0; a < 20; ++a) gc[a] /= mass[a];
    for (int w = 0; w < 64; ++w) if (!is_stop(w,-1)) {
        double p = gc[amino_class[w]];
        residual[w] = ((w&3)==1 || (w&3)==2)-p;
        variance[w] = p*(1-p);
    }
    double sum = 0, weight = 0;
    for (int k : group) {
        const auto &s = seqs[k];
        for (const auto &g : genes[k]) {
            if (g.length() < 180) continue;
            const auto &c = s.codons[g.ori];
            double err = 0, info = 0;
            for (int j = g.begin(s.size())+3; j < g.end(s.size())-3; j+=3) {
                err += residual[c[j]]; info += variance[c[j]];
            }
            if (info < 4) continue;
            double t = std::clamp(err/info,-1.8,1.8), reliability = info/(info+15);
            sum += reliability*(t*t-1/info); weight += reliability;
        }
    }
    double sd = std::sqrt(std::max(0.,sum/(weight+45)));
    if (sd < .20) return;
    for (int w = 0; w < 64; ++w) if (!is_stop(w,-1)) {
        double p = gc[amino_class[w]];
        int y = (w&3)==1 || (w&3)==2;
        for (int h = 0; h < 2; ++h) {
            double t = (h ? 1 : -1)*std::min(1.45,1.6*sd);
            m.usage_delta[w][h] = t*y-std::log(1-p+p*std::exp(t));
        }
    }
}

Coding fit_coding(const vector<Contig> &contigs, const vector<int> &group,
                  const Calls &training, int sense, const Distribution &whole,bool seed = false) {
    Words cds, nc;
    double background_stops = 0;
    for (int w : {TGA,TAG,TAA}) if (is_stop(w,sense)) background_stops += whole.single[w];
    double uncertain = seed ? std::clamp((std::pow(1-background_stops,100)-.01)/.10,0.,1.) : 0.;
    array<double,65> stops{};
    for (int k : group) {
        const auto &s = contigs[k];
        int n = s.size(), last = 0;
        auto add_gap = [&](int l, int r) {
            if (r-l < 12) return;
            nc.add(s.codons[0],l,r,1);
            nc.add(s.codons[1],n-r,n-l,1);
        };
        for (const auto &g : training[k]) {
            int b = g.begin(n), e = g.end(n);
            const auto &c = s.codons[g.ori];
            if (s.stops(g.ori,e-3,sense)) ++stops[c[e-3]];
            if (g.length() >= 120) {
                int trim = 3+3*static_cast<int>(uncertain*std::min(20,g.length()/48));
                double weight = 1-uncertain*(1-std::clamp(g.length()*background_stops/21.,.2,1.));
                cds.add(c,b+trim,e-3,3,weight);
            }
            if (g.l > last) add_gap(last,g.l);
            last = std::max(last,g.r);
        }
        add_gap(last,n);
    }
    double observed = std::accumulate(cds.pairs.begin(),cds.pairs.end(),0.);
    auto prior = prior_from(whole,sense);
    if (sense >= 0) {
        double used = 0;
        for (int c = 0; c < 64; ++c) used += cds.pairs[64*c+sense];
        double freq = (used+300*prior[sense])/(observed+300);
        double scale = (1-freq)/(1-prior[sense]);
        for (auto &p : prior) p *= scale;
        prior[sense] = freq;
    }
    for (int w = 0; w < 4096; ++w) cds.pairs[w] += 3500*prior[w>>6]*prior[w&63];
    Distribution coding(cds,100), inter(nc,150);
    Coding result;
    double n_nc = std::accumulate(nc.pairs.begin(),nc.pairs.end(),0.);
    double weight = .45*n_nc/(n_nc+7000);
    // A second distribution shrinks coding preferences toward the genomic
    // background, conditional on emitting a sense codon.
    constexpr double power = .24;
    for (int prev = 0; prev < 64; ++prev) {
        double z = 0, native_z = 0;
        for (int c = 0; c < 64; ++c) {
            int w = 64*prev+c;
            double bg = weight*inter.pair[w] + (1-weight)*whole.pair[w];
            result.emission[w] = std::log(coding.pair[w]/bg);
            if (!is_stop(c,sense)) {
                z += bg*std::exp(power*result.emission[w]);
                native_z += coding.pair[w];
            }
        }
        for (int c = 0; c < 64; ++c) {
            int w = 64*prev+c;
            result.broad_emission[w] = power*result.emission[w]-std::log(z);
            result.emission[w] -= std::log(native_z);
        }
    }
    for (int c = 0; c < 64; ++c) {
        double bg = weight*inter.single[c] + (1-weight)*whole.single[c];
        result.first[c] = std::log(coding.single[c]/bg);
    }
    double pc = 1., pb = 1.;
    for (int w : {TAA,TAG,TGA}) { pc -= coding.single[w]; pb -= whole.single[w]; }
    for (int w = 0; w < 64; ++w) if (!is_stop(w,-1))
        result.signature[w] = std::log((coding.single[w]/pc)/(whole.single[w]/pb));
    double z = 0;
    for (int c = 0; c < 64; ++c) if (!is_stop(c,sense)) {
        double bg = weight*inter.single[c] + (1-weight)*whole.single[c];
        z += bg*std::exp(power*result.first[c]);
    }
    for (int c = 0; c < 64; ++c) result.broad_first[c] = power*result.first[c]-std::log(z);
    double pstop = 0, count = 0;
    for (int c : {TAA,TAG,TGA}) if (is_stop(c,sense)) {
        pstop += whole.single[c];
        count += stops[c];
    }
    for (int c : {TAA,TAG,TGA}) if (is_stop(c,sense)) {
        double p = whole.single[c]/pstop;
        result.terminal[c] = std::log((stops[c]+12*p)/((count+12)*p));
    }
    double start_mass = whole.single[ATG]+whole.single[TTG]+whole.single[GTG];
    fit_usage_variation(result,contigs,group,training,coding);
    result.start_norm = .72*std::log((3./64)/start_mass);
    result.stop_norm = .72*std::log((3./64)/pstop);
    return result;
}
