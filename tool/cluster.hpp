#pragma once
#include "parallel.hpp"

constexpr int signatures = 136; // reverse-complement classes of 4-mers
using Profile = array<float,signatures>;
struct Sketch { Profile freq{}; int words = 0; };
struct Center { Profile freq{}, log_freq{}; double weight = 0; int members = 0; };

vector<Sketch> sketch_contigs(const vector<Contig> &seqs,int threads) {
    array<int,256> ids{}, rc{};
    for (int i = 0, id = 0; i < 256; ++i) {
        int x = i;
        for (int b = 0; b < 4; ++b,x>>=2) rc[i] = 4*rc[i]+3-(x&3);
        ids[i] = rc[i] < i ? ids[rc[i]] : id++;
    }
    vector<Sketch> result(seqs.size());
    parallel_for(seqs.size(),threads,[&](int k) {
        auto &r = result[k];
        const auto &s = seqs[k];
        for (int i = 0; i+3 < s.size(); ++i) {
            int w = s.codons[0][i], z = s.codons[0][i+1];
            if ((w | z) < 64) { ++r.freq[ids[4*w+(z&3)]]; ++r.words; }
        }
        for (float &v : r.freq) v /= std::max(1,r.words);
    });
    return result;
}

Center center(const vector<Sketch> &s, const vector<int> &ids, const Center *prior = nullptr) {
    Center c;
    for (int k : ids) {
        c.weight += s[k].words;
        for (int t = 0; t < signatures; ++t) c.freq[t] += s[k].words*s[k].freq[t];
    }
    for (int t = 0; t < signatures; ++t) {
        double pseudo = prior ? prior->freq[t]*500 : 1;
        c.freq[t] = (c.freq[t]+pseudo)/(c.weight+(prior ? 500 : signatures));
        c.log_freq[t] = std::log(c.freq[t]);
    }
    c.members = ids.size();
    return c;
}
double dot(const Profile &a, const Profile &b) {
    // Four independent partial sums keep the strict, reproducible dot product
    // off a single accumulation dependency chain.
    array<double,4> partial{};
    for (int i = 0; i < signatures; i+=4)
        for (int j = 0; j < 4; ++j) partial[j] += a[i+j]*b[i+j];
    return (partial[0]+partial[1])+(partial[2]+partial[3]);
}
bool split_cluster(const vector<int> &ids, const vector<Sketch> &s, const Center &global,
                   vector<int> &first, vector<int> &second) {
    Center joined = center(s,ids,&global);
    if (ids.size() < 12 || joined.weight < 370000) return false;
    // Principal component in frequency space with rare words upweighted.
    Profile axis{}, whiten{};
    for (int j = 0; j < signatures; ++j) {
        axis[j] = (j%5)-2;
        whiten[j] = 1.f/std::sqrt(joined.freq[j]);
    }
    for (int it = 0; it < 6; ++it) {
        Profile coef{}, vec{};
        for (int j = 0; j < signatures; ++j) coef[j] = axis[j]*whiten[j];
        double mean = dot(joined.freq,coef);
        for (int k : ids) {
            double proj = (dot(s[k].freq,coef)-mean)*s[k].words;
            for (int j = 0; j < signatures; ++j) vec[j] += proj*(s[k].freq[j]-joined.freq[j]);
        }
        for (int j = 0; j < signatures; ++j) vec[j] *= whiten[j];
        double length = std::sqrt(dot(vec,vec));
        if (length < 1.e-9) return false;
        for (int j = 0; j < signatures; ++j) axis[j] = vec[j]/length;
    }
    for (int j = 0; j < signatures; ++j) axis[j] *= whiten[j];
    const double mid = dot(axis,joined.freq);
    for (int k : ids) (dot(axis,s[k].freq) < mid ? first : second).push_back(k);
    double gain = 0;
    for (int it = 0; it < 12; ++it) {
        if (first.size() < 4 || second.size() < 4) return false;
        auto a = center(s,first,&global), b = center(s,second,&global);
        Profile da{}, db{};
        for (int t = 0; t < signatures; ++t) {
            da[t] = a.log_freq[t]-joined.log_freq[t];
            db[t] = b.log_freq[t]-joined.log_freq[t];
        }
        double pa = std::log(double(first.size())/ids.size()), pb = std::log(double(second.size())/ids.size());
        vector<int> newa, newb;
        gain = 0;
        for (int k : ids) {
            double va = dot(da,s[k].freq)*s[k].words/3. + pa;
            double vb = dot(db,s[k].freq)*s[k].words/3. + pb;
            (va > vb ? newa : newb).push_back(k);
            gain += std::max(va,vb);
        }
        bool unchanged = newa == first;
        first.swap(newa); second.swap(newb);
        if (unchanged) break;
    }
    double size_a = 0;
    for (int k : first) size_a += s[k].words;
    return std::min(size_a,joined.weight-size_a) >= 165000 &&
           gain > 450.+.0009*joined.weight;
}
vector<vector<int>> cluster(const vector<Contig> &seqs,vector<Sketch> &sketches,int threads) {
    vector<vector<int>> groups(1,vector<int>(seqs.size()));
    std::iota(groups[0].begin(),groups[0].end(),0);
    if (seqs.size() < 12) return groups;
    sketches = sketch_contigs(seqs,threads);
    auto global = center(sketches,groups[0]);
    for (size_t k = 0; k < groups.size() && groups.size() < 24; ) {
        vector<int> a,b;
        if (split_cluster(groups[k],sketches,global,a,b)) {
            groups[k].swap(a);
            groups.push_back(std::move(b));
        } else { ++k; }
    }
    // Polish the partitions after the hierarchical search for component count.
    for (int it = 0; it < 5 && groups.size() > 1; ++it) {
        vector<Center> models;
        for (const auto &ids : groups) models.push_back(center(sketches,ids,&global));
        vector<vector<int>> next(models.size());
        for (size_t k = 0; k < sketches.size(); ++k) {
            int best = 0;
            double high = -1.e30;
            for (size_t j = 0; j < models.size(); ++j) {
                double score = dot(sketches[k].freq,models[j].log_freq)*sketches[k].words/3.
                               + std::log(models[j].members+1.);
                if (score > high) { high = score; best = j; }
            }
            next[best].push_back(k);
        }
        next.erase(std::remove_if(next.begin(),next.end(),[](auto &v){ return v.empty(); }),next.end());
        if (next == groups) break;
        groups.swap(next);
    }
    return groups;
}
