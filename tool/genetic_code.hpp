#pragma once
#include "coding.hpp"
#include "parallel.hpp"

// Support for one frame in a fixed span compared to the other five and to
// noncoding. The two potentially reassigned triplets are masked in the pilot.
struct WindowScores {
    int offset;
    vector<float> data;
    float at(int p) const { return data[p-offset]; }
};
double window_support(const array<WindowScores,2> &window, int o, int b, int n, int width) {
    const auto &forward = window[o], &reverse = window[1-o];
    int rev = n-width-b;
    double other = std::max({0.f,forward.at(b-1),forward.at(b+1),
                             reverse.at(rev-1),reverse.at(rev),reverse.at(rev+1)});
    return std::clamp((forward.at(b)-other+1.)/10.,0.,1.);
}
int infer_code(vector<Contig> &contigs,const vector<int> &group,const Coding &pilot,const Calls &seeds,int threads) {
    array<double,65> left{}, through{};
    struct Block { array<double,2> left{}, through{}; };
    // The sense controls in this panel are TGG, TAT, GGA and CAG.
    static constexpr array<int,7> panel = {TAA,TAG,TGA,58,51,40,18};
    struct Tile {
        int member, begin, end;
        array<double,panel.size()> left{}, through{};
    };
    constexpr int width = 99, tile_size = 32*Contig::code_window;
    vector<vector<Block>> blocks(group.size());
    vector<Tile> tiles;
    for (size_t j = 0; j < group.size(); ++j) {
        int n = contigs[group[j]].size();
        blocks[j].resize(1+n/Contig::code_window);
        if (n >= 2*width+7)
            for (int b = 0; b < n; b += tile_size)
                tiles.push_back({static_cast<int>(j),b,std::min(n,b+tile_size)});
    }
    static const auto column = []{
        array<int8_t,65> ids{};
        ids.fill(-1);
        for (size_t i = 0; i < panel.size(); ++i) ids[panel[i]] = i;
        return ids;
    }();
    parallel_for(tiles.size(),threads,[&](int k) {
        auto &tile = tiles[k];
        auto &track = blocks[tile.member];
        const auto &s = contigs[group[tile.member]];
        int n = s.size();
        array<WindowScores,2> win;
        for (int o = 0; o < 2; ++o) {
            const auto &c = s.codons[o];
            int lo = std::max(0,(o ? n-tile.end : tile.begin)-width-7);
            int hi = std::min(n-width,(o ? n-tile.begin : tile.end)+7);
            auto &v = win[o].data;
            win[o].offset = lo;
            v.resize(hi-lo+width-2);
            for (size_t j = 0; j < v.size(); ++j) {
                int i = lo+static_cast<int>(j), w = c[i];
                if (w == TAA) v[j] = -14;
                else if (w == TAG || w == TGA) v[j] = 0;
                else if (i >= 3 && is_stop(c[i-3],-1)) v[j] = pilot.first[w];
                else v[j] = pilot.step(c,i);
            }
            for (int f = 0; f < 3 && f <= hi-lo; ++f) {
                double total = 0;
                for (int j = f; j < f+width; j += 3) total += v[j];
                for (int j = f; j <= hi-lo; j += 3) {
                    float old = v[j]; v[j] = total;
                    if (j+3 <= hi-lo) total += static_cast<double>(v[j+width])-old;
                }
            }
        }
        for (int o = 0; o < 2; ++o) {
            const auto &c = s.codons[o];
            int begin = std::max(width+1,o ? n-tile.end : tile.begin);
            int end = std::min(n-3-width,o ? n-tile.begin : tile.end);
            for (int i = begin; i < end; ++i) {
                int slot = column[c[i]];
                if (slot < 0) continue;
                double pre = window_support(win,o,i-width,n,width);
                double both = pre*window_support(win,o,i+3,n,width);
                tile.left[slot] += pre;
                tile.through[slot] += both;
                if (c[i] == TAG || c[i] == TGA) {
                    auto &block = track[(o ? n-1-i : i)/Contig::code_window];
                    int type = c[i] == TGA;
                    block.left[type] += pre;
                    block.through[type] += both;
                }
            }
        }
    });
    for (const auto &t : tiles)
        for (size_t i = 0; i < panel.size(); ++i) {
            left[panel[i]] += t.left[i]; through[panel[i]] += t.through[i];
        }
    auto rate = [&](int c) { return (through[c]+1.)/(left[c]+4.); };
    auto ranked_rate = [&](int c) { return (through[c]+6*rate(TAA))/(left[c]+6); };
    int choice = ranked_rate(TGA) > ranked_rate(TAG) ? TGA : TAG;
    int control = choice == TAG ? TGA : TAG;
    double baseline = (through[TAA]+through[control]+2.)/(left[TAA]+left[control]+8.);
    if (std::getenv("STRANDLOOM_TRACE"))
        std::cerr << "coding continuation TAA/TAG/TGA " << rate(TAA) << '/' << rate(TAG) << '/' << rate(TGA)
                  << " effective sites " << left[TAA] << '/' << left[TAG] << '/' << left[TGA] << '\n';
    double inside = (through[58]+through[51]+through[40]+through[18]+2)/
                    (left[58]+left[51]+left[40]+left[18]+4);
    if (std::getenv("STRANDLOOM_TRACE")) std::cerr << "known-sense continuation " << inside << '\n';
    double delta = rate(choice)-baseline;
    // Calibrate against ordinary sense codons in this input. A conservative
    // likelihood-ratio threshold can also pick up a localized coding change.
    double p0 = std::clamp(baseline,.035,.70);
    double p1 = std::clamp(inside*.86,p0+.09,.92);
    double yes = std::log(p1/p0), no = std::log((1-p1)/(1-p0));
    double high_region = 0;
    int type = choice == TGA;
    auto evidence = [&](const Block &b) {
        return b.through[type]*yes + (b.left[type]-b.through[type])*no;
    };
    for (const auto &track : blocks) {
        double run = 0;
        for (const auto &b : track) {
            run = std::max(0.,run+evidence(b));
            high_region = std::max(high_region,run);
        }
    }
    // Premature stops often produce two adjacent calls in the same reading
    // frame. Other terminations in this very input provide the control rate.
    array<double,65> endings{}, split{};
    for (int k : group) {
        const auto &s = contigs[k];
        const auto &v = seeds[k];
        for (int i = 0; i < static_cast<int>(v.size()); ++i) {
            const auto &g = v[i];
            int h = i + (g.ori ? -1 : 1);
            if (h < 0 || h >= static_cast<int>(v.size())) continue;
            int e = g.end(s.size());
            int w = s.codons[g.ori][e-3];
            if (!is_stop(w,-1)) continue;
            ++endings[w];
            int gap = v[h].begin(s.size())-e;
            if (v[h].ori == g.ori && gap >= 0 && gap <= 300 && gap%3 == 0) ++split[w];
        }
    }
    auto divergence = [](double a,double b) {
        a = std::clamp(a,1.e-7,1.-1.e-7);
        b = std::clamp(b,1.e-7,1.-1.e-7);
        return a*std::log(a/b)+(1-a)*std::log((1-a)/(1-b));
    };
    auto separation = [&](double n1,double p,double n0,double q) {
        if (p <= q || n0+n1 < 1) return 0.;
        double mix = (n1*p+n0*q)/(n0+n1);
        return n1*divergence(p,mix)+n0*divergence(q,mix);
    };
    double normal_ends = endings[TAA]+endings[control];
    double split_rate = (split[choice]+1)/(endings[choice]+4);
    double other_split = (split[TAA]+split[control]+2)/(normal_ends+8);
    double frame_test = separation(left[choice],rate(choice),left[TAA]+left[control],baseline);
    double split_test = separation(endings[choice],split_rate,normal_ends,other_split);
    double se = std::sqrt(.18/(left[choice]+2.)+.18/(left[TAA]+left[control]+4.));
    bool global = delta > std::max(.085,.36*(inside-baseline)) && delta > 3.2*se;
    global |= delta > std::max(.095,.28*(inside-baseline)) && frame_test > 1.8 &&
              frame_test+.70*split_test > std::log(80.);
    if (std::getenv("STRANDLOOM_TRACE")) std::cerr << "code evidence and split rates "
        << frame_test << '/' << split_test << ' ' << split_rate << '/' << other_split << '\n';
    if (!global && high_region < 10.) return -1;
    if (std::getenv("STRANDLOOM_TRACE")) std::cerr << "sense codon " << (type ? "TGA" : "TAG") << '\n';

    // Two-state segmentation. Short contigs borrow the group decision.
    // The transition cost prevents an isolated terminal-looking site from
    // changing the code of its neighborhood.
    for (size_t j = 0; j < group.size(); ++j) {
        const auto &track = blocks[j];
        auto &s = contigs[group[j]];
        if (s.size() < 6000 && global) continue;
        array<double,2> v = {global ? -5. : 0., global ? 0. : -5.};
        vector<array<uint8_t,2>> prev(track.size());
        for (size_t i = 0; i < track.size(); ++i) {
            array<double,2> next;
            for (int state = 0; state < 2; ++state) {
                int p = v[1-state]-7. > v[state] ? 1-state : state;
                prev[i][state] = p;
                next[state] = v[p]-(p!=state ? 7. : 0.)+(state ? evidence(track[i]) : 0.);
            }
            v = next;
        }
        int state = v[1]+(global ? 4. : -4.) >= v[0];
        s.standard_blocks.resize(track.size());
        for (size_t i = track.size(); i-- > 0;) {
            s.standard_blocks[i] = !state;
            state = prev[i][state];
        }
        if (std::none_of(s.standard_blocks.begin(),s.standard_blocks.end(),[](auto v){ return v; }))
            s.standard_blocks.clear();
    }
    return choice;
}
