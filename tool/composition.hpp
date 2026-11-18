#pragma once
#include "dna.hpp"

// A 20-parameter composition prior from the three cellular development items.
// The nucleotide distribution and synonymous-codon bias follow the current
// input. No genome-specific profiles are stored.
array<double,65> composition_prior(double gc) {
    constexpr double preference[] = {
        .319047,.052886,.310015,.375993,.206565,.367040,.092864,.320599,.373368,.300914,
        .105486,.302230,.219542,.202256,.163576,.250765,.205849,.230706,.087125,.170206
    };
    gc = std::clamp(gc,.05,.95);
    array<int,64> group{}, n_gc{};
    array<double,20> neutral{}, mass{};
    for (int c = 0; c < 64; ++c) {
        group[c] = amino_class[c] == 20 ? -1 : amino_class[c];
        for (int shift : {4,2,0}) {
            int b = (c>>shift)&3;
            n_gc[c] += b == 1 || b == 2;
        }
        if (group[c] >= 0)
            neutral[group[c]] += std::pow(gc*.5,n_gc[c])*std::pow((1-gc)*.5,3-n_gc[c]);
    }
    double total = 0;
    for (int a = 0; a < 20; ++a) {
        mass[a] = preference[a]*std::sqrt(neutral[a]);
        total += mass[a];
    }
    for (auto &p : mass) p /= total;
    array<double,65> prior{};
    double low = -6, high = 6;
    for (int it = 0; it < 28; ++it) {
        double odds = std::exp((low+high)*.5);
        array<double,4> factor = {1.,odds,odds*odds,odds*odds*odds};
        array<double,20> weights{};
        for (int c = 0; c < 64; ++c)
            if (group[c] >= 0) weights[group[c]] += factor[n_gc[c]];
        double predicted_gc = 0;
        for (int c = 0; c < 64; ++c) if (group[c] >= 0) {
            prior[c] = mass[group[c]] * factor[n_gc[c]]/weights[group[c]];
            predicted_gc += n_gc[c]*prior[c]/3;
        }
        if (predicted_gc > gc) high = (low+high)*.5;
        else low = (low+high)*.5;
    }
    return prior;
}
