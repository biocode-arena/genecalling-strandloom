#include "chain.hpp"
#include "starts.hpp"
#include "genetic_code.hpp"
#include "cluster.hpp"
#include "overlap.hpp"
#include "local.hpp"
#include <optional>
vector<Gene> predict(const Contig &s, int sense, const Coding &model, const Starts &starts,
                     const Layout &layout, const vector<Gene> &prior,
                     const LocalBackground &bg, int threads) {
    int n = s.size();
    LocalStrand local(prior,n);
    StartVicinity near(s,prior,sense,starts.conditional || starts.distal.hit > 0);
    double weak_cost = 3.5-3.2*layout.compact;
    double opening = 8.2-3.6*layout.compact;
    double short_cost = .029*(1-.75*layout.compact);
    auto genes = scan_frames(threads,[&](int o,int f,vector<Gene> &candidates) {
        if (f+3 > n) return;
        const auto &c = s.codons[o];
        int en = n-(n-f)%3;
        bool open_end = true;
        float end_score = 2.9f;
        double tail = 0, broad_tail = 0, low = 0, high = 0;
        for (int i = en-3; i >= f; i-=3) {
            int w = c[i];
            if (s.stops(o,i,sense)) {
                en = i+3; open_end = false; end_score = model.terminal[w]+model.stop_norm;
                tail = broad_tail = low = high = 0; continue;
            }
            int len = en-i;
            int t = start_type(w);
            bool partial = i == f;
            if ((t >= 0 || partial) && len >= (open_end ? 45 : partial ? 90 : 60)) {
                double native = tail + std::max({0.,low-2.2,high-2.2});
                double sc = std::max(native,broad_tail-weak_cost) + .014*len/3 - opening + end_score;
                if (!partial && !open_end) sc -= std::max(0,190-len)*short_cost+.09*std::max(0,84-len);
                Gene g = make_gene(i,en,o,n,0);
                sc += .78*local.at(g.l,g.r,o);
                if (sc > -14) {
                    int state = near.state(o,i);
                    double init = t < 0 ? -1.e6 : model.start_norm+1.55*(starts.type[t]+starts.type_adjust[state][t])
                                                   +1.65*starts.signal(c,i,state)-(t>=3 ? 1.2 : 0);
                    if (partial) init = std::max(init,5.2+model.step(c,i));
                    sc += init;
                    if (sc > -4.) { g.score = sc; candidates.push_back(g); }
                }
            }
            int window = (o ? n-1-i : i)/LocalBackground::block;
            float correction = bg.adjustment[window][w];
            low += model.usage_delta[w][0]; high += model.usage_delta[w][1];
            tail -= .44*correction;
            broad_tail += .75*bg.stop_delta[window]-.15*correction;
            if (w == 64) { tail -= .7; broad_tail -= .7; }
            else if (i < 3 || c[i-3] == 64) { tail += model.first[w]; broad_tail += model.broad_first[w]; }
            else {
                int word = 64*c[i-3]+w;
                tail += model.emission[word];
                broad_tail += model.broad_emission[word];
            }
        }
    });
    return chain(genes,layout);
}

struct BinModel {
    Distribution background;
    Coding coding;
    Starts starts;
    Layout layout;
    Center center;
    int sense;
};

// The 4-mer partition treats coding phase as unknown. Once a short contig
// has a tentative segmentation, its in-frame codon frequencies give another
// observation of the source. Only changed assignments need another decode.
void refine_fragments(vector<Contig> &seqs,Calls &calls,const vector<Sketch> &sketches,
                      const vector<std::optional<BinModel>> &bank,const vector<int> &original,int threads) {
    parallel_for(seqs.size(),threads,[&](int k) {
        auto &s = seqs[k];
        if (s.size() > 30000 || calls[k].empty()) return;
        array<int,64> hist{};
        for (const auto &g : calls[k])
            for (int i = g.begin(s.size())+3; i < g.end(s.size())-3; i+=3) {
                int w = s.codons[g.ori][i];
                if (w < 64) ++hist[w];
            }
        int best = original[k];
        double high = -1.e60;
        for (size_t j = 0; j < bank.size(); ++j) {
            const auto &m = *bank[j];
            double score = dot(sketches[k].freq,m.center.log_freq)*sketches[k].words/3
                           + std::log(m.center.members+1.);
            for (int w = 0; w < 64; ++w) score += .85*hist[w]*m.coding.signature[w];
            if (static_cast<int>(j) == original[k]) score += 1.3;
            if (score > high) { high = score; best = j; }
        }
        if (best != original[k]) {
            const auto &m = *bank[best];
            s.standard_blocks.clear(); s.inferred_sense = m.sense;
            LocalBackground bg(s,m.background,m.sense);
            calls[k] = predict(s,m.sense,m.coding,m.starts,m.layout,calls[k],bg,1);
        }
    });
}

Calls solve(vector<Contig> &seqs, int threads) {
    Calls calls(seqs.size());
    vector<Sketch> sketches;
    auto groups = cluster(seqs,sketches,threads);
    vector<std::optional<BinModel>> bank(groups.size()>1 ? groups.size() : 0);
    vector<int> group_budget(groups.size(),1);
    vector<int64_t> load(groups.size());
    for (size_t j = 0; j < groups.size(); ++j)
        for (int k : groups[j]) load[j] += seqs[k].size();
    for (int used = groups.size(); used < threads; ++used) {
        int best = 0;
        for (size_t j = 1; j < groups.size(); ++j)
            if (load[j]/group_budget[j] > load[best]/group_budget[best]) best = j;
        ++group_budget[best];
    }
    vector<int> original(seqs.size());
    parallel_for(groups.size(),threads,[&](int bin) {
        const auto &group = groups[bin];
        int workers = group_budget[bin];
        auto budget = frame_budgets(seqs,group,workers);
        Words bg;
        for (int k : group)
            for (int o = 0; o < 2; ++o) bg.add(seqs[k].codons[o],0,seqs[k].size(),1);
        Distribution whole(bg,120);
        auto seed = [&](int sense) {
            auto prior = prior_from(whole,sense);
            double stop_mass = 0;
            for (int w : {TAA,TAG,TGA}) if (is_stop(w,sense)) stop_mass += whole.single[w];
            double length_weight = .045*std::clamp(std::sqrt(stop_mass/.045),.52,1.);
            array<float,65> odds{};
            for (int w = 0; w < 64; ++w)
                odds[w] = std::log((prior[w]+1.e-8)/whole.single[w]);
            parallel_for(group.size(),workers,[&](int j) {
                int k = group[j];
                calls[k] = initial_genes(seqs[k],sense,odds,length_weight,budget[j]);
            });
        };
        seed(-1);
        auto pilot = fit_coding(seqs,group,calls,-1,whole,true);
        int sense = infer_code(seqs,group,pilot,calls,workers);
        for (int k : group) seqs[k].inferred_sense = sense;
        if (sense >= 0) seed(sense);
        vector<LocalBackground> local_bg;
        for (int k : group) local_bg.emplace_back(seqs[k],whole,sense);
        for (int it = 0; it < 3; ++it) {
            auto coding = it == 0 && sense < 0 ? pilot : fit_coding(seqs,group,calls,sense,whole,it==0);
            auto layout = fit_layout(calls,group);
            auto starts = fit_starts(seqs,group,calls,sense,whole);
            std::atomic<bool> changed{false};
            parallel_for(group.size(),workers,[&](int j) {
                int k = group[j];
                auto updated = predict(seqs[k],sense,coding,starts,layout,calls[k],local_bg[j],budget[j]);
                bool same = updated.size() == calls[k].size() &&
                    std::equal(updated.begin(),updated.end(),calls[k].begin(),[](const auto &a,const auto &b){
                        return a.l == b.l && a.r == b.r && a.ori == b.ori;
                    });
                if (!same) changed.store(true,std::memory_order_relaxed);
                calls[k] = std::move(updated);
            });
            if (it < 2 && changed.load(std::memory_order_relaxed)) continue;
            if (groups.size() > 1) {
                for (int k : group) original[k] = bin;
                bank[bin] = BinModel{whole,coding,starts,layout,center(sketches,group),sense};
            }
            if (layout.compact > .2) {
                auto dual = fit_overlay(seqs,group,calls,sense,whole);
                parallel_for(group.size(),workers,[&](int j) {
                    int k = group[j];
                    add_overlaps(seqs[k],calls[k],sense,coding,starts,layout,dual);
                });
            }
            break;
        }
    });
    if (bank.size() > 1) refine_fragments(seqs,calls,sketches,bank,original,threads);
    return calls;
}

int main(int argc, char **argv) {
    try {
        if (argc != 4) throw std::runtime_error("usage: run.sh genome.fna out.gff3 threads");
        int threads = std::stoi(argv[3]);
        if (threads < 1) throw std::runtime_error("threads must be positive");
        auto contigs = read_fasta(argv[1]);
        auto calls = solve(contigs,threads);
        std::ofstream out(argv[2]);
        if (!out) throw std::runtime_error("cannot open GFF3 output");
        out << "##gff-version 3\n";
        int id = 0;
        for (size_t k = 0; k < contigs.size(); ++k) {
            const auto &s = contigs[k];
            for (const auto &g : calls[k]) {
                int stop = g.end(s.size())-3;
                bool gap_end = g.ori ? s.offset > 0 : s.offset+s.size() < s.original_length;
                if (gap_end && !s.stops(g.ori,stop,s.inferred_sense)) continue;
                out << s.name << "\tStrandLoom\tCDS\t" << s.offset+g.l+1 << '\t' << s.offset+g.r
                    << "\t.\t" << (g.ori ? '-' : '+') << "\t0\tID=cds" << ++id << '\n';
            }
        }
        out.close();
        if (!out) throw std::runtime_error("error writing GFF3");
    } catch (const std::exception &e) { std::cerr << e.what() << '\n'; return 1; }
    return 0;
}
