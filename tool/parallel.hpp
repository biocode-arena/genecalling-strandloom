#pragma once
#include "dna.hpp"
#include <atomic>
#include <mutex>
#include <thread>

template<class F> void parallel_for(int count, int threads, F fn) {
    int nt = std::min(count,threads);
    if (nt <= 1) { for (int k = 0; k < count; ++k) fn(k); return; }
    std::atomic<int> next{0};
    std::exception_ptr error;
    std::mutex lock;
    auto worker = [&] {
        try {
            for (;;) {
                int k = next.fetch_add(1,std::memory_order_relaxed);
                if (k >= count) break;
                fn(k);
            }
        } catch (...) {
            std::lock_guard<std::mutex> guard(lock);
            error = std::current_exception();
            next.store(count,std::memory_order_relaxed);
        }
    };
    vector<std::thread> pool;
    for (int i = 1; i < nt; ++i) pool.emplace_back(worker);
    worker();
    for (auto &t : pool) t.join();
    if (error) std::rethrow_exception(error);
}

template<class F> vector<Gene> scan_frames(int threads,F scan) {
    vector<Gene> all;
    if (threads <= 1) {
        for (int f = 0; f < 6; ++f) scan(f/3,f%3,all);
        return all;
    }
    array<vector<Gene>,6> lists;
    parallel_for(6,threads,[&](int f){ scan(f/3,f%3,lists[f]); });
    size_t count = 0;
    for (const auto &v : lists) count += v.size();
    all.reserve(count);
    for (const auto &v : lists) all.insert(all.end(),v.begin(),v.end());
    return all;
}

vector<int> frame_budgets(const vector<Contig> &seqs,const vector<int> &group,int threads) {
    vector<int> budget(group.size(),1);
    for (int used = group.size(); used < threads && !group.empty(); ++used) {
        int best = -1, work = 36000;
        for (size_t j = 0; j < group.size(); ++j) {
            int share = seqs[group[j]].size()/budget[j];
            if (budget[j] < 6 && share > work) { best = j; work = share; }
        }
        if (best < 0) break;
        ++budget[best];
    }
    return budget;
}
