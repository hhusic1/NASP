// Eksperimentalna evaluacija: broj probanja i vrijeme za sve četiri tabele.
//
// Pokretanje:  ./build/benchmark --out results [--n 1048576] [--seeds 3] [--c 4] [--keys fajl.txt] [--quick]
//
// Rezultati (CSV) idu u direktorij --out:
//   main.csv    po (tabela, delta, seed): prosječan/rep/maksimalan broj probanja i vrijeme po operaciji
//   curve.csv   kako broj probanja raste dok se tabela puni (delta = 0.001)
//   csweep.csv  uticaj konstante c na elastic hashing
//   hist.csv    raspodjela broja probanja pri pretrazi (delta = 0.01)
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

#include "elastic_hashing.hpp"
#include "funnel_hashing.hpp"
#include "linear_probing.hpp"
#include "uniform_probing.hpp"

using namespace oa;
using Clock = std::chrono::steady_clock;

struct Config {
    std::uint64_t n = 1ULL << 20;
    int seeds = 3;
    double c = 2.0;
    std::string out = "results";
    std::string keys_file;
    bool quick = false;
    std::vector<double> deltas = {0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0002, 0.0001};
};

static volatile std::uint64_t g_sink = 0;  // sprječava da kompajler izbaci mjerene petlje

// ---------- ključevi ----------

static std::vector<Key> g_file_keys;  // ključevi iz fajla (opcionalno), već heširani u 64 bita

static std::uint64_t fnv1a(const std::string& s) {
    std::uint64_t h = 1469598103934665603ULL;
    for (unsigned char ch : s) h = (h ^ ch) * 1099511628211ULL;
    return mix64(h);
}

static void load_keys_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("ne mogu otvoriti " + path);
    std::unordered_set<Key> seen;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        Key k = fnv1a(line);
        if (k != EMPTY && seen.insert(k).second) g_file_keys.push_back(k);
    }
    std::printf("Učitano %zu jedinstvenih ključeva iz %s\n", g_file_keys.size(), path.c_str());
}

// Vraća `count` pozitivnih (za ubacivanje) i `neg` negativnih ključeva (nikad ubačenih).
static void make_keys(std::uint64_t count, std::uint64_t neg, std::uint64_t seed, std::vector<Key>& pos, std::vector<Key>& negk) {
    pos.clear();
    negk.clear();
    std::mt19937_64 rng(seed * 7919 + 17);
    if (!g_file_keys.empty()) {
        if (g_file_keys.size() < count + neg) throw std::runtime_error("premalo ključeva u fajlu za ovaj n");
        std::vector<Key> k = g_file_keys;
        std::shuffle(k.begin(), k.end(), rng);
        pos.assign(k.begin(), k.begin() + count);
        negk.assign(k.begin() + count, k.begin() + count + neg);
        return;
    }
    std::unordered_set<Key> seen;
    seen.reserve((count + neg) * 2);
    while (pos.size() < count) {
        Key k = rng();
        if (k != EMPTY && seen.insert(k).second) pos.push_back(k);
    }
    while (negk.size() < neg) {
        Key k = rng();
        if (k != EMPTY && seen.insert(k).second) negk.push_back(k);
    }
}

// ---------- pravljenje tabela ----------

enum class Kind { Linear, Uniform, Funnel, Elastic, ElasticOpt };
static const char* kind_name(Kind k) {
    switch (k) {
        case Kind::Linear: return "linear";
        case Kind::Uniform: return "uniform";
        case Kind::Funnel: return "funnel";
        case Kind::Elastic: return "elastic";
        default: return "elastic_opt";
    }
}

// Broj probanja pri pretrazi i, za elastic, teorijski phi.
template <class T>
static std::uint64_t search_probes(const T& t, Key k, std::uint64_t* phi) {
    if constexpr (std::is_same_v<T, ElasticHashing>) {
        auto d = t.find_detail(k);
        if (phi) *phi = d.phi;
        return d.probes;
    } else {
        if (phi) *phi = 0;
        return t.find(k).probes;
    }
}

// ---------- eksperiment 1: glavna tabela ----------

struct Row {
    double ins_avg = 0, ins_tail = 0, ins_max = 0;
    double pos_avg = 0, pos_tail = 0, pos_max = 0;
    double neg_avg = 0;
    double phi_avg = 0;
    double t_ins = 0, t_pos = 0, t_neg = 0;  // ns po operaciji
    double failures = 0;
    std::string extra;
};

template <class T>
static Row measure(T& t, const std::vector<Key>& keys, const std::vector<Key>& neg, std::uint64_t tail) {
    Row r;
    const std::uint64_t m = keys.size();
    std::vector<std::uint64_t> ins(m);

    auto t0 = Clock::now();
    for (std::uint64_t i = 0; i < m; ++i) {
        OpResult res = t.insert(keys[i]);
        ins[i] = res.probes;
        if (!res.ok) r.failures += 1;
    }
    auto t1 = Clock::now();
    r.t_ins = std::chrono::duration<double, std::nano>(t1 - t0).count() / m;

    // Vrijeme pozitivnih pretraga (svi ključevi, nasumičnim redoslijedom zbog keša).
    std::vector<Key> order = keys;
    std::shuffle(order.begin(), order.end(), std::mt19937_64(99));
    std::uint64_t acc = 0;
    t0 = Clock::now();
    for (Key k : order) acc += t.find(k).ok;
    t1 = Clock::now();
    r.t_pos = std::chrono::duration<double, std::nano>(t1 - t0).count() / m;
    g_sink += acc;

    t0 = Clock::now();
    for (Key k : neg) acc += t.find(k).probes;
    t1 = Clock::now();
    r.t_neg = std::chrono::duration<double, std::nano>(t1 - t0).count() / neg.size();
    g_sink += acc;

    // Brojanje probanja (odvojeno od mjerenja vremena).
    double s_ins = 0, s_pos = 0, s_phi = 0, s_ins_tail = 0, s_pos_tail = 0;
    for (std::uint64_t i = 0; i < m; ++i) {
        std::uint64_t phi = 0;
        const std::uint64_t p = search_probes(t, keys[i], &phi);
        s_ins += ins[i];
        s_pos += p;
        s_phi += phi;
        r.ins_max = std::max<double>(r.ins_max, ins[i]);
        r.pos_max = std::max<double>(r.pos_max, p);
        if (i + tail >= m) {
            s_ins_tail += ins[i];
            s_pos_tail += p;
        }
    }
    double s_neg = 0;
    for (Key k : neg) s_neg += t.find(k).probes;

    const double tl = static_cast<double>(std::min(tail, m));
    r.ins_avg = s_ins / m;
    r.pos_avg = s_pos / m;
    r.phi_avg = s_phi / m;
    r.ins_tail = s_ins_tail / tl;
    r.pos_tail = s_pos_tail / tl;
    r.neg_avg = s_neg / neg.size();
    return r;
}

static Row run_one(Kind kind, std::uint64_t n, double delta, std::uint64_t seed, double c,
                   const std::vector<Key>& keys, const std::vector<Key>& neg, std::uint64_t tail) {
    switch (kind) {
        case Kind::Linear: { LinearProbing t(n, seed); return measure(t, keys, neg, tail); }
        case Kind::Uniform: { UniformProbing t(n, seed); return measure(t, keys, neg, tail); }
        case Kind::Funnel: {
            FunnelHashing t(n, delta, seed);
            Row r = measure(t, keys, neg, tail);
            r.extra = "special_frac=" + std::to_string(static_cast<double>(t.special_inserts()) / keys.size());
            return r;
        }
        default: {
            ElasticHashing t(n, delta, c, seed, kind == Kind::ElasticOpt);
            Row r = measure(t, keys, neg, tail);
            r.extra = "levels=" + std::to_string(t.levels()) + ";max_phi=" + std::to_string(t.max_phi()) +
                      ";case0=" + std::to_string(t.case_count(0)) + ";case1=" + std::to_string(t.case_count(1)) +
                      ";case2=" + std::to_string(t.case_count(2)) + ";case3=" + std::to_string(t.case_count(3)) +
                      ";fallback=" + std::to_string(t.case_count(4));
            return r;
        }
    }
}

static void experiment_main(const Config& cfg) {
    const std::string path = cfg.out + "/main.csv";
    FILE* f = std::fopen(path.c_str(), "w");
    std::fprintf(f, "table,delta,seed,n,inserted,ins_avg,ins_tail,ins_max,pos_avg,pos_tail,pos_max,neg_avg,phi_avg,"
                    "t_ins_ns,t_pos_ns,t_neg_ns,failures,extra\n");
    for (double delta : cfg.deltas) {
        const std::uint64_t m = max_insertions(cfg.n, delta);
        // "Rep": posljednjih floor(delta*n/4) ubacivanja (najmanje 50), tj. ključevi ubačeni dok je
        // udio slobodnih mjesta između 1.25*delta i delta. Aproksimacija "najgoreg slučaja" iz rada.
        const std::uint64_t tail = std::max<std::uint64_t>(50, static_cast<std::uint64_t>(delta * cfg.n / 4));
        for (int seed = 1; seed <= cfg.seeds; ++seed) {
            std::vector<Key> keys, neg;
            make_keys(m, 2000, seed, keys, neg);
            for (Kind kind : {Kind::Linear, Kind::Uniform, Kind::Funnel, Kind::Elastic, Kind::ElasticOpt}) {
                // Linearni probing pri ekstremnoj popunjenosti traje predugo (O(1/delta^2) po upitu),
                // pa ga za delta < 0.001 preskačemo, a za delta < 0.005 koristimo manje negativnih upita.
                if (kind == Kind::Linear && delta < 0.001) continue;
                std::vector<Key> neg_use = neg;
                if (kind == Kind::Linear && delta < 0.005) neg_use.resize(300);
                auto t0 = Clock::now();
                Row r = run_one(kind, cfg.n, delta, seed, cfg.c, keys, neg_use, tail);
                double secs = std::chrono::duration<double>(Clock::now() - t0).count();
                std::fprintf(f, "%s,%g,%d,%" PRIu64 ",%" PRIu64 ",%.4f,%.4f,%.0f,%.4f,%.4f,%.0f,%.4f,%.4f,%.2f,%.2f,%.2f,%.0f,%s\n",
                             kind_name(kind), delta, seed, cfg.n, m, r.ins_avg, r.ins_tail, r.ins_max, r.pos_avg,
                             r.pos_tail, r.pos_max, r.neg_avg, r.phi_avg, r.t_ins, r.t_pos, r.t_neg, r.failures,
                             r.extra.c_str());
                std::fflush(f);
                std::printf("  %-8s delta=%-6g seed=%d  pretraga avg=%7.2f rep=%9.2f  neg=%10.1f  [%5.1fs]\n",
                            kind_name(kind), delta, seed, r.pos_avg, r.pos_tail, r.neg_avg, secs);
            }
        }
    }
    std::fclose(f);
}

// ---------- eksperiment 2: rast broja probanja tokom punjenja ----------

// Bin po udjelu slobodnih mjesta u trenutku ubacivanja: 4 bina po faktoru 2 (log skala).
static int free_bin(double free_frac) { return static_cast<int>(std::floor(-4.0 * std::log2(free_frac))); }

template <class T>
static void curve_for(T& t, const char* name, const std::vector<Key>& keys, std::uint64_t n, FILE* f) {
    std::map<int, std::pair<double, double>> ins_sum, pos_sum;  // bin -> (suma, broj)
    std::vector<std::uint64_t> ins(keys.size());
    for (std::uint64_t i = 0; i < keys.size(); ++i) ins[i] = t.insert(keys[i]).probes;
    for (std::uint64_t i = 0; i < keys.size(); ++i) {
        const double free_frac = 1.0 - static_cast<double>(i) / n;
        const int b = free_bin(free_frac);
        ins_sum[b].first += ins[i];
        ins_sum[b].second += 1;
        pos_sum[b].first += search_probes(t, keys[i], nullptr);
        pos_sum[b].second += 1;
    }
    for (auto& [b, v] : ins_sum) {
        const double center = std::pow(2.0, -(b + 0.5) / 4.0);
        std::fprintf(f, "%s,%d,%.6g,%.4f,%.4f,%.0f\n", name, b, center, v.first / v.second,
                     pos_sum[b].first / pos_sum[b].second, v.second);
    }
}

static void experiment_curve(const Config& cfg) {
    const double delta = 0.001;
    const std::string path = cfg.out + "/curve.csv";
    FILE* f = std::fopen(path.c_str(), "w");
    std::fprintf(f, "table,bin,free_frac,ins_avg,pos_avg,count\n");
    const std::uint64_t m = max_insertions(cfg.n, delta);
    std::vector<Key> keys, neg;
    make_keys(m, 1, 1, keys, neg);
    { LinearProbing t(cfg.n, 1); curve_for(t, "linear", keys, cfg.n, f); }
    { UniformProbing t(cfg.n, 1); curve_for(t, "uniform", keys, cfg.n, f); }
    { FunnelHashing t(cfg.n, delta, 1); curve_for(t, "funnel", keys, cfg.n, f); }
    { ElasticHashing t(cfg.n, delta, cfg.c, 1); curve_for(t, "elastic", keys, cfg.n, f); }
    { ElasticHashing t(cfg.n, delta, cfg.c, 1, true); curve_for(t, "elastic_opt", keys, cfg.n, f); }
    std::fclose(f);
    std::printf("  curve.csv gotov\n");
}

// ---------- eksperiment 3: konstanta c u elastic hashingu ----------

static void experiment_csweep(const Config& cfg) {
    const std::string path = cfg.out + "/csweep.csv";
    FILE* f = std::fopen(path.c_str(), "w");
    std::fprintf(f, "c,delta,seed,ins_avg,ins_tail,pos_avg,pos_tail,pos_max,neg_avg,t_ins_ns,t_pos_ns,extra\n");
    for (double c : {0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0}) {
        for (double delta : {0.1, 0.01, 0.001}) {
            for (int seed = 1; seed <= std::min(cfg.seeds, 2); ++seed) {
                std::vector<Key> keys, neg;
                make_keys(max_insertions(cfg.n, delta), 1000, seed, keys, neg);
                ElasticHashing t(cfg.n, delta, c, seed);
                Row r = measure(t, keys, neg, std::max<std::uint64_t>(50, static_cast<std::uint64_t>(delta * cfg.n / 4)));
                std::fprintf(f, "%g,%g,%d,%.4f,%.4f,%.4f,%.4f,%.0f,%.4f,%.2f,%.2f,case3=%" PRIu64 ";fallback=%" PRIu64 ";max_phi=%" PRIu64 "\n", c,
                             delta, seed, r.ins_avg, r.ins_tail, r.pos_avg, r.pos_tail, r.pos_max, r.neg_avg, r.t_ins,
                             r.t_pos, t.case_count(3), t.case_count(4), t.max_phi());
                std::fflush(f);
            }
        }
        std::printf("  c=%g gotov\n", c);
    }
    std::fclose(f);
}

// ---------- eksperiment 4: histogram broja probanja ----------

template <class T>
static void hist_for(T& t, const char* name, const std::vector<Key>& keys, FILE* f) {
    for (Key k : keys) t.insert(k);
    std::map<std::uint64_t, std::uint64_t> h;
    for (Key k : keys) h[search_probes(t, k, nullptr)]++;
    for (auto& [p, cnt] : h) std::fprintf(f, "%s,%" PRIu64 ",%" PRIu64 "\n", name, p, cnt);
}

static void experiment_hist(const Config& cfg) {
    const double delta = 0.01;
    const std::string path = cfg.out + "/hist.csv";
    FILE* f = std::fopen(path.c_str(), "w");
    std::fprintf(f, "table,probes,count\n");
    std::vector<Key> keys, neg;
    make_keys(max_insertions(cfg.n, delta), 1, 3, keys, neg);
    { LinearProbing t(cfg.n, 3); hist_for(t, "linear", keys, f); }
    { UniformProbing t(cfg.n, 3); hist_for(t, "uniform", keys, f); }
    { FunnelHashing t(cfg.n, delta, 3); hist_for(t, "funnel", keys, f); }
    { ElasticHashing t(cfg.n, delta, cfg.c, 3); hist_for(t, "elastic", keys, f); }
    { ElasticHashing t(cfg.n, delta, cfg.c, 3, true); hist_for(t, "elastic_opt", keys, f); }
    std::fclose(f);
    std::printf("  hist.csv gotov\n");
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("nedostaje vrijednost za " + a);
            return argv[++i];
        };
        if (a == "--n") cfg.n = std::stoull(next());
        else if (a == "--seeds") cfg.seeds = std::stoi(next());
        else if (a == "--c") cfg.c = std::stod(next());
        else if (a == "--out") cfg.out = next();
        else if (a == "--keys") cfg.keys_file = next();
        else if (a == "--quick") cfg.quick = true;
        else { std::fprintf(stderr, "nepoznat argument: %s\n", a.c_str()); return 1; }
    }
    if (cfg.quick) {
        cfg.n = 1ULL << 16;
        cfg.seeds = 1;
        cfg.deltas = {0.5, 0.1, 0.01, 0.001, 0.0001};
    }
    if (!cfg.keys_file.empty()) load_keys_file(cfg.keys_file);
    std::filesystem::create_directories(cfg.out);  // radi i na Linuxu i na Windowsu

    std::printf("n = %" PRIu64 ", seeds = %d, c = %g\n", cfg.n, cfg.seeds, cfg.c);
    std::printf("[1/4] glavni eksperiment\n");
    experiment_main(cfg);
    std::printf("[2/4] krivulja punjenja\n");
    experiment_curve(cfg);
    std::printf("[3/4] uticaj konstante c\n");
    experiment_csweep(cfg);
    std::printf("[4/4] histogram\n");
    experiment_hist(cfg);
    std::printf("Gotovo. Rezultati su u %s/\n", cfg.out.c_str());
    return 0;
}
