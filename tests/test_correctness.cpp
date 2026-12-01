// Testovi ispravnosti: svaka tabela se poredi sa std::unordered_set.
// Za svaku kombinaciju (veličina n, delta, vrsta ključeva, seed) provjeravamo da:
//   1) svako ubacivanje do n - floor(delta*n) elemenata uspije,
//   2) se svaki ubačeni ključ pronađe (i to odmah nakon ubacivanja i na kraju),
//   3) se nijedan neubačeni ključ ne pronađe,
//   4) ubacivanje preko kapaciteta bude odbijeno.
#include <cinttypes>
#include <cstdio>
#include <random>
#include <unordered_set>
#include <vector>

#include "elastic_hashing.hpp"
#include "funnel_hashing.hpp"
#include "linear_probing.hpp"
#include "uniform_probing.hpp"

using namespace oa;

static int failures = 0;
static int checks = 0;

#define CHECK(cond, ...)                                  \
    do {                                                  \
        ++checks;                                         \
        if (!(cond)) {                                    \
            ++failures;                                   \
            if (failures <= 20) {                         \
                std::printf("  GRESKA: " __VA_ARGS__);    \
                std::printf("\n");                        \
            }                                             \
        }                                                 \
    } while (0)

enum class KeyKind { Random, Sequential, Clustered };

static std::vector<Key> make_keys(std::size_t count, KeyKind kind, std::uint64_t seed) {
    std::vector<Key> keys;
    keys.reserve(count);
    std::unordered_set<Key> seen;
    std::mt19937_64 rng(seed);
    for (std::uint64_t i = 0; keys.size() < count; ++i) {
        Key k = 0;
        switch (kind) {
            case KeyKind::Random: k = rng(); break;
            case KeyKind::Sequential: k = i; break;                       // 0, 1, 2, ...
            case KeyKind::Clustered: k = (i / 7) * 1000003ULL + (i % 7); break;  // grupe bliskih ključeva
        }
        if (k == EMPTY || !seen.insert(k).second) continue;
        keys.push_back(k);
    }
    return keys;
}

static int expected_full_failures = 0;

template <class Table>
static void run_case(Table& t, std::uint64_t n, double delta, KeyKind kind, std::uint64_t seed, bool bounded) {
    const std::uint64_t m = bounded ? max_insertions(n, delta) : n - 1;
    // Kada je floor(delta*n) = 0, traži se 100% puna tabela, što je izvan uslova teorema u radu.
    // Tada funnel hashing smije prijaviti neuspjeh pri posljednjim ubacivanjima (kao u radu: "tabela pukne"),
    // ali tabela mora ostati ispravna za sve što je ubačeno.
    const bool must_be_full = bounded && static_cast<std::uint64_t>(std::floor(delta * n)) == 0;
    const bool may_fail = must_be_full && t.name() == "funnel";
    // Ubacujemo m ključeva, a još 2000 držimo kao "negativne" (nikad ubačene).
    std::vector<Key> keys = make_keys(m + 2000, kind, seed);
    std::unordered_set<Key> reference;
    std::vector<Key> negatives(keys.begin() + m, keys.end());

    std::uint64_t inserted = 0;
    for (std::uint64_t i = 0; i < m; ++i) {
        OpResult r = t.insert(keys[i]);
        if (!r.ok && may_fail) {
            ++expected_full_failures;
            negatives.push_back(keys[i]);  // neuspjelo ubacivanje: ključ ne smije biti pronađen
            continue;
        }
        CHECK(r.ok, "%s n=%" PRIu64 " delta=%.4f: ubacivanje %" PRIu64 "/%" PRIu64 " nije uspjelo", t.name().c_str(), n, delta, i, m);
        if (!r.ok) return;
        reference.insert(keys[i]);
        ++inserted;
        // Odmah nakon ubacivanja ključ mora biti pronađen.
        if (i % 97 == 0) CHECK(t.find(keys[i]).ok, "%s: ključ nije pronađen odmah nakon ubacivanja", t.name().c_str());
    }
    CHECK(t.size() == reference.size(), "%s: size() se ne slaže sa referencom", t.name().c_str());

    for (Key k : reference)
        CHECK(t.find(k).ok, "%s n=%" PRIu64 " delta=%.4f: ubačeni ključ nije pronađen", t.name().c_str(), n, delta);
    for (Key k : negatives)
        CHECK(!t.find(k).ok, "%s n=%" PRIu64 " delta=%.4f: pronađen ključ koji nije ubačen", t.name().c_str(), n, delta);

    if (bounded && inserted == m)
        CHECK(!t.insert(keys[m]).ok, "%s: ubacivanje preko kapaciteta nije odbijeno", t.name().c_str());
}

int main() {
    const std::vector<std::uint64_t> sizes = {1, 2, 3, 7, 64, 1000, 4096, 50000, 131071};
    const std::vector<double> deltas = {0.5, 0.25, 0.1, 0.05, 0.01, 0.001, 0.0001};
    const std::vector<KeyKind> kinds = {KeyKind::Random, KeyKind::Sequential, KeyKind::Clustered};

    int cases = 0;
    for (std::uint64_t n : sizes) {
        for (double delta : deltas) {
            for (KeyKind kind : kinds) {
                for (std::uint64_t seed = 1; seed <= 2; ++seed) {
                    ++cases;
                    if (n >= 2) {  // linearni/uniformni ostavljaju bar jedno prazno mjesto
                        LinearProbing lp(n, seed);
                        run_case(lp, n, delta, kind, seed, /*bounded=*/false);
                        UniformProbing up(n, seed);
                        run_case(up, n, delta, kind, seed, false);
                    }
                    FunnelHashing fh(n, delta, seed);
                    run_case(fh, n, delta, kind, seed, true);
                    ElasticHashing eh(n, delta, 2.0, seed);
                    run_case(eh, n, delta, kind, seed, true);
                    ElasticHashing eo(n, delta, 2.0, seed, /*level_cutoff=*/true);
                    run_case(eo, n, delta, kind, seed, true);
                    ElasticHashing ec(n, delta, 0.25, seed);  // mala konstanta c => česti "skupi" slučaj 3
                    run_case(ec, n, delta, kind, seed, true);
                }
            }
        }
        std::printf("n=%-7" PRIu64 " gotovo (provjera do sada: %d, grešaka: %d)\n", n, checks, failures);
    }

    // Lema 1: phi mora biti injekcija i phi(i,j) = O(i * j^2).
    std::unordered_set<std::uint64_t> phis;
    double worst_ratio = 0.0;
    for (std::uint64_t i = 1; i <= 40; ++i)
        for (std::uint64_t j = 1; j <= 3000; ++j) {
            const std::uint64_t p = elastic_phi(i, j);
            CHECK(phis.insert(p).second, "phi nije injekcija za i=%" PRIu64 " j=%" PRIu64, i, j);
            worst_ratio = std::max(worst_ratio, static_cast<double>(p) / (static_cast<double>(i) * j * j));
        }
    std::printf("phi: injekcija provjerena na 120000 parova, max phi/(i*j^2) = %.2f\n", worst_ratio);

    std::printf("\nUkupno slučajeva: %d, provjera: %d, grešaka: %d\n", cases, checks, failures);
    std::printf("Očekivani neuspjesi funnel hashinga kada se traži 100%% puna tabela (floor(delta*n) = 0): %d\n",
                expected_full_failures);
    std::printf(failures == 0 ? "SVI TESTOVI PROŠLI\n" : "IMA GREŠAKA\n");
    return failures == 0 ? 0 : 1;
}
