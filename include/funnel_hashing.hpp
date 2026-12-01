// Funnel hashing (Farach-Colton, Krapivin, Kuszmaul, Sekcija 3, arXiv:2501.02305).
//
// Greedy strategija koja postiže O(log^2 1/delta) očekivanih probanja u najgorem slučaju,
// čime opovrgava Yaovu hipotezu da je uniformno probanje (Theta(1/delta)) optimalno.
//
// Struktura (L = log2(1/delta)):
//   alpha = ceil(4L + 10) nivoa, bucketi veličine beta = ceil(2L).
//   Niz A = A' + specijalni niz S, gdje je |S| između ceil(delta*n/2) i floor(3*delta*n/4),
//   a |A'| djeljivo sa beta.
//   A' = A_1, ..., A_alpha, gdje je |A_i| = beta * a_i i a_{i+1} = 3*a_i/4 +- 1.
//   Svaki A_i je podijeljen na buckete od beta uzastopnih pozicija.
//
// Ubacivanje ključa x ("lijevak"):
//   za i = 1..alpha: izaberi bucket h_i(x) u A_i; ako u njemu ima prazno mjesto, uzmi prvo.
//   Ako svi pokušaji propadnu, ključ ide u specijalni niz S = B + C:
//     B: uniformno probanje, najviše ceil(log2 log2 n) pokušaja,
//     C: "two-choice" tabela sa bucketima veličine 2*ceil(log2 log2 n); ključ bira dva
//        bucketa a i b i probava naizmjenično a[0], b[0], a[1], b[1], ...
//        (time završi u praznijem bucketu, kod jednakosti u a).
// Pretraga prolazi kroz potpuno isti redoslijed i staje na ključ ili na prvo prazno mjesto.
#pragma once

#include <algorithm>
#include <vector>

#include "common.hpp"

namespace oa {

class FunnelHashing {
public:
    FunnelHashing(std::uint64_t n, double delta, std::uint64_t seed = 1)
        : slots_(n, EMPTY), delta_(delta), seed_(seed), max_ins_(max_insertions(n, delta)) {
        if (n == 0) throw std::invalid_argument("n mora biti > 0");
        if (!(delta > 0.0 && delta < 1.0)) throw std::invalid_argument("delta mora biti u (0,1)");

        const double L = std::log2(1.0 / delta);
        alpha_ = static_cast<std::uint64_t>(std::ceil(4.0 * L + 10.0));
        beta_ = std::max<std::uint64_t>(1, static_cast<std::uint64_t>(std::ceil(2.0 * L)));

        // Veličina specijalnog niza: ceil(delta*n/2), uvećana tako da |A'| bude djeljivo sa beta.
        std::uint64_t s = static_cast<std::uint64_t>(std::ceil(delta * static_cast<double>(n) / 2.0));
        s = std::min(s, n);
        s += (n - s) % beta_;
        const std::uint64_t a_prime = n - s;
        const std::uint64_t buckets_total = a_prime / beta_;

        // Raspodjela bucketa po nivoima geometrijski sa faktorom 3/4 (a_{i+1} = 3a_i/4 +- 1).
        std::vector<double> w(alpha_);
        double wsum = 0.0;
        for (std::uint64_t i = 0; i < alpha_; ++i) {
            w[i] = std::pow(0.75, static_cast<double>(i));
            wsum += w[i];
        }
        level_buckets_.assign(alpha_, 0);
        std::uint64_t assigned = 0;
        for (std::uint64_t i = 0; i < alpha_; ++i) {
            level_buckets_[i] = static_cast<std::uint64_t>(std::floor(buckets_total * w[i] / wsum));
            assigned += level_buckets_[i];
        }
        for (std::uint64_t i = 0; assigned < buckets_total; ++i, ++assigned) level_buckets_[i % alpha_]++;

        level_offset_.assign(alpha_, 0);
        std::uint64_t off = 0;
        for (std::uint64_t i = 0; i < alpha_; ++i) {
            level_offset_[i] = off;
            off += level_buckets_[i] * beta_;
        }

        // Specijalni niz: C dobija (otprilike) polovinu, zaokruženo na cijele buckete; ostatak je B.
        loglog_ = std::max<std::uint64_t>(1, static_cast<std::uint64_t>(std::ceil(log2_safe(log2_safe(static_cast<double>(n))))));
        c_bucket_size_ = 2 * loglog_;
        c_buckets_ = (s / 2) / c_bucket_size_;
        const std::uint64_t c_size = c_buckets_ * c_bucket_size_;
        b_size_ = s - c_size;
        b_offset_ = a_prime;
        c_offset_ = a_prime + b_size_;
    }

    std::string name() const { return "funnel"; }
    std::uint64_t size() const { return count_; }
    std::uint64_t capacity() const { return slots_.size(); }
    std::uint64_t alpha() const { return alpha_; }
    std::uint64_t beta() const { return beta_; }
    std::uint64_t special_inserts() const { return special_inserts_; }

    OpResult insert(Key x) {
        if (count_ >= max_ins_) return {false, 0};
        std::uint64_t probes = 0;
        std::uint64_t pos = locate(x, probes, /*for_insert=*/true);
        if (pos == NOT_FOUND) return {false, probes};  // tabela "pukla" (rad: zanemarljiva vjerovatnoća)
        slots_[pos] = x;
        ++count_;
        if (pos >= b_offset_) ++special_inserts_;
        return {true, probes};
    }

    OpResult find(Key x) const {
        std::uint64_t probes = 0;
        std::uint64_t pos = locate(x, probes, /*for_insert=*/false);
        return {pos != NOT_FOUND && slots_[pos] == x, probes};
    }

private:
    static constexpr std::uint64_t NOT_FOUND = ~0ULL;

    // Prolazi kroz probe sekvencu ključa x u tačno onom redoslijedu kojim radi ubacivanje.
    // Pri ubacivanju vraća prvo prazno mjesto; pri pretrazi vraća poziciju ključa
    // ili NOT_FOUND čim naiđe na prazno mjesto (greedy => ključ ne može biti dalje).
    std::uint64_t locate(Key x, std::uint64_t& probes, bool for_insert) const {
        // 1) Lijevak kroz nivoe A_1..A_alpha.
        for (std::uint64_t i = 0; i < alpha_; ++i) {
            if (level_buckets_[i] == 0) continue;  // nivo ne postoji za ovu veličinu tabele
            const std::uint64_t bucket = reduce(hash3(x, i + 1, 0, seed_), level_buckets_[i]);
            const std::uint64_t base = level_offset_[i] + bucket * beta_;
            // Unutrašnja petlja kroz bucket (beta uzastopnih pozicija): mjesto za odmotavanje/SIMD.
            for (std::uint64_t t = 0; t < beta_; ++t) {
                ++probes;
                const Key k = slots_[base + t];
                if (k == EMPTY) return for_insert ? base + t : NOT_FOUND;
                if (!for_insert && k == x) return base + t;
            }
        }
        // 2) Specijalni niz, dio B: uniformno probanje, ograničen broj pokušaja.
        if (b_size_ > 0) {
            const std::uint64_t budget = c_buckets_ > 0 ? loglog_ : ~0ULL;  // bez C: B je neograničen
            for (std::uint64_t t = 1; t <= budget; ++t) {
                ++probes;
                const std::uint64_t pos = b_offset_ + reduce(hash3(x, alpha_ + 1, t, seed_), b_size_);
                const Key k = slots_[pos];
                if (k == EMPTY) return for_insert ? pos : NOT_FOUND;
                if (!for_insert && k == x) return pos;
                if (budget == ~0ULL && t > 64 * b_size_) break;  // zaštita od beskonačne petlje
            }
        }
        // 3) Specijalni niz, dio C: dva izbora, naizmjenično probanje a[0], b[0], a[1], b[1], ...
        if (c_buckets_ > 0) {
            const std::uint64_t a = c_offset_ + reduce(hash3(x, alpha_ + 2, 0, seed_), c_buckets_) * c_bucket_size_;
            const std::uint64_t b = c_offset_ + reduce(hash3(x, alpha_ + 2, 1, seed_), c_buckets_) * c_bucket_size_;
            for (std::uint64_t t = 0; t < c_bucket_size_; ++t) {
                for (std::uint64_t base : {a, b}) {
                    ++probes;
                    const Key k = slots_[base + t];
                    if (k == EMPTY) return for_insert ? base + t : NOT_FOUND;
                    if (!for_insert && k == x) return base + t;
                }
            }
        }
        return NOT_FOUND;
    }

    std::vector<Key> slots_;
    double delta_;
    std::uint64_t seed_;
    std::uint64_t max_ins_;
    std::uint64_t count_ = 0;
    std::uint64_t special_inserts_ = 0;

    std::uint64_t alpha_ = 0, beta_ = 0;
    std::vector<std::uint64_t> level_buckets_, level_offset_;
    std::uint64_t loglog_ = 1, b_size_ = 0, b_offset_ = 0;
    std::uint64_t c_bucket_size_ = 2, c_buckets_ = 0, c_offset_ = 0;
};

}  // namespace oa
