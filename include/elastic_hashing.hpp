// Elastic hashing (Farach-Colton, Krapivin, Kuszmaul, Sekcija 2, arXiv:2501.02305).
//
// Negreedy strategija bez premještanja elemenata koja postiže:
//   - O(1) amortizovanih očekivanih probanja (prosjek preko svih ključeva),
//   - O(log 1/delta) očekivanih probanja u najgorem slučaju.
//
// Struktura:
//   Niz A veličine n podijeljen je na A_1, A_2, ..., A_ceil(log n), |A_{i+1}| = |A_i|/2 +- 1.
//   h_{i,j}(x) je j-ta nasumična pozicija ključa x u nizu A_i (dvodimenzionalna probe sekvenca).
//   Ona se preslikava u jednodimenzionalnu sekvencu preko injekcije phi(i,j) (Lema 1):
//   ključ smješten na h_{i,j}(x) ima složenost probanja phi(i,j) = O(i * j^2).
//
// Ubacivanje ide u "batch-evima":
//   B_0 puni A_1 do ceil(0.75|A_1|) (greedy kroz h_{1,1}, h_{1,2}, ...).
//   B_i (i >= 1) ubacuje samo u A_i i A_{i+1}, dok A_i ne dobije |A_i| - floor(delta|A_i|/2)
//   elemenata, a A_{i+1} ceil(0.75|A_{i+1}|) elemenata. Neka su eps1, eps2 udjeli slobodnih
//   mjesta u A_i i A_{i+1}, i f(eps) = c * min(log^2(1/eps), log(1/delta)):
//     Slučaj 1: eps1 > delta/2 i eps2 > 0.25 -> probaj h_{i,1..f(eps1)}; ako je sve zauzeto,
//               uzmi prvo slobodno iz h_{i+1,1}, h_{i+1,2}, ...
//     Slučaj 2: eps1 <= delta/2 -> prvo slobodno iz h_{i+1,1}, h_{i+1,2}, ...
//     Slučaj 3: eps2 <= 0.25   -> prvo slobodno iz h_{i,1}, h_{i,2}, ... ("skupi" slučaj, rijedak)
//
// Pretraga: pošto strategija NIJE greedy, prazno mjesto ne znači da ključ ne postoji.
// Pretraga zato prolazi kroz parove (i,j) redom po phi(i,j) dok ne nađe ključ.
// Za nepostojeće ključeve staje kada phi pređe najveći phi koji je ikad iskorišten (max_phi_).
// To je naš izbor pravila zaustavljanja: rad ne daje garancije za negativne upite.
//
// NAŠE POBOLJŠANJE (level_cutoff = true): za svaki nivo pamtimo najveći j koji je ikad
// iskorišten (max_j_). Pretraga i dalje ide redom po phi, ali preskače parove (i,j) sa
// j > max_j_[i], jer tu sigurno nema nijednog ključa. Nivoi u koje još ništa nije ubačeno
// se preskaču u potpunosti. Ispravnost je ista, a broj stvarnih probanja je mnogo manji.
#pragma once

#include <algorithm>
#include <vector>

#include "common.hpp"

namespace oa {

// Injekcija iz Leme 1: binarni zapis phi(i,j) je 1 b1 1 b2 ... 1 bq 0 a1 ... ap,
// gdje su b1..bq bitovi broja j, a a1..ap bitovi broja i (od najznačajnijeg).
// Vrijedi phi(i,j) <= O(i * j^2). Pretpostavka: i, j >= 1.
inline std::uint64_t elastic_phi(std::uint64_t i, std::uint64_t j) {
    std::uint64_t r = 0;
    const int qbits = 64 - __builtin_clzll(j);
    for (int b = qbits - 1; b >= 0; --b) r = (r << 2) | 2ULL | ((j >> b) & 1ULL);  // "1" pa bit od j
    const int pbits = 64 - __builtin_clzll(i);
    r = (r << 1);               // separator "0"
    r = (r << pbits) | i;       // bitovi od i
    return r;
}

class ElasticHashing {
public:
    struct FindDetail {
        bool ok;
        std::uint64_t probes;  // stvarno pregledane pozicije u našoj pretrazi
        std::uint64_t phi;     // teorijska složenost probanja iz rada (indeks u 1D sekvenci)
    };

    ElasticHashing(std::uint64_t n, double delta, double c = 2.0, std::uint64_t seed = 1, bool level_cutoff = false)
        : slots_(n, EMPTY), delta_(delta), c_(c), seed_(seed), max_ins_(max_insertions(n, delta)),
          level_cutoff_(level_cutoff) {
        if (n == 0) throw std::invalid_argument("n mora biti > 0");
        if (!(delta > 0.0 && delta < 1.0)) throw std::invalid_argument("delta mora biti u (0,1)");
        log_inv_delta_ = std::log2(1.0 / delta);

        // |A_1| = ceil(n/2), svaki sljedeći otprilike pola preostalog: |A_{i+1}| = |A_i|/2 +- 1.
        std::uint64_t rem = n, off = 0;
        while (rem > 0) {
            const std::uint64_t s = (rem + 1) / 2;
            size_.push_back(s);
            offset_.push_back(off);
            off += s;
            rem -= s;
        }
        cnt_.assign(size_.size(), 0);
        max_j_.assign(size_.size(), 0);
    }

    std::string name() const { return level_cutoff_ ? "elastic_opt" : "elastic"; }
    std::uint64_t size() const { return count_; }
    std::uint64_t capacity() const { return slots_.size(); }
    std::uint64_t levels() const { return size_.size(); }
    std::uint64_t max_phi() const { return max_phi_; }
    std::uint64_t case_count(int k) const { return case_count_[k]; }  // 0 = batch B_0, 1..3 = slučajevi, 4 = rezerva

    OpResult insert(Key x) {
        if (count_ >= max_ins_) return {false, 0};
        advance_batch();
        std::uint64_t probes = 0;

        if (batch_ == 0) {  // B_0: greedy u A_1
            ++case_count_[0];
            return place_first_free(x, 0, probes);
        }
        const std::uint64_t k1 = batch_ - 1, k2 = batch_;  // indeksi (od 0) nizova A_i i A_{i+1}
        if (k2 >= size_.size()) {  // nema više nizova: rezerva (ne bi se trebalo desiti za realne n)
            return place_fallback(x, probes);
        }
        const bool a1_done = free_of(k1) <= full_slack(k1);  // eps1 <= delta/2
        const bool a2_done = cnt_[k2] >= target75(k2);       // eps2 <= 0.25

        if (!a1_done && !a2_done) {  // Slučaj 1
            ++case_count_[1];
            const double eps1 = static_cast<double>(free_of(k1)) / static_cast<double>(size_[k1]);
            const std::uint64_t limit = f(eps1);
            for (std::uint64_t j = 1; j <= limit; ++j) {
                ++probes;
                const std::uint64_t pos = probe(x, k1, j);
                if (slots_[pos] == EMPTY) return commit(x, pos, k1, j, probes);
            }
            return place_first_free(x, k2, probes);
        }
        if (a1_done) {  // Slučaj 2
            ++case_count_[2];
            return place_first_free(x, k2, probes);
        }
        ++case_count_[3];  // Slučaj 3 (skupi)
        return place_first_free(x, k1, probes);
    }

    FindDetail find_detail(Key x) const {
        ensure_order();
        std::uint64_t probes = 0;
        for (const auto& e : order_) {
            if (e.phi > max_phi_) break;  // nijedan ključ nije smješten dalje od ovoga
            if (level_cutoff_ && e.j > max_j_[e.level]) continue;  // naše poboljšanje: bez probanja
            ++probes;
            if (slots_[probe(x, e.level, e.j)] == x) return {true, probes, e.phi};
        }
        return {false, probes, 0};
    }

    OpResult find(Key x) const {
        const FindDetail d = find_detail(x);
        return {d.ok, d.probes};
    }

private:
    struct OrderEntry {
        std::uint64_t phi;
        std::uint32_t level;
        std::uint32_t j;
    };

    std::uint64_t probe(Key x, std::uint64_t k, std::uint64_t j) const {
        return offset_[k] + reduce(hash3(x, k + 1, j, seed_), size_[k]);
    }
    std::uint64_t free_of(std::uint64_t k) const { return size_[k] - cnt_[k]; }
    // floor(delta*|A_k|/2): koliko slobodnih mjesta A_k zadržava kada je "pun".
    std::uint64_t full_slack(std::uint64_t k) const {
        return static_cast<std::uint64_t>(std::floor(delta_ * static_cast<double>(size_[k]) / 2.0));
    }
    // ceil(0.75 * |A_k|), cjelobrojno.
    std::uint64_t target75(std::uint64_t k) const { return (3 * size_[k] + 3) / 4; }

    // f(eps) = c * min(log^2(1/eps), log(1/delta)), najmanje 1 pokušaj.
    std::uint64_t f(double eps) const {
        const double l = log2_safe(1.0 / eps);
        const double v = c_ * std::min(l * l, log_inv_delta_);
        return std::max<std::uint64_t>(1, static_cast<std::uint64_t>(std::ceil(v)));
    }

    // Prelazak na sljedeći batch kada su ciljevi trenutnog batcha ispunjeni.
    void advance_batch() {
        if (batch_ == 0 && cnt_[0] >= target75(0)) batch_ = 1;
        while (batch_ >= 1 && batch_ < size_.size() &&
               free_of(batch_ - 1) <= full_slack(batch_ - 1) && cnt_[batch_] >= target75(batch_)) {
            ++batch_;
        }
    }

    OpResult place_first_free(Key x, std::uint64_t k, std::uint64_t& probes) {
        if (free_of(k) == 0) return place_fallback(x, probes);
        for (std::uint64_t j = 1;; ++j) {
            ++probes;
            const std::uint64_t pos = probe(x, k, j);
            if (slots_[pos] == EMPTY) return commit(x, pos, k, j, probes);
        }
    }

    // Rezerva: uniformno probanje u bilo kojem nizu koji još ima mjesta.
    OpResult place_fallback(Key x, std::uint64_t& probes) {
        for (std::uint64_t k = 0; k < size_.size(); ++k) {
            if (free_of(k) > 0) {
                ++case_count_[4];
                for (std::uint64_t j = 1;; ++j) {
                    ++probes;
                    const std::uint64_t pos = probe(x, k, j);
                    if (slots_[pos] == EMPTY) return commit(x, pos, k, j, probes);
                }
            }
        }
        return {false, probes};
    }

    OpResult commit(Key x, std::uint64_t pos, std::uint64_t k, std::uint64_t j, std::uint64_t probes) {
        slots_[pos] = x;
        ++cnt_[k];
        ++count_;
        max_j_[k] = std::max(max_j_[k], j);
        max_phi_ = std::max(max_phi_, elastic_phi(k + 1, j));
        return {true, probes};
    }

    // Lista parova (nivo, j) sortirana po phi; proširuje se kada max_phi_ poraste.
    void ensure_order() const {
        if (covered_phi_ >= max_phi_ && !order_.empty()) return;
        const std::uint64_t bound = std::max<std::uint64_t>(max_phi_, 2 * covered_phi_ + 64);
        order_.clear();
        for (std::uint64_t k = 0; k < size_.size(); ++k) {
            for (std::uint64_t j = 1;; ++j) {  // phi je rastuća po j za fiksan nivo
                const std::uint64_t p = elastic_phi(k + 1, j);
                if (p > bound) break;
                order_.push_back({p, static_cast<std::uint32_t>(k), static_cast<std::uint32_t>(j)});
            }
        }
        std::sort(order_.begin(), order_.end(), [](const OrderEntry& a, const OrderEntry& b) { return a.phi < b.phi; });
        covered_phi_ = bound;
    }

    std::vector<Key> slots_;
    double delta_, c_;
    std::uint64_t seed_;
    std::uint64_t max_ins_;
    double log_inv_delta_ = 0.0;
    bool level_cutoff_;
    std::vector<std::uint64_t> size_, offset_, cnt_, max_j_;
    std::uint64_t count_ = 0;
    std::uint64_t batch_ = 0;
    std::uint64_t max_phi_ = 0;
    std::uint64_t case_count_[5] = {0, 0, 0, 0, 0};

    mutable std::vector<OrderEntry> order_;
    mutable std::uint64_t covered_phi_ = 0;
};

}  // namespace oa
