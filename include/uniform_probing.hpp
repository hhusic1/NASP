// Uniformno (nasumično) probanje: svako probanje je nezavisna nasumična pozicija u nizu.
// Ovo je klasična struktura za koju je Yao (1985) dokazao da je optimalna u amortizovanom smislu
// među greedy strategijama, i za koju je pretpostavio da je optimalna i u najgorem slučaju.
//
// Napomena: koristimo nezavisna probanja "sa vraćanjem" (random probing), kao i rad za h_{i,j}(x).
// Teoretski: amortizovano Theta(log 1/delta), najgori slučaj (posljednja ubacivanja) Theta(1/delta).
#pragma once

#include <vector>

#include "common.hpp"

namespace oa {

class UniformProbing {
public:
    UniformProbing(std::uint64_t n, std::uint64_t seed = 1) : slots_(n, EMPTY), seed_(seed) {
        if (n == 0) throw std::invalid_argument("n mora biti > 0");
    }

    std::string name() const { return "uniform"; }
    std::uint64_t size() const { return count_; }
    std::uint64_t capacity() const { return slots_.size(); }

    OpResult insert(Key x) {
        if (count_ + 1 >= slots_.size()) return {false, 0};
        for (std::uint64_t j = 1;; ++j) {
            std::uint64_t pos = probe(x, j);
            if (slots_[pos] == EMPTY) {
                slots_[pos] = x;
                ++count_;
                return {true, j};
            }
        }
    }

    OpResult find(Key x) const {
        for (std::uint64_t j = 1;; ++j) {
            Key k = slots_[probe(x, j)];
            if (k == x) return {true, j};
            if (k == EMPTY) return {false, j};
        }
    }

private:
    std::uint64_t probe(Key x, std::uint64_t j) const { return reduce(hash3(x, 0, j, seed_), slots_.size()); }

    std::vector<Key> slots_;
    std::uint64_t seed_;
    std::uint64_t count_ = 0;
};

}  // namespace oa
