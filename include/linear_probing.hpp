// Linearni probing (Peterson 1957, analiza Knuth 1963).
// Probe sekvenca: h(x), h(x)+1, h(x)+2, ... (mod n). Greedy: ključ ide na prvo slobodno mjesto.
// Pri popunjenosti 1-delta očekivano ubacivanje košta O(delta^-2) probanja (Knuth).
#pragma once

#include <vector>

#include "common.hpp"

namespace oa {

class LinearProbing {
public:
    LinearProbing(std::uint64_t n, std::uint64_t seed = 1) : slots_(n, EMPTY), seed_(seed) {
        if (n == 0) throw std::invalid_argument("n mora biti > 0");
    }

    std::string name() const { return "linear"; }
    std::uint64_t size() const { return count_; }
    std::uint64_t capacity() const { return slots_.size(); }

    OpResult insert(Key x) {
        if (count_ + 1 >= slots_.size()) return {false, 0};  // uvijek ostavljamo bar 1 prazno mjesto
        std::uint64_t n = slots_.size();
        std::uint64_t pos = reduce(hash3(x, 0, 0, seed_), n);
        std::uint64_t probes = 1;
        while (slots_[pos] != EMPTY) {         // grananje: da li je pozicija zauzeta
            pos = (pos + 1 == n) ? 0 : pos + 1;  // prelazak sa kraja niza na početak
            ++probes;
        }
        slots_[pos] = x;
        ++count_;
        return {true, probes};
    }

    OpResult find(Key x) const {
        std::uint64_t n = slots_.size();
        std::uint64_t pos = reduce(hash3(x, 0, 0, seed_), n);
        std::uint64_t probes = 1;
        while (true) {
            Key k = slots_[pos];
            if (k == x) return {true, probes};
            if (k == EMPTY) return {false, probes};  // greedy: prazno mjesto => ključ ne postoji
            pos = (pos + 1 == n) ? 0 : pos + 1;
            ++probes;
        }
    }

private:
    std::vector<Key> slots_;
    std::uint64_t seed_;
    std::uint64_t count_ = 0;
};

}  // namespace oa
