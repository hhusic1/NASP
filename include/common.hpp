// Zajednička osnova za sve hash tabele u projektu.
//
// Model problema (Farach-Colton, Krapivin, Kuszmaul, FOCS 2024, arXiv:2501.02305):
//   - niz od n pozicija, u koji ubacujemo n - floor(delta*n) različitih ključeva,
//   - svaki ključ x ima svoju probe sekvencu h_1(x), h_2(x), ...,
//   - ubacivanje bira slobodnu poziciju iz te sekvence i NIKADA ne pomjera
//     ranije ubačene elemente (open addressing without reordering).
//
// Glavna metrika je broj probanja (probes): koliko pozicija u nizu pregledamo.
#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace oa {

using Key = std::uint64_t;

// Vrijednost koja označava prazno mjesto. Ključ jednak ovoj vrijednosti se ne smije ubaciti.
constexpr Key EMPTY = std::numeric_limits<Key>::max();

// splitmix64 finalizer: brza funkcija koja dobro "miješa" bitove 64-bitnog broja.
inline std::uint64_t mix64(std::uint64_t z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// Pseudo-nasumičan 64-bitni broj koji zavisi od ključa i dva "indeksa" (npr. nivo i redni broj probanja).
// Ovim simuliramo nezavisne nasumične hash funkcije h_{a,b}(x), kako rad pretpostavlja.
inline std::uint64_t hash3(Key x, std::uint64_t a, std::uint64_t b, std::uint64_t seed) {
    std::uint64_t h = mix64(x ^ seed);
    h = mix64(h ^ (a * 0xD6E8FEB86659FD93ULL));
    h = mix64(h ^ (b * 0xA0761D6478BD642FULL));
    return h;
}

// Preslikavanje 64-bitnog hasha u interval [0, m) bez dijeljenja ("fastrange", Lemire 2016).
inline std::uint64_t reduce(std::uint64_t h, std::uint64_t m) {
    return static_cast<std::uint64_t>((static_cast<unsigned __int128>(h) * m) >> 64);
}

inline double log2_safe(double x) { return x <= 1.0 ? 0.0 : std::log2(x); }

// Rezultat jedne operacije: da li je uspjela i koliko je probanja napravljeno.
struct OpResult {
    bool ok;
    std::uint64_t probes;
};

// Broj ubacivanja koji tabela veličine n podržava za dati delta: n - floor(delta * n).
inline std::uint64_t max_insertions(std::uint64_t n, double delta) {
    return n - static_cast<std::uint64_t>(std::floor(delta * static_cast<double>(n)));
}

// Zajednički interfejs (koristi se kroz šablone u testovima i benchmarku):
//   std::string name() const;
//   OpResult insert(Key x);   // pretpostavka: x još nije u tabeli (kao u radu)
//   OpResult find(Key x);     // probes = broj pregledanih pozicija do odgovora
//   std::uint64_t size() const, capacity() const;

}  // namespace oa
