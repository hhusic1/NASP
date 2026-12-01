# Hash tabele sa otvorenim adresiranjem bez premještanja elemenata

Implementacija i eksperimentalna evaluacija struktura iz rada:

> M. Farach-Colton, A. Krapivin, W. Kuszmaul, „Optimal Bounds for Open Addressing Without Reordering",
> *Proc. 2024 IEEE 65th Annual Symposium on Foundations of Computer Science (FOCS)*, 2024, str. 594–605.
> doi: 10.1109/FOCS61266.2024.00045. Dostupno i kao arXiv:2501.02305.

Tim: Haris Husić, Haris Macić, Kerim Hajdar.

## Šta je implementirano

| Fajl | Struktura | Teorija (δ = udio slobodnih mjesta) |
|---|---|---|
| `include/linear_probing.hpp` | Linearni probing (bazna linija) | ubacivanje O(δ⁻²) (Knuth) |
| `include/uniform_probing.hpp` | Uniformno probanje (bazna linija, Yao 1985) | amortizovano Θ(log δ⁻¹), najgori slučaj Θ(δ⁻¹) |
| `include/funnel_hashing.hpp` | Funnel hashing (Sekcija 3 rada) | najgori slučaj O(log² δ⁻¹) |
| `include/elastic_hashing.hpp` | Elastic hashing (Sekcija 2 rada) | amortizovano O(1), najgori slučaj O(log δ⁻¹) |
| `include/common.hpp` | hash funkcije, zajednički tipovi | |

Sve tabele dijele isti interfejs: `insert(key)` i `find(key)` vraćaju da li je operacija uspjela
i **broj probanja** (koliko pozicija u nizu je pregledano). Ključevi su 64-bitni brojevi.

### Naše odluke koje rad ne propisuje

1. **Hash funkcije.** Rad pretpostavlja potpuno nasumične probe sekvence. Mi ih simuliramo
   funkcijom `hash3(x, a, b)` zasnovanom na splitmix64 (`common.hpp`), a broj u interval `[0, m)`
   preslikavamo bez dijeljenja (Lemireov „fastrange").
2. **Pretraga kod elastic hashinga.** Elastic hashing nije greedy, pa prazno mjesto ne znači da
   ključ ne postoji. Pretraga prolazi kroz parove (i, j) redom po φ(i, j) iz Leme 1, a za
   nepostojeće ključeve staje kada φ pređe najveći φ koji je ikad iskorišten.
3. **Naše poboljšanje pretrage (`elastic_opt`).** Za svaki nivo pamtimo najveći iskorišteni j i
   preskačemo parove (i, j) iznad njega, jer tu sigurno nema ključeva. Redoslijed i ispravnost
   ostaju isti, a broj stvarnih probanja je znatno manji (vidi grafike 1, 2 i 4).
4. **Konstanta c** u f(ε) = c · min(log² ε⁻¹, log δ⁻¹). Rad je ne određuje („velika konstanta").
   Eksperimentalno (graf 8) najbolje radi c ≈ 2, što je i podrazumijevana vrijednost. Za c ≤ 1
   često se javlja „skupi" slučaj 3 i pretraga postaje znatno sporija.
5. **Funnel hashing za male tabele.** Za vrlo male n neki nivoi imaju 0 bucketa i preskaču se.
   Ako specijalni niz nema dio C, dio B koristi neograničeno uniformno probanje.

## Pokretanje

Potrebno: g++ sa podrškom za C++17 (testirano sa GCC 13 na Linuxu i GCC 16.2 iz MSYS2 na Windowsu),
Python 3 sa matplotlib (`python -m pip install matplotlib`).

```bash
make test     # testovi ispravnosti (sa AddressSanitizer-om), traje nekoliko minuta
make bench    # puni benchmark, n = 2^20, rezultati u results/*.csv
make plots    # grafici u plots/*.png
make quick    # brza provjera: mali benchmark (n = 2^16) + grafici u plots_quick/
```

**Windows (MSYS2 / MinGW-w64):** isti ciljevi, ali komanda je `mingw32-make` (npr. `mingw32-make test`),
a `C:\msys64\ucrt64\bin` mora biti u PATH-u. Makefile sam prepoznaje Windows: testovi se prave bez
AddressSanitizer-a (MinGW ga nema), programi se linkaju statički (`-static`), a za grafike se poziva `python`.

Opcije benchmarka: `--n`, `--seeds`, `--c`, `--keys fajl.txt` (stvarni ključevi, jedan po liniji).

## Testovi ispravnosti

`tests/test_correctness.cpp` poredi svaku tabelu sa `std::unordered_set` za sve kombinacije:
veličine n ∈ {1, 2, 3, 7, 64, 1000, 4096, 50000, 131071}, δ ∈ {0.5, …, 0.0001},
tri vrste ključeva (nasumični, uzastopni 0, 1, 2, …, i grupisani) i dva seed-a. Provjerava se:
svako ubacivanje do kapaciteta uspije, svaki ubačeni ključ se pronađe, nijedan neubačeni se
ne pronađe, ubacivanje preko kapaciteta bude odbijeno, te da je φ injekcija (Lema 1).

## Eksperimenti (`bench/benchmark.cpp`)

| CSV | Šta mjeri |
|---|---|
| `main.csv` | za svaku tabelu i δ: probanja pri ubacivanju, pretrazi (prosjek, „rep", maksimum), negativnim upitima, te vrijeme po operaciji |
| `curve.csv` | kako raste broj probanja dok se tabela puni do δ = 0,001 |
| `csweep.csv` | uticaj konstante c na elastic hashing |
| `hist.csv` | raspodjela broja probanja pri δ = 0,01 |

„Rep" su ključevi ubačeni posljednji (posljednjih ⌊δn/4⌋ ubacivanja), tj. dok je tabela
između 1 − 1,25δ i 1 − δ puna. To je naša aproksimacija „najgoreg slučaja" iz rada.

## Korištenje AI alata

Claude Opus 5.5 (Anthropic) korišten je za istraživanje teme, pisanje prve verzije koda,
testova i skripti za grafike. Kod su pregledali i testirali članovi tima.
