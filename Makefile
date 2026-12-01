CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -march=native -Wall -Wextra -Iinclude
HEADERS  := $(wildcard include/*.hpp)

# Windows (MSYS2/MinGW): pokretanje sa `mingw32-make`.
#   - MinGW nema AddressSanitizer/UBSan, pa se testovi tamo prave bez njih.
#   - -static: .exe ne zavisi od MinGW DLL-ova (radi i kad C:\msys64\ucrt64\bin nije u PATH-u).
#   - `python3` je na Windowsu obično samo prečica na Microsoft Store, pa koristimo `python`.
ifeq ($(OS),Windows_NT)
    EXE     := .exe
    SANFLAGS :=
    LDFLAGS += -static
    PYTHON  ?= python
else
    EXE     :=
    SANFLAGS := -fsanitize=address,undefined
    PYTHON  ?= python3
endif

TEST  := build/test_correctness$(EXE)
BENCH := build/benchmark$(EXE)

# `mkdir build` (bez -p) radi i u sh i u cmd; poziva se samo ako folder ne postoji.
MKBUILD = $(if $(wildcard build),,mkdir build)

all: $(TEST) $(BENCH)

$(TEST): tests/test_correctness.cpp $(HEADERS)
	$(MKBUILD)
	$(CXX) $(CXXFLAGS) -g $(SANFLAGS) $< -o $@ $(LDFLAGS)

$(BENCH): bench/benchmark.cpp $(HEADERS)
	$(MKBUILD)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

test: $(TEST)
	$(TEST)

bench: $(BENCH)
	$(BENCH) --out results

quick: $(BENCH)
	$(BENCH) --quick --out results_quick
	$(PYTHON) scripts/plot.py results_quick plots_quick

plots:
	$(PYTHON) scripts/plot.py results plots

clean:
	$(PYTHON) -c "import shutil; shutil.rmtree('build', ignore_errors=True)"

.PHONY: all test bench quick plots clean
