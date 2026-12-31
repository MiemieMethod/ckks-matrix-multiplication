# GNU Make, Linux x86-64, GCC with OpenMP. Build products stay under build/.
CXX ?= g++
PYTHON ?= python3
ARCH ?= -march=native
KERNEL_FLAGS = -std=c++17 -O3 $(ARCH) -fopenmp -fno-fast-math -fno-unsafe-math-optimizations -Wall -Wextra
CHAIN_LIBS ?= -l:libmpfr.so.6 -l:libgmp.so.10
COMMON_LIBS = -ldl -lcrypto
PRIMARY = c3 mon_gl mon_stage mon_chain mon_lhj
SUPPORT = c1 park
INPUTS = $(shell find src supplementary extras -type f \( -name '*.cpp' -o -name '*.hpp' \) -print)
PREP = build/tree/.prepared

.PHONY: all primary supplementary unit smoke check tables verify theory
all: primary supplementary build/smoke
primary: $(addprefix build/,$(PRIMARY))
supplementary: $(addprefix build/,$(SUPPORT))
unit: build/unit
smoke: build/smoke
	$(PYTHON) -B scripts/smoke.py
verify:
	$(PYTHON) -B scripts/verify.py
tables:
	$(PYTHON) -B scripts/rebuild.py
theory:
	$(PYTHON) -B scripts/check_math.py
check: verify tables smoke

$(PREP): scripts/prepare.py scripts/sources.json $(INPUTS)
	$(PYTHON) -B scripts/prepare.py
	@touch "$@"

build/c3: ENTRY = c3/main.cpp
build/c1: ENTRY = c1/main.cpp
build/park: ENTRY = park/main.cpp
build/unit: ENTRY = c3/r2_unit_tests.cpp
build/smoke: $(PREP)
	cd build/tree && $(CXX) $(KERNEL_FLAGS) $(CPPFLAGS) -I. -Isource/c3/impl ../../extras/tests/smoke_main.cpp -o ../smoke $(LDFLAGS) $(COMMON_LIBS)
build/mon_gl: ENTRY = mon/gl/gl_pair.cpp
build/mon_stage: ENTRY = mon/stage/g3_stage.cpp
build/mon_chain: ENTRY = mon/chain/g3_chain.cpp
build/mon_lhj: ENTRY = mon/lhj/lhj_chain.cpp
build/c3 build/unit: IMPL = c3/impl
build/c1: IMPL = c1/impl
build/park: IMPL = park/impl
build/mon_gl build/mon_stage build/mon_chain build/mon_lhj: IMPL = mon/paper/code/impl
build/mon_chain build/mon_lhj: EXTRA = $(CHAIN_CPPFLAGS) $(CHAIN_LIBS)
$(addprefix build/,$(PRIMARY) $(SUPPORT) unit): $(PREP)
	cd build/tree && $(CXX) $(KERNEL_FLAGS) $(CPPFLAGS) -Isource/$(IMPL) source/$(ENTRY) $(EXTRA) -o ../$(@F) $(LDFLAGS) $(COMMON_LIBS)
