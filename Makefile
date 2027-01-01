CXX = c++
CXXFLAGS = -O2 -std=c++20 -Wno-unknown-pragmas
SOLVER = network_simplex/network_simplex_simple.h
GRAPH = network_simplex/full_bipartitegraph.h

block_int2: block_int2.cpp block_pool.hpp exact_initializer.hpp lct.hpp $(wildcard $(SOLVER) $(GRAPH)) | prepare
	$(CXX) $(CXXFLAGS) block_int2.cpp -o $@

.PHONY: prepare
prepare:
	@test -f $(SOLVER) && test -f $(GRAPH) || python3 tools/prepare.py --fetch
