# Lines use zero-based, half-open offsets in the pinned version.
EDITS = [
    (56, 56, b"""#ifdef _OPENMP
"""),
    (57, 57, b"""#else
inline int omp_get_max_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
#endif
"""),
    (466, 466, b"""                // Integer, single-thread pricing. Scan consecutive ranges and
                // keep the original first minimum and restart position. No
                // temporary vectors, floating-point tolerance or per-arc wrap.
                if constexpr (std::numeric_limits<Cost>::is_integer) {
                    if (omp_get_max_threads() == 1) {
                        ArcsType pos = _next_arc, left = _search_arc_num;
                        while (left > 0) {
                            ArcsType count = std::min(_block_size, left);
                            left -= count;
                            Cost best = 0;
                            while (count > 0) {
                                const ArcsType stop = std::min(pos + count, _search_arc_num);
                                count -= stop - pos;
                                for (ArcsType e = pos; e < stop; ++e) {
                                    const Cost rc = _state[e] * (_cost[e] + _pi[_source[e]] - _pi[_target[e]]);
                                    if (rc < best) { best = rc; _in_arc = e; }
                                }
                                pos = stop == _search_arc_num ? 0 : stop;
                            }
                            if (best < 0) {
                                _next_arc = pos == 0 ? _search_arc_num - 1 : pos - 1;
                                return true;
                            }
                        }
                        return false;
                    }
                }

"""),
    (755, 755, b"""        // Bulk load costs by original node IDs without scattered writes.
        template<class ReadCost>
        void loadBipartiteCosts(ReadCost read) {
            for (ArcsType e=0; e<_arc_num; ++e)
                _cost[e] = read(_node_id(_source[e]), _node_id(_target[e]));
        }

"""),
    (896, 902, b"""                // Write endpoints in solver order. Invert sequence() by
                // walking the ragged transpose row by row. The first
                // num_big_subsequences columns have one extra entry.
                const ArcsType stride = _arc_num / k;
                for (ArcsType base = 0, row = 0; base < _arc_num; base += k, ++row) {
                    const ArcsType width = std::min(k, _arc_num - base);
                    for (ArcsType col = 0; col < width; ++col) {
                        const Arc a = _arc_num - 1 - row - col * stride
                                    - std::min(col, num_big_subsequences);
                        _source[base+col] = _node_id(_graph.source(a));
                        _target[base+col] = _node_id(_graph.target(a));
                    }
                }
"""),
    (1025, 1025, b"""			}
		}

		// Export real basis arcs only; artificial-root arcs are excluded.
		template <typename Visitor>
		void visitBasis(Visitor visitor) const {
			for (int u = 0; u < _node_num; ++u) {
				ArcsType e = _pred[u];
				if (e >= 0 && e < _arc_num)
					visitor(_node_num - _source[e] - 1,
					        _node_num - _target[e] - 1, Value(_flow[e]));
"""),
    (1448, 1466, b"""					// The full graph numbers targets last, so the reversed
                    // internal IDs are dense in [0, _graph._n2). A linear
                    // pass avoids a strided matrix walk per target. On ties
                    // firstIn() prefers the largest original source ID.
                    ArcVector winner(_node_num, INVALID);
                    for (ArcsType e=0; e<_arc_num; ++e) {
                        auto& w = winner[_target[e]];
                        if (w == INVALID || _cost[e] < _cost[w] ||
                            (_cost[e] == _cost[w] && _source[e] < _source[w]))
                            w = e;
                    }
                    for (Node v : demand_nodes)
                        arc_vector.push_back(winner[_node_id(v)]);
                    arc_vector.erase(std::remove(arc_vector.begin(), arc_vector.end(), INVALID), arc_vector.end());
"""),
]
