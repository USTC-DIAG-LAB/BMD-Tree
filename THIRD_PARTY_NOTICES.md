# Third-party notices

The [MIT license](LICENSE) covers the BMD Tree project contributions. It does not grant rights to external dependencies. Preserve the copyright and permission notices when redistributing source or substantial portions of it.

## DynamicOptimalTransport

Xiaoyang Xu and Hu Ding, [A Novel Skip Orthogonal List for Dynamic Optimal Transport Problem](https://doi.org/10.1609/aaai.v38i18.30073), AAAI 2024.

- [Source snapshot](https://github.com/xyxu2033/DynamicOptimalTransport/tree/38e77375cd857a8a30ed0c145fcf1619d135a510) and [upstream license](https://github.com/xyxu2033/DynamicOptimalTransport/blob/38e77375cd857a8a30ed0c145fcf1619d135a510/LICENSE).
- Copyright (c) 2023 Xiaoyang Xu. The complete [MIT notice](licenses/Xiaoyang-Xu-MIT.txt) is included unchanged.
- `lct.hpp` corresponds to upstream `include/lct.hpp` with six comment lines omitted. This project also builds on the dynamic network simplex approach and the use of link-cut trees and Euler tours in that work. The same attribution covers any adapted portions in `block_int2.cpp`. The BMD Tree replaces the skip orthogonal list for reduced-cost maintenance.
- The upstream [submodule declaration](https://github.com/xyxu2033/DynamicOptimalTransport/blob/38e77375cd857a8a30ed0c145fcf1619d135a510/.gitmodules) points to the separate network simplex project below. This package does not include the upstream Python bindings, pybind11 or Python Optimal Transport (POT).

## External network simplex implementation

Nicolas Bonneel, [Fast Network Simplex for Optimal Transport](https://github.com/nbonneel/network_simplex/tree/a570b4f44ba0af58783ab977ae9691489a382955), commit `a570b4f44ba0af58783ab977ae9691489a382955`. This is the revision pinned by Xu's repository. It is used for static initialization.

| Locally generated file | Relationship to the pinned release |
| --- | --- |
| `network_simplex/full_bipartitegraph.h` | Byte-identical to upstream. |
| `network_simplex/network_simplex_simple.h` | Local changes include serial operation without OpenMP, integer pricing, bulk loading, endpoint ordering, basis extraction and scanning for initial arcs. |

The two external headers are **excluded from the source distribution**. The preparation tool contains BMD-specific edits and verifies both the input and output files. It retains the original notices. The pinned repository contains no top-level license file. Its headers identify the original LEMON notice separately from Bonneel's adaptations. The [licensing question](https://github.com/nbonneel/network_simplex/issues/2) was open when checked. We have not confirmed a license covering all those adaptations. Obtain the requisite rights for your intended use before preparing the dependency or redistributing a combined work, including compiled binaries. Download availability does not resolve these rights.

## LEMON

Bonneel credits [LEMON 1.3.1](https://github.com/nbonneel/network_simplex/blob/a570b4f44ba0af58783ab977ae9691489a382955/README.md), specifically the work underlying `full_graph.h` and `network_simplex.h`. Both headers retain the original notice crediting the Egervary Research Group on Combinatorial Optimization (EGRES), copyright (C) 2003–2010.

The [LEMON distribution license](licenses/LEMON-1.3.1.txt) is preserved from a [1.3.1 source mirror](https://github.com/hjwdzh/QuadriFlow/blob/master/3rd/lemon-1.3.1/LICENSE). It specifies its scope for code without an explicit copyright notice. The [Boost Software License 1.0](licenses/BSL-1.0.txt) is also included from [Boost](https://www.boost.org/LICENSE_1_0.txt). Keep the specific notices in both headers. These materials do not establish the terms of later third-party adaptations.

## Academic credit

Bonneel asks users of his code in publications to acknowledge LEMON and cite Nicolas Bonneel, Michiel van de Panne, Sylvain Paris and Wolfgang Heidrich, *Displacement Interpolation Using Lagrangian Mass Transport*, ACM Transactions on Graphics 30(6), 2011. See the [upstream request](https://github.com/nbonneel/network_simplex/blob/a570b4f44ba0af58783ab977ae9691489a382955/README.md).
