# BMD Tree for Dynamic Optimal Transport

Source code for *Beating the Worst-Case O(n²) Per-Iteration Update Time: A Novel Dynamic Network Simplex Method for Optimal Transport*.

## Build

Use GCC or Clang with C++20 support, Make, Python 3 and curl. The first build downloads the [network simplex dependency](THIRD_PARTY_NOTICES.md) from GitHub and applies our optimizations locally.

```sh
make
```

## Run

```sh
./block_int2 < input.txt
```

The first line contains `n m d`, the numbers of sources and targets and the dimension. Each of the next `n + m` lines gives a point's `d` integer coordinates and nonnegative integer mass, sources first. Both sides must have equal total mass. The solver uses Manhattan distance.

For initialization alone, run `./block_int2 --init-only < input.txt`. The initial cost is reported on standard error.

For a dynamic run, append the following operations in order. All indices start at zero.

- **100 position modifications** — `side i x1 ... xd`. Use 1 for sources and 0 for targets. Index `i` is local to that side.
- **300 weight modifications** — `side i j amount`. Use 0 for sources and 1 for targets. Transfer available mass from point `i` to a distinct point `j` on the same side. Source indices start at 0 and target indices at `n`.

The program reports update times and iteration counts, along with the optimal cost after each weight modification.

## Acknowledgments

We thank [Xu and Ding](https://github.com/xyxu2033/DynamicOptimalTransport) for their dynamic optimal transport implementation and Nicolas Bonneel and the LEMON team for the network simplex solver. See the [MIT license](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES.md).
