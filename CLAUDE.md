# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

C++ programs that compute and search for primes and composites in the card game 素数大富豪 (prime daifugo, "pqk"). README, docs, comments and commit messages are in Japanese. Split with its history from `cpp_library`.

- `core/`: the header library
- `test/`: `test_max_prime.cpp` (test and benchmark), `test_search_composite.cpp`, `test_max_composite.cpp`, `test_max_composite_engine.cpp`, `max_prime_list.cpp` (reads 246 `hand expected` pairs from stdin; `test/data/max_prime_list.in`, expected output `.out`)
- `search/`: resumable parallel searches, sharing `common.h`. `search_composite.cpp` lists every composite of a hand (`work/composite/`); `max_composite.cpp` finds only the largest, by default for the full deck (`work/max_composite/`). `max_composite_work.cpp` writes `work_model.txt` there, an estimate of the leaves per digit count that `publish_progress.py` uses to forecast later digits
- `gpu/`: `max_composite_gpu.cu`, the CUDA engine for `max_composite --gpu` (built only with `-DPRIMEQK_CUDA=ON`; see `docs/max_composite_gpu.md`). Not yet run on a real GPU
- `docs/`: one `.md` per header
- `expanded_program/`: hand-copied single-file versions for Google Colab; not built by CMake and not updated with every header change
- `old/`: archive of earlier versions; do not edit
- `work/` (ignored by git): raw search output and checkpoints

## Build and run

Developed on WSL (Ubuntu, g++). Needs GMP and OpenMP (`sudo apt install build-essential cmake libgmp-dev`). From the repository root:

```
cmake -S . -B build
cmake --build build -j
./build/test_max_prime
./build/max_prime_list < test/data/max_prime_list.in
```

The default build type is Release. `-DPRIMEQK_CUDA=ON` (needs the CUDA Toolkit) also links the GPU engine into `max_composite` and `test_max_composite_engine`; `CMAKE_CUDA_ARCHITECTURES` defaults to `native`.

Each program with a `main` is one `add_primeqk_program(name source)` line in `CMakeLists.txt`.

## Tests

No test framework. The randomized comparison with brute force (`test_with_simple_solve`) in `test_max_prime.cpp` is off by default: set `SKIP_SMALL_TEST` to 0 to run it, and `SKIP_MIN_PRIME` to 0 to include `min_prime`. It prints mismatches but does not set a failing exit code. Its hands include `X` (up to 2, in hands of 5 cards or fewer) but never `0`.

Check `max_prime_list` against `test/data/max_prime_list.out` (the last line is the elapsed time). The expected values in the `.in` file are wrong for 24 hands (some are composite), so do not use them.

`./build/test_search_composite [seed] [hands]` compares `hand::pqkable` and `composite_search` with brute force, including hands with `X`, and exits with 1 on a mismatch. `./build/test_max_composite [seed] [hands]` compares `max_composite_search` with that enumeration. `./build/test_max_composite_engine [seed] [hands] [gpu]` compares `max_composite_search` with and without an engine (the CPU engine, or the GPU one with `gpu`), including deck-sized hands where the leaf pre-check is active.

## Architecture

**Headers depend on include order.** Only `head.h`, `max_composite_leaf.h` and `max_composite_engine.h` have include guards (the last two are standalone so that `gpu/max_composite_gpu.cu` can include them; `max_composite.h` includes them itself). Every entry point must:

1. include `head.h`
2. define the global `mt19937 engine`
3. include the others once each, in this order: `time.h`, `math.h`, `miller_rabin.h`, `pollard_rho.h`, `trial_divition.h`, `card.h`, `hand.h`, `max_prime.h`, `min_prime.h`, `search_composite.h`, `max_composite.h` (only if used; it uses OpenMP and the libstdc++ parallel sort, so not MSVC)

`engine` is shared by all threads: use it in parallel code only inside `#pragma omp critical(engine_access)`, and do not call `miller_rabin` there (it takes the same lock).

Functions are non-`inline`, so a program can have only one translation unit (the CUDA build adds `gpu/max_composite_gpu.cu`, which includes only the two standalone headers). `time.h` and `math.h` share names with system headers, so never add `core/` to the include path.

**Number type.** `head.h` selects `bigint` with `USE_GMP` / `USE_BOOST`. Use `bigint_to_int` for conversions.

**Cards and hands.** Cards are characters: `0`–`9`, `T J Q K` = 10–13, `X` = joker, `a`–`n` = a joker assigned 0–13. `hand` packs card counts into 4 bits each of a `uint64_t`.

**GPU engine.** `max_composite_leaf.h` holds the leaf check (`mcl::leaf`) and the per-task/per-p kernels as `PQK_HD` functions used by the engines (CUDA and the CPU engine); keep them free of the standard library. The CPU search keeps the same logic in its own `max_composite_search::scan` and `leaf` (sharing one function made the large-prime part ~4% slower), so change all three together. The CPU search's speed is sensitive to g++ inlining (purely additive code has moved it by 1–2% either way), so check a change to `max_composite.h` with a side-by-side timing against the previous commit. `max_composite_search::use_engine` hands the last-stage table ranges (`leaf_task`) and the large-prime ranges to a `max_composite_engine`; hits come back unordered and the search sorts them to check them in the same order as the CPU path. `max_composite_cpu_engine` runs the same functions with the same split on the CPU, to test without a GPU.

**Searches.** `max_prime` (OpenMP), `max_prime_sequential` and `min_prime` are best-first searches; `*_potential` bounds and `*_exist_candidate` prunes by divisibility. `composite_search` enumerates every composite a hand can play; its `const` methods take ranges, so the program in `search/` runs them in parallel and saves a checkpoint. `found.txt` must stay in deterministic order, because resuming truncates it to the length stored in `checkpoint.txt`. `max_composite_search` keeps numbers as `fixed_decimal` (base 10^9, 8 limbs, below 10^72); its `checkpoint.txt` positions are indices into its sorted tables, so a change must keep their contents and order (or bump the checkpoint format). From 18 digits, primes above 8 digits come from a prime bitmap and units are split by where each part's powers come from; the unit list depends on `lower`, which the program sets to the best at the start of the digit so that it stays the same on resume.

## Known issues

- `hand::play` increments `sz` where `discard` decrements it.
- `hand::way_to_play` is an unimplemented stub.
