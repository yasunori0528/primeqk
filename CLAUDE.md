# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

C++ programs that compute and search for primes and composites in the card game 素数大富豪 (prime daifugo, "pqk"). README, docs, comments and commit messages are in Japanese. Split with its history from `cpp_library`.

- `core/`: the header library
- `test/`: `test_max_prime.cpp` (test and benchmark), `max_prime_list.cpp` (reads 246 `hand expected` pairs from stdin; `test/data/max_prime_list.in`, expected output `.out`)
- `docs/`: one `.md` per header
- `expanded_program/`: hand-copied single-file versions for Google Colab; not built by CMake and not updated with every header change
- `old/`: archive of earlier versions; do not edit
- `work/` (ignored by git): raw search output and checkpoints

## Build and run

Needs GMP (`vcpkg install gmp:x64-windows`) and OpenMP. From the repository root:

```
cmake -S . -B build -DCMAKE_TOOLCHAIN_FILE=C:/Library/vcpkg/scripts/buildsystems/vcpkg.cmake
cmake --build build --config Release
```

Each program with a `main` is one `add_primeqk_program(name source)` line in `CMakeLists.txt`.

Windows Smart App Control, when on, blocks the unsigned executables ("Application Control policy has blocked this file"). Do not try to get around it; ask the user.

## Tests

No test framework. The randomized comparison with brute force (`test_with_simple_solve`) in `test_max_prime.cpp` is off by default: set `SKIP_SMALL_TEST` to 0 to run it, and `SKIP_MIN_PRIME` to 0 to include `min_prime`. It prints mismatches but does not set a failing exit code. Its hands only use cards 1–13, never `X` or `0`.

## Architecture

**Headers depend on include order.** Only `head.h` has an include guard. Every entry point must:

1. include `head.h`
2. define the global `mt19937 engine`
3. include the others once each, in this order: `time.h`, `math.h`, `miller_rabin.h`, `pollard_rho.h`, `trial_divition.h`, `card.h`, `hand.h`, `max_prime.h`, `min_prime.h`, `search_composite.h`

Functions are non-`inline`, so a program can have only one translation unit. `time.h` and `math.h` share names with system headers, so never add `core/` to the include path.

**Number type.** `head.h` selects `bigint` with `USE_GMP` / `USE_BOOST`. Use `bigint_to_int` for conversions.

**Cards and hands.** Cards are characters: `0`–`9`, `T J Q K` = 10–13, `X` = joker, `a`–`n` = a joker assigned 0–13. `hand` packs card counts into 4 bits each of a `uint64_t`.

**Searches.** `max_prime` (OpenMP), `max_prime_sequential` and `min_prime` are best-first searches; `*_potential` bounds and `*_exist_candidate` prunes by divisibility. `search_composite` prints every composite a hand can play; it has no checkpoint or resume yet.

## Known issues

- `max_prime` gives wrong results for hands containing `X`.
- `max_prime` may return a prime that is not the largest (found by reading the code, not reproduced): once a thread sets `found`, others exit even if larger candidates remain. Use `max_prime_sequential` as the reference.
- `max_prime` has no return statement for when no prime is found.
- `hand::play` increments `sz` where `discard` decrements it.
- `hand::way_to_play` is an unimplemented stub.
