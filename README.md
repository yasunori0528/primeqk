# primeqk

素数大富豪で使う素数・合成数を計算、探索する C++ プログラムです。

| フォルダ | 内容 |
| :-- | :-- |
| `core/` | 計算コア（素数判定、素因数分解、手札、最大・最小素数、合成数探索） |
| `search/` | 探索プログラム（合成数の全列挙、最大の合成数） |
| `gpu/` | 最大の合成数の探索の GPU（CUDA）版の部分 |
| `test/` | テストとベンチマーク |
| `docs/` | 各ファイルの説明 |
| `expanded_program/` | Google Colab などで使う 1 ファイル版 |
| `old/` | 旧版（参照用） |

## ビルド

GMP と OpenMP が必要です。

WSL（Ubuntu）:

```
sudo apt install build-essential cmake libgmp-dev
cmake -S . -B build
cmake --build build -j
./build/test_max_prime
```

合成数の探索（途中保存・再開に対応。詳しくは [docs/search_composite.md](docs/search_composite.md)）:

```
./build/search_composite 123456789TJQK
```

山札全体で出せる最大の合成数の探索（詳しくは [docs/max_composite.md](docs/max_composite.md)）:

```
./build/max_composite
```

GPU（NVIDIA、CUDA Toolkit が必要）を使うときは、`cmake -S . -B build -DPRIMEQK_CUDA=ON` でビルドし、`./build/max_composite --gpu` で動かします（[docs/max_composite_gpu.md](docs/max_composite_gpu.md)）。

[cpp_library](https://github.com/yasunori0528/cpp_library) から履歴ごと分離したリポジトリです。
