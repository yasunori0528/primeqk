# primeqk

素数大富豪で使う素数・合成数を計算、探索する C++ プログラムです。

| フォルダ | 内容 |
| :-- | :-- |
| `core/` | 計算コア（素数判定、素因数分解、手札、最大・最小素数、合成数探索） |
| `test/` | テストとベンチマーク |
| `docs/` | 各ファイルの説明 |
| `expanded_program/` | Google Colab などで使う 1 ファイル版 |
| `old/` | 旧版（参照用） |

## ビルド

GMP と OpenMP が必要です。

Windows（GMP は `vcpkg install gmp:x64-windows` で入れる）:

```
cmake -S . -B build -DCMAKE_TOOLCHAIN_FILE=C:/Library/vcpkg/scripts/buildsystems/vcpkg.cmake
cmake --build build --config Release
build\Release\test_max_prime.exe
```

[cpp_library](https://github.com/yasunori0528/cpp_library) から履歴ごと分離したリポジトリです。
