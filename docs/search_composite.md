# search_composite

手札から出せる合成数を全探索します．

## Code

[search_composite.h](../core/search_composite.h)

[search/search_composite.cpp](../search/search_composite.cpp) (実行プログラム)

## Depends on

[math.h](../core/math.h)

[card.h](../core/card.h)

[hand.h](../core/hand.h)

[miller_rabin.h](../core/miller_rabin.h)

## 実行プログラム

```
./build/search_composite <手札> [素因数場の桁数の上限] [出力先フォルダ]
./build/search_composite 123456789TJQK
```

- 手札は `0`～`9`, `T`, `J`, `Q`, `K`, `X` で指定します．手札をすべて使う必要はありません．
- 出力先の既定値は，実行した場所の `work/composite/<手札>_d<桁数>` です．
- `found.txt` に，見つけた合成数を `91=7*13` の形で1行に1つ書きます．`X` をどのカードとして使ったかは出力しません．
- 約1分ごとに `checkpoint.txt` へ途中経過を保存します．Ctrl+C か `kill` で止めたときも保存します．
- 同じ引数で実行すると続きから再開します．`found.txt` の内容は，中断の有無やスレッド数によりません．

## search_composite

```cpp
void search_composite(hand h, int d)
```

`h` から出せる合成数のうち，素因数場が `d` 桁以下のものをすべて出力し，最後に最大のものと個数を出力します．

## composite_search

探索の範囲を分割して呼び出せる class です．

```cpp
composite_search search(h, d);
for(int i = 0; i < search.small_units(); i++) search.search_small(i, out);
search.search_large(search.large_begin(), search.large_end(), out);
```

合成数を見つけるたびに `out(const expression &c, const string &s)` を呼びます．`s` は `91=7*13` の形の文字列です．

- `search_small(unit, out)` : 小さい素数だけの積を調べます．
- `search_large(lo, hi, out)` : `lo` 以上 `hi` 未満の大きい素数を1つ使うものを調べます．

別々の範囲を複数のスレッドから同時に呼べます．

## テスト

`./build/test_search_composite [シード] [手札の数]` で，小さい手札 (`X` を含む) について総当たりと比較します．不一致があると終了コードが `1` になります．
