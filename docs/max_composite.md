# max_composite

手札から出せる最大の合成数を探します．山札全体 (54枚，72桁) のような大きい手札も扱えます (73桁まで)．
出せる合成数をすべて列挙したいときは [search_composite](search_composite.md) を使います．

## Code

[max_composite.h](../core/max_composite.h)

[search/max_composite.cpp](../search/max_composite.cpp) (実行プログラム)

## Depends on

[card.h](../core/card.h)

[hand.h](../core/hand.h)

[search_composite.h](../core/search_composite.h)

表の構築に OpenMP と g++ (libstdc++) の並列ソートを使うので，MSVC ではビルドできません．

## 実行プログラム

```
./build/max_composite [手札] [出力先フォルダ]
./build/max_composite                  # 山札全体
./build/max_composite 123456789TJQK
```

- 出力先の既定値は，実行した場所の `work/max_composite/<手札>` (山札全体は `work/max_composite/deck`) です．
- `best.txt` に最大値の更新履歴を書きます．最後の行が今の最大です．行の先頭は素因数場の桁数です．
- `digits.txt` に，素因数場の桁数ごとの開始・終了時刻，探索時間，見積もり，進捗を書きます．見積もりは，全体から選んだ一部を実際に調べて時間を測ったものです．
- 約1分ごとに `checkpoint.txt` へ途中経過を保存します．Ctrl+C か `kill` で止めたときも保存し，同じ引数で実行すると続きから再開します．

## 進捗をオンラインで見る

[search/publish_progress.py](../search/publish_progress.py) は，途中経過を GitHub Gist に1時間ごとに載せます (`--interval 分` で変更できます)．`gh` コマンドでのログインが必要です．
探索の出力ファイルを読むだけなので，探索の実行中に起動や停止をしてもかまいません．

最初に1回だけ，Gist を作ります．URL が表示されます (`checkpoint.txt` が必要なので，探索を一度始めたあとに実行します)．

```
python3 search/publish_progress.py --dry-run         # 投稿せずに内容を確認
python3 search/publish_progress.py --create --once   # Gist を作る
```

以後は次のコマンドで，探索と Gist の更新がまとめて動きます．端末を閉じても動き続けます．

```
nohup setsid search/run_max_composite.sh > /dev/null 2>&1 &   # 開始・再開
pkill -x max_composite                                        # 保存して停止．Gist も「停止中」になる
```

- 山札全体以外のときは，`publish_progress.py` に出力先フォルダを，`run_max_composite.sh` に手札と出力先フォルダを渡します．
- 再開に必要な `checkpoint.txt` と `digits.txt` も，`restore_checkpoint.txt`，`restore_digits.txt` という名前で一緒に載せます．出力先のファイルを失ったときは，これを `restore_` を除いた名前で出力先フォルダに置くと，最後に Gist を更新した時点から再開できます．`gist_id.txt` に Gist の ID (URL の末尾) を書いておくと，同じ Gist の更新を続けます．
- Gist は，URL を知っている人なら誰でも見られます．
- `run_max_composite.sh` は探索の出力を出力先フォルダの `log.txt` に追記します．これがあると，現在の位置を詳しく表示します．
- 桁ごとの探索時間，今の桁の進捗と終了予定，今後の桁の粗い予想も載せます．終了予定は，止めずに動かし続けた場合のものです．
- 状態は，探索のプロセスが実行中かどうかで判定します．PC が止まると更新も止まります．「このページの更新」の時刻で判断してください．

## 探索の方法

素因数場の桁数 $d$ を $2$ から順に増やします．手札が $D$ 桁なら，素因数場が $d$ 桁の合成数は $10^{D-d}$ 未満です．
見つかった最大値が $10^{D-d}$ 以上になれば，それ以降の $d$ を調べる必要はなく，全体での最大だと確定します．

それぞれの $d$ では，「今の最大値より大きく $10^{D-d}$ 未満」になる組み合わせだけを調べます．

- `search_small` : $d/2$ 桁以下の素数だけの積．素因数場の桁数の分け方 (unit) ごとに調べ，計算量の多い unit は `small_width` の幅に細かく分けて，途中でも保存できるようにします
- `search_large` : $d/2+1$ 桁以上の素数を1つだけ使うもの

候補ごとに，数字の枚数による判定，素数判定，`hand::pqkable` による正確な判定の順にふるい落とします．

- 数は 10^9 進の固定長整数 `fixed_decimal` (32bit × 8，$10^{72}$ 未満) で持ちます．10進の数字を割り算なしで取り出せます．
- 候補のほとんどは数字の枚数の判定で落ちるので，安く求まる下位18桁 (積の 10^9 進の下の2つ) と上位12桁 (double の近似値から) で先に判定し，通ったものだけ残りの桁を下から計算します．近似値の誤差で上位の桁や桁数が変わりうるときは，上位の桁を使いません．
- 大きい素数 $p$ の冪 $p^a$ は，ふだんは下位18桁だけを計算し，全桁は先の判定を通ったときだけ計算します．
- 表 (`terms`，`rests`) は，素数を篩で求め，スレッドごとに作ってから並べ替えます．並べ替えの順は値と文字列で決まるので，表の中身はスレッド数によりません．表示用の文字列は表ごとに1つの文字列にまとめて持ちます．

$d$ は19までです．山札全体では $d$ が1増えるごとに時間が約10倍になるので，全体での最大の確定までは現実的には終わりません．
その場合にわかるのは「素因数場が $d$ 桁以下での最大」です．

## テスト

`./build/test_max_composite [シード] [手札の数]` で，全列挙した結果と，すべての $d$ について比較します．不一致があると終了コードが `1` になります．
