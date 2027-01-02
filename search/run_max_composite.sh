#!/bin/bash
# 最大の合成数の探索と，進捗の Gist への更新をまとめて動かす
#
# 使い方: search/run_max_composite.sh [手札 出力先フォルダ]   (省略すると山札全体)
#   MAX_COMPOSITE_OPTIONS に max_composite のオプションを入れると渡す (例: MAX_COMPOSITE_OPTIONS=--gpu)
#
# 出力先に gist_id.txt があるときだけ Gist を更新する (publish_progress.py --create で作る)．
# 探索の出力は log.txt，更新の記録は publish.log に追記する．
# Ctrl+C か kill で止めると，探索の途中経過を保存し，Gist を「停止中」にして終わる．
cd "$(dirname "$0")/.." || exit 1

case $# in
	0) set -- deck work/max_composite/deck ;;
	2) ;;
	*) echo "使い方: $0 [手札 出力先フォルダ]" >&2; exit 1 ;;
esac
dir=$2
mkdir -p "$dir" || exit 1

publish() {
	python3 search/publish_progress.py "$dir" "$@" >> "$dir/publish.log" 2>&1
}

./build/max_composite $MAX_COMPOSITE_OPTIONS "$1" "$dir" >> "$dir/log.txt" 2>&1 &
search=$!
trap 'kill -TERM $search 2>/dev/null' INT TERM HUP

publisher=
if [ -f "$dir/gist_id.txt" ]; then
	sleep 5 # 探索が checkpoint.txt を書き直すのを待つ
	if kill -0 $search 2>/dev/null; then
		python3 search/publish_progress.py "$dir" >> "$dir/publish.log" 2>&1 &
		publisher=$!
	fi
else
	echo "$dir/gist_id.txt がないので，Gist は更新しません"
fi

# シグナルを受けると wait が途中で戻るので，探索が終わるまで繰り返す
while kill -0 $search 2>/dev/null; do wait $search; done
wait $search
code=$?

[ -n "$publisher" ] && kill $publisher 2>/dev/null
if [ $code -ne 0 ] && [ $code -ne 130 ]; then
	echo "探索が異常終了しました (終了コード $code)" >&2
	tail -n 1 "$dir/log.txt" >&2
elif [ -f "$dir/gist_id.txt" ]; then
	publish --once --stopped
fi
exit $code
