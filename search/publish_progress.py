#!/usr/bin/env python3
"""max_composite の進捗を GitHub Gist に定期的に載せる (gh コマンドでのログインが必要)

使い方: publish_progress.py [出力先フォルダ] [--create] [--interval 分] [--once] [--stopped] [--dry-run]
  --create    Gist (URL を知っている人だけが見られる secret) を作る．最初の1回だけ付ける
  --interval  更新の間隔 [分] (既定値 60)
  --once      1回だけ更新して終わる
  --stopped   探索が止まっているものとして表示する
  --dry-run   投稿せずに内容を表示する

探索の出力先にある checkpoint.txt と log.txt (あれば) を読むだけなので，探索の実行中に起動・停止してよい．
出力先に work_model.txt (search/max_composite_work で作る) があれば，今後の桁の予想に使う．
再開に必要な checkpoint.txt と digits.txt も，restore_ を付けた名前でバックアップとして載せる．
Gist の ID は出力先の gist_id.txt に保存する．探索が完了したら，それを載せて終わる．
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path

FILE_NAME = "max_composite.md"
# 再開に必要なファイルのバックアップ．Gist はファイル名順に並ぶので，進捗より後ろになる名前にする
BACKUP_PREFIX = "restore_"
BACKUP_FILES = ("checkpoint.txt", "digits.txt")
STALE_SECONDS = 30 * 60  # 探索の実行中かを調べられない環境では，checkpoint.txt がこれより古ければ停止中とみなす
MODEL_FILE = "work_model.txt"  # 素因数場の桁数ごとの，調べる組み合わせの数の見積もり (search/max_composite_work.cpp)


YEAR = 365 * 86400
MAX_PROGRAM_DIGITS = 21  # 探索プログラムが調べられる素因数場の桁数の上限
RUN_START_TOLERANCE = 600  # log.txt の時刻は 0.1時間 (6分) 単位なので，起動した時点をこれだけ早めにみなす


def format_years(y):
    """年数 (整数) を表す文字列．大きすぎるものは指数で書く"""
    return f"{y:,}" if y < 10 ** 8 else f"{y:.2e}".replace("e+", "×10^")


def format_time(seconds):
    if seconds >= YEAR:
        y = int(seconds // YEAR)
        return f"{format_years(y)}年" + (f"{int(seconds % YEAR) // 86400}日" if y < 100 else "")
    m = int(seconds) // 60
    d, h, m = m // 1440, m // 60 % 24, m % 60
    return (f"{d}日" if d else "") + (f"{h}時間" if d or h else "") + f"{m}分"


def format_date(t):
    return time.strftime("%Y-%m-%d %H:%M %Z", time.localtime(t))


def read_digits(directory):
    """digits.txt (形式は search/max_composite.cpp の digit_record) を {桁数: 記録} で返す"""
    try:
        lines = (directory / "digits.txt").read_text().splitlines()
    except OSError:
        return {}
    keys = ("start", "end", "start_sec", "end_sec", "estimate", "done")
    return {int(f[0]): dict(zip(keys, map(float, f[1:]))) for f in map(str.split, lines)}


def read_work_model(directory, cards):
    """work_model.txt を (1桁あたりのビンの数, {素因数場の桁数: (最初のビン, [ビンごとの個数])}) で返す．
    ないか，別の手札のものなら None"""
    try:
        lines = (directory / MODEL_FILE).read_text().splitlines()
        head = lines[0].split()
        if head != ["primeqk-max-composite-work-1", cards]:
            return None
        bins = {}
        for f in map(str.split, lines[2:]):
            bins[int(f[0])] = (int(f[1]), list(map(float, f[3:3 + int(f[2])])))
        return int(lines[1]), bins
    except (OSError, IndexError, ValueError):
        return None


def model_leaves(model, d, lo, hi):
    """素因数場が d 桁で，値の log10 が [lo, hi) にある組み合わせの数の見積もり (d の見積もりがなければ None)"""
    per_digit, bins = model
    if d not in bins:
        return None
    first, counts = bins[d]
    total = 0.0
    for i, c in enumerate(counts):
        b = first + i
        overlap = min((b + 1) / per_digit, hi) - max(b / per_digit, lo)
        if overlap > 0:
            total += c * overlap * per_digit
    return total


def format_eta(t):
    """終了予定．日時で表せないほど先なら年だけ書く"""
    try:
        return format_date(t)
    except (OverflowError, ValueError, OSError):
        return format_years(int(1970 + t / (365.2425 * 86400))) + "年"


def render_digits(digits, d, last, seconds, running, finished, run_start=None, leaves=None):
    """桁ごとの記録，今の桁の進捗，今後の予想を Markdown の行のリストで返す．
    last は，これ以上大きい合成数が見つからなかった場合に，今の最大が全体での最大だと確定するまでに調べる桁．
    run_start は，探索を今回起動した時点の探索時間の合計 [秒] (不明なら None)．
    leaves(k) は，素因数場が k 桁で今の最大より大きい組み合わせの数の見積もり (なければ None)"""
    out = ["", "## 桁ごとの探索時間", "", "| 素因数場 | 開始 | 終了 | 探索時間 |", "| --: | :-- | :-- | --: |"]
    known = [k for k in sorted(digits) if k < d and digits[k]["end"] > 0]
    first = known[0] if known else d
    if first > 2:
        sec = digits[first]["start_sec"] if first in digits else -1
        out.append(f"| {first - 1}桁以下 | 記録なし | 記録なし | {'計' + format_time(sec) if sec >= 0 else '不明'} |")
    for k in known:
        r = digits[k]
        start = format_date(r["start"]) if r["start"] > 0 else "不明"
        used = format_time(r["end_sec"] - r["start_sec"]) if r["start_sec"] >= 0 else "不明"
        out.append(f"| {k}桁 | {start} | {format_date(r['end'])} | {used} |")
    if finished:
        return out

    r = digits.get(d)
    out += ["", f"## 探索中の桁 ({d}桁)", ""]
    if r is None:
        return out + ["- 記録なし"]
    out.append(f"- 開始: {format_date(r['start']) if r['start'] > 0 else '不明'}")
    used = seconds - r["start_sec"] if r["start_sec"] >= 0 else None
    out.append(f"- 経過時間 (停止中を除く): {format_time(used) if used is not None else '不明'}")
    if r["estimate"] <= 0:
        return out + ["- 進捗・終了予定: 計算中"]

    # ある程度進んだら，見積もりより実際の速さを信用する．
    # ただし，この桁の途中で再開したときは，前の起動とプログラムの速さが違いうるので，再開時に測り直した見積もりを使う
    # 1桁ごとの倍率は，前の桁の実績と同じく，経過時間から求めた速さで比べる
    started_in_run = run_start is None or r["start_sec"] >= run_start - RUN_START_TOLERANCE
    pace = used / r["done"] if used and r["done"] >= 0.1 else r["estimate"]
    total = pace if started_in_run else r["estimate"]
    rest = total * (1 - r["done"])
    end = time.time() + rest
    out += [f"- 進捗: {r['done'] * 100:.1f}%",
            f"- 残り時間: {format_time(rest)}",
            f"- 終了予定: {format_eta(end) if running else '停止中のため未定'}"]

    if last <= d:
        return out
    need = f"これ以上大きい合成数が見つからなかった場合，今の最大が全体での最大だと確定するには，素因数場が{last}桁まで調べる必要があります．"
    base = leaves(d) if leaves else None
    prev = digits.get(d - 1)
    if base:
        # 探索時間は調べる組み合わせの数にほぼ比例するので，今の桁の速さ (今のプログラムのもの) のまま組み合わせの数で延ばす．
        # 前の桁の実績は使わない (前の桁と今の桁でプログラムが違うと，その速さの違いを毎桁掛けてしまう)
        out += ["", "## 今後の予想", "",
                need + f"{d}桁の今の速さ (調べる組み合わせ1つあたりの時間) のまま，調べる組み合わせの数を見積もり ({MODEL_FILE}) で延ばした予想です．", "",
                "| 素因数場 | 前の桁との比 | 予想探索時間 | 終了予定 |", "| --: | --: | --: | :-- |"]
        t_prev, shown = total, d
        for k in range(d + 1, last + 1):
            n = leaves(k)
            if n is None:
                break
            t = total * n / base
            end += t
            ratio = f"{t / t_prev:.1f}倍" if t_prev > 0 else "-"  # 小さい手札では，見積もりが0の桁が続くことがある
            out.append(f"| {k}桁 | {ratio} | {format_time(t)} | {format_eta(end) if running else '停止中のため未定'} |")
            t_prev, shown = t, k
        if shown < last:
            out += ["", f"{shown + 1}桁以上は，組み合わせの数の見積もりがないので載せていません．"]
    elif prev is not None and prev["start_sec"] >= 0 and prev["end_sec"] - prev["start_sec"] >= 60:
        ratio = pace / (prev["end_sec"] - prev["start_sec"])
        out += ["", "## 今後の予想", "",
                need + f"1桁増えるごとに {ratio:.1f}倍 ({d - 1}桁の実績と{d}桁の予想の比) になるとした粗い予想です．"
                f"2つの桁を別のプログラムで調べたときは，その速さの違いも毎桁掛かります ({MODEL_FILE} があれば，それを使って予想します)．", "",
                "| 素因数場 | 予想探索時間 | 終了予定 |", "| --: | --: | :-- |"]
        for k in range(d + 1, last + 1):
            total *= ratio
            end += total
            out.append(f"| {k}桁 | {format_time(total)} | {format_eta(end) if running else '停止中のため未定'} |")
    else:
        return out
    if last > MAX_PROGRAM_DIGITS:
        out += ["", f"今の探索プログラムは{MAX_PROGRAM_DIGITS}桁までしか調べられないので，{MAX_PROGRAM_DIGITS + 1}桁以上は仮に調べた場合の予想です．"]
    return out


def current_phase(directory, d):
    """log.txt の最後の進捗のうち，調べている桁数のもの"""
    try:
        lines = (directory / "log.txt").read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    for line in reversed(lines):
        m = re.fullmatch(r"\[.*?\] 素因数場 (\d+)桁: (.*\d+/\d+)", line)
        if m:
            return m[2] if int(m[1]) == d else None
    return None


def run_start_seconds(directory, seconds):
    """log.txt から，探索を最後に起動した時点の探索時間の合計 [秒] を読む (わからなければ None)．
    起動すると「手札 ...」の行を書き，その後の最初の「[... 時間] ...」の行の時刻が，起動した時点の探索時間の合計になる．
    起動直後でまだその行がなければ，起動時に保存した checkpoint.txt の探索時間の合計 seconds を返す"""
    try:
        lines = (directory / "log.txt").read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    starts = [i for i, line in enumerate(lines) if line.startswith("手札 ")]
    if not starts:
        return None
    for line in lines[starts[-1] + 1:]:
        m = re.match(r"\[([\d.]+)(秒|分|時間)\]", line)
        if m:
            return float(m[1]) * {"秒": 1, "分": 60, "時間": 3600}[m[2]]
    return seconds


def is_running(directory, saved):
    """探索が実行中か．探索は実行中ずっと lock をロックしている．
    ロックを試すと探索の起動を邪魔しうるので，/proc/locks を読んで調べる"""
    try:
        inode = os.stat(directory / "lock").st_ino
        locks = Path("/proc/locks").read_text().splitlines()
    except OSError:
        return time.time() - saved <= STALE_SECONDS
    # 例: "1: FLOCK  ADVISORY  WRITE 389 08:20:12345 0 EOF"
    return any(f[1] == "FLOCK" and f[5].split(":")[-1] == str(inode)
               for f in map(str.split, locks) if len(f) >= 6)


def render(directory, stopped=False):
    """(Markdown，探索が完了したか) を返す"""
    path = directory / "checkpoint.txt"
    saved = path.stat().st_mtime
    lines = path.read_text(encoding="utf-8").splitlines()
    version, cards = lines[0].split()
    if version not in ("primeqk-max-composite-1", "primeqk-max-composite-2", "primeqk-max-composite-3"):
        raise ValueError(f"{path} の形式に対応していません")
    d, unit, pos, seconds, n = lines[1].split()
    d = int(d)
    records = [line.split() for line in lines[2:2 + int(n)]]

    digits = sum(2 if c in "TJQKX" else 1 for c in cards)
    best = records[-1][1] if records else None
    finished = d >= digits or (best is not None and int(best.split("=")[0]) >= 10 ** (digits - d))
    if finished:
        state = "完了 (全体での最大が確定)"
    elif stopped or not is_running(directory, saved):
        state = "停止中"
    else:
        state = "探索中"

    out = [
        "# 最大素数大富豪合成数探索",
        "",
        f"- 状態: **{state}**",
        f"- 手札: `{cards}` ({digits}桁)",
        f"- 素因数場: {d - 1}桁以下は完了" + ("" if finished else f"，{d}桁を探索中"),
    ]
    if not finished:
        phase = current_phase(directory, d) or f"区分 {unit}，位置 {pos}"
        out.append(f"- 現在の位置: {phase}")
    out += [
        f"- 探索時間の合計: {format_time(float(seconds))}",
        f"- 探索の最終保存: {format_date(saved)}",
        f"- このページの更新: {format_date(time.time())}",
        "",
        "## 今の最大" if not finished else "## 最大",
        "",
        "```",
        best or "なし",
        "```",
    ]
    # 今の最大のままなら，素因数場がこの桁数まで調べると確定する
    last = digits - len(best.split("=")[0]) if best else digits - 1
    model = read_work_model(directory, cards)
    best_log = math.log10(int(best.split("=")[0])) if best else 0
    leaves = (lambda k: model_leaves(model, k, best_log, digits - k)) if model else None
    out += render_digits(read_digits(directory), d, last, float(seconds), state == "探索中", finished,
                         run_start_seconds(directory, float(seconds)), leaves)
    out += [
        "",
        "## 更新履歴",
        "",
        "| 素因数場 | 合成数の桁数 | 合成数 |",
        "| --: | --: | :-- |",
    ]
    for r, c in reversed(records):
        out.append(f"| {r} | {len(c.split('=')[0])} | `{c}` |")
    return "\n".join(out) + "\n", finished


def gist_files(directory, text):
    """Gist に載せるファイル (進捗とバックアップ)"""
    files = {FILE_NAME: {"content": text}}
    for name in BACKUP_FILES:
        path = directory / name
        content = path.read_text(encoding="utf-8") if path.exists() else ""
        if content.strip():  # 空のファイルは載せられない
            files[BACKUP_PREFIX + name] = {"content": content}
    return files


def call_api(method, endpoint, body):
    r = subprocess.run(["gh", "api", "-X", method, endpoint, "--input", "-"],
                       input=json.dumps(body), capture_output=True, text=True, timeout=60)
    if r.returncode != 0:
        raise RuntimeError(r.stderr.strip())
    return json.loads(r.stdout)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("directory", nargs="?", type=Path, default=Path("work/max_composite/deck"))
    p.add_argument("--create", action="store_true")
    p.add_argument("--interval", type=float, default=60)
    p.add_argument("--once", action="store_true")
    p.add_argument("--stopped", action="store_true")
    p.add_argument("--dry-run", action="store_true")
    a = p.parse_args()
    if a.interval < 1:
        p.error("--interval は1分以上にしてください")

    text, finished = render(a.directory, a.stopped)
    if a.dry_run:
        print(text, end="")
        return

    id_path = a.directory / "gist_id.txt"
    if a.create:
        if id_path.exists():
            sys.exit(f"エラー: {id_path} がすでにあります．--create を外してください")
        gist = call_api("POST", "gists", {
            "description": "最大素数大富豪合成数探索の進捗", "public": False,
            "files": gist_files(a.directory, text)})
        id_path.write_text(gist["id"] + "\n")
        print(gist["html_url"], flush=True)
        if a.once or finished:
            return
        time.sleep(a.interval * 60)
    elif not id_path.exists():
        sys.exit("エラー: Gist がまだありません．最初は --create を付けてください")

    gist_id = id_path.read_text().strip()
    while True:
        try:
            text, finished = render(a.directory, a.stopped)
            call_api("PATCH", f"gists/{gist_id}", {"files": gist_files(a.directory, text)})
            print(format_date(time.time()), "更新", flush=True)
            if a.once or finished:
                return
        except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as e:
            # 通信エラーなどは次の回にやり直す
            print(format_date(time.time()), "失敗:", e, file=sys.stderr, flush=True)
            if a.once:
                sys.exit(1)
        time.sleep(a.interval * 60)


if __name__ == "__main__":
    main()
