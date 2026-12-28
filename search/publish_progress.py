#!/usr/bin/env python3
"""max_composite の進捗を GitHub Gist に定期的に載せる (gh コマンドでのログインが必要)

使い方: publish_progress.py [出力先フォルダ] [--create] [--interval 分] [--once] [--stopped] [--dry-run]
  --create    Gist (URL を知っている人だけが見られる secret) を作る．最初の1回だけ付ける
  --interval  更新の間隔 [分] (既定値 10)
  --once      1回だけ更新して終わる
  --stopped   探索が止まっているものとして表示する
  --dry-run   投稿せずに内容を表示する

探索の出力先にある checkpoint.txt と log.txt (あれば) を読むだけなので，探索の実行中に起動・停止してよい．
Gist の ID は出力先の gist_id.txt に保存する．探索が完了したら，それを載せて終わる．
"""
import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

FILE_NAME = "max_composite.md"
STALE_SECONDS = 30 * 60  # checkpoint.txt がこれより古ければ停止中とみなす


def format_time(seconds):
    m = int(seconds) // 60
    d, h, m = m // 1440, m // 60 % 24, m % 60
    return (f"{d}日" if d else "") + (f"{h}時間" if d or h else "") + f"{m}分"


def format_date(t):
    return time.strftime("%Y-%m-%d %H:%M %Z", time.localtime(t))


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


def render(directory, stopped=False):
    """(Markdown，探索が完了したか) を返す"""
    path = directory / "checkpoint.txt"
    saved = path.stat().st_mtime
    lines = path.read_text(encoding="utf-8").splitlines()
    version, cards = lines[0].split()
    if version != "primeqk-max-composite-1":
        raise ValueError(f"{path} の形式に対応していません")
    d, unit, pos, seconds, n = lines[1].split()
    d = int(d)
    records = [line.split() for line in lines[2:2 + int(n)]]

    digits = sum(2 if c in "TJQKX" else 1 for c in cards)
    best = records[-1][1] if records else None
    finished = d >= digits or (best is not None and int(best.split("=")[0]) >= 10 ** (digits - d))
    if finished:
        state = "完了 (全体での最大が確定)"
    elif stopped or time.time() - saved > STALE_SECONDS:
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
        "",
        "## 更新履歴",
        "",
        "| 素因数場 | 合成数の桁数 | 合成数 |",
        "| --: | --: | :-- |",
    ]
    for r, c in reversed(records):
        out.append(f"| {r} | {len(c.split('=')[0])} | `{c}` |")
    return "\n".join(out) + "\n", finished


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
    p.add_argument("--interval", type=float, default=10)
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
            "files": {FILE_NAME: {"content": text}}})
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
            call_api("PATCH", f"gists/{gist_id}", {"files": {FILE_NAME: {"content": text}}})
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
