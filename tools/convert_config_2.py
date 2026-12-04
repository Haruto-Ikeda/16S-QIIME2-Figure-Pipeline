#!/usr/bin/env python3
# env: rachis-qiime2-2026.7 (実行:
#   ~/miniconda3/envs/rachis-qiime2-2026.7/bin/python convert_config_2.py <config か図の設定 YAML>... [--write --backup-dir DIR])
"""1.x の config を、16S パイプライン 2.0.0 の書き方に書き換える (261201)。

対象は 2 種類 (ファイルの中身で見分ける):
  1. 16S パイプラインの config (input/16S/config.yaml)
     grouping の見た目の設定 (group_subgroup_colors・show_group_subgroup・subgroups・subgroup_open_note) を、
     grouping (group_order・use_subgroup・subgroup_order) と style (groups・subgroups・open_note) に分ける。
  2. 汎用作図 Scripts/figure/plot_16s_taxon.py の図の設定 (figure_taxon-*.yaml)
     series.colors: {系列: 色} を series.style: {系列: {color: 色}} にする。

書き換えの決まり (見た目は 1.x で描いていたものと同じにする。plotcfg.legacy_to_new):
  - show_group_subgroup: false のときの subgroups の記号は描いていなかったので捨てる。
  - 白抜きを使っていないときの subgroup_open_note は捨てる。
  - group_order に無い群の色 (使っていなかった記録) は捨てる (group_order: false のときは残す)。
  - 色・記号の行の後ろのコメントは残す。新しい節の説明のコメントは config.example.yaml から写す。
  - ほかの行 (runs・stats など) は 1 文字も変えない。

既定は試すだけ (書き換えない): 新しい節と、捨てる記録を表示し、不変条件を確かめる。
--write で書き換える。そのときは --backup-dir に元のファイルを写してから書く (パスの形を保って写す)。

不変条件 (満たさなければ書かずに止まる):
  - 書き換えたあとの YAML が 2.0.0 の検査 (plotcfg._check_grouping・_check_style) を通る。
  - grouping・style・series 以外のキーの値が、書き換えの前後で同じ。
  - 各群の見た目 (色・記号・白抜き・大きさ) が、1.x の設定から作ったものと同じ (plotcfg.canonical で比べる)。
  - 図の設定は、系列の名前・順・色が前後で同じ。
"""
from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from lib import plotcfg as PC   # noqa: E402

EXAMPLE = HERE.parent / "config.example.yaml"
COL = 34                          # コメントを始める列 (config.example.yaml と同じ)
BLOCK_START = re.compile(r"^# --- 群構成")
BLOCK_END = re.compile(r"^# --- 比較の基準")


def with_comment(code: str, comment: str | None) -> str:
    if not comment:
        return code
    return code.ljust(COL - 1) + " " + comment if len(code) < COL - 1 else code + "  " + comment


def key_text(k: str) -> str:
    """YAML のキーとして書く。そのままでは文字列に読めない名前 (数に読めるものなど) は引用符を付ける。"""
    try:
        if list((yaml.safe_load(f"{k}: 1") or {}).keys()) == [k]:
            return k
    except yaml.YAMLError:
        pass
    return '"' + k.replace('"', '\\"') + '"'


def flow(d: dict) -> str:
    parts = []
    for k, v in d.items():
        if isinstance(v, bool):
            v = "true" if v else "false"
        elif k == "color":
            v = f'"{v}"'
        elif isinstance(v, float) and v.is_integer():
            v = int(v)
        parts.append(f"{k}: {v}")
    return "{" + ", ".join(parts) + "}"


def example_comments() -> dict[str, str]:
    """config.example.yaml の新しい節の各行のコメントと、説明だけの行を、目印ごとに取る。"""
    lines = EXAMPLE.read_text(encoding="utf-8").splitlines()
    i = next(n for n, s in enumerate(lines) if BLOCK_START.match(s))
    j = next(n for n, s in enumerate(lines) if BLOCK_END.match(s))
    block = lines[i:j]
    out = {"header": block[0], "style_header": next(s for s in block if s.startswith("# --- 見た目"))}
    for s in block:
        m = re.match(r"^(\s*)([A-Za-z_]+):.*?(#.*)$", s)
        if m and m.group(2) in ("group_order", "use_subgroup", "subgroup_order", "groups", "subgroups", "open_note"):
            out[m.group(2)] = m.group(3)
    out["order_false"] = next(s for s in block if "false と書くと" in s)
    k = block.index(next(s for s in block if s.startswith("  groups:")))
    notes, n = [], k + 1
    while n < len(block) and not block[n].startswith("  subgroups:"):
        if block[n].lstrip().startswith("#"):
            notes.append(block[n])
        n += 1
    out["groups_notes"] = notes
    k = block.index(next(s for s in block if s.startswith("  subgroups:")))
    notes, n = [], k + 1
    while n < len(block) and not block[n].startswith("  open_note:"):
        notes.append(block[n])
        n += 1
    out["subgroups_notes"] = notes
    return out


def line_comments(block: list[str], parent: str) -> dict[str, str]:
    """1.x の節で、parent (group_subgroup_colors・subgroups) の下の各行の後ろのコメントを取る。"""
    out, inside = {}, False
    for s in block:
        if re.match(rf"^\s{{2}}{parent}:", s):
            inside = True
            continue
        if inside:
            if not s.startswith("    "):
                if s.strip() and not s.lstrip().startswith("#"):
                    inside = False
                continue
            m = re.match(r'^\s{4}("?)(.+?)\1\s*:\s*.*?(\s#.*)?$', s)
            if m and m.group(3):
                c = m.group(3).strip()
                if "3 つとも必須" not in c:          # 1.x の雛形の説明 (2.0.0 では違う) は写さない
                    out[m.group(2)] = c
    return out


def convert_pipeline(text: str, path: Path) -> tuple[str, list[str]]:
    lines = text.splitlines(keepends=False)
    i = next((n for n, s in enumerate(lines) if BLOCK_START.match(s)), None)
    j = next((n for n, s in enumerate(lines) if BLOCK_END.match(s)), None)
    if i is None or j is None or j < i:
        raise SystemExit(f"{path}: 「# --- 群構成」から「# --- 比較の基準」までの節が見つかりません (手で書き換えてください)")
    block = lines[i:j]
    old_cfg = yaml.safe_load(text)
    g_old = old_cfg.get("grouping") or {}
    if "group_subgroup_colors" not in g_old:
        raise SystemExit(f"{path}: 既に 2.0.0 の書き方です (grouping に group_subgroup_colors がありません)")
    grouping, style = PC.legacy_to_new(g_old)          # group_order に無い群の色は legacy_to_new が捨てる
    notes = []
    order, cols = g_old.get("group_order"), g_old.get("group_subgroup_colors")
    if isinstance(cols, dict) and isinstance(order, list) and not g_old.get("use_subgroup"):
        extra = [str(k) for k in cols if str(k) not in [str(x) for x in order]]
        if extra:
            notes.append(f"group_order に無い群の色を捨てます (使っていなかった記録): {', '.join(extra)}")
    if g_old.get("show_group_subgroup") is False and isinstance(g_old.get("subgroups"), dict):
        notes.append(f"show_group_subgroup: false で描いていなかったサブグループの記号を捨てます: {', '.join(map(str, g_old['subgroups']))}")
    note_old = g_old.get("subgroup_open_note")
    if isinstance(note_old, str) and not PC._is_none(note_old) and PC._is_none(style["open_note"]):
        notes.append(f"白抜きを描いていないので subgroup_open_note を捨てます: {note_old!r}")

    ex = example_comments()
    c_col = line_comments(block, "group_subgroup_colors")
    c_sub = line_comments(block, "subgroups")
    order_line = next((s for s in block if re.match(r"^\s{2}group_order:", s)), None)
    if order_line is None:
        raise SystemExit(f"{path}: group_order の行が見つかりません")
    order_code = order_line.split(" #")[0].rstrip()
    out = [ex["header"], "grouping:", with_comment(order_code, ex["group_order"]), ex["order_false"],
           with_comment(f"  use_subgroup: {'true' if grouping['use_subgroup'] else 'false'}", ex["use_subgroup"])]
    so = grouping["subgroup_order"]
    so_text = "none" if PC._is_none(so) else "[" + ", ".join(key_text(str(x)) for x in so) + "]"
    out.append(with_comment(f"  subgroup_order: {so_text}", ex["subgroup_order"]))
    out += ["", ex["style_header"], "style:"]
    gr = style["groups"]
    if isinstance(gr, dict):
        out.append(with_comment("  groups:", ex["groups"]))
        for k, v in gr.items():
            out.append(with_comment(f"    {key_text(k)}: {flow(v)}", c_col.get(k)))
    else:
        out.append(with_comment(f"  groups: {gr}", ex["groups"]))
    out += [s for s in ex["groups_notes"]]
    sb = style["subgroups"]
    if isinstance(sb, dict):
        out.append(with_comment("  subgroups:", ex["subgroups"]))
        for k, v in sb.items():
            out.append(with_comment(f"    {key_text(k)}: {flow(v)}", c_sub.get(k)))
    else:
        out.append(with_comment("  subgroups: none", ex["subgroups"]))
    out += [s for s in ex["subgroups_notes"]]
    note = style["open_note"]
    out.append(with_comment(f"  open_note: {'none' if PC._is_none(note) else yaml.safe_dump(note, allow_unicode=True).splitlines()[0]}",
                            ex["open_note"]))
    out.append("")
    new_text = "\n".join(lines[:i] + out + lines[j:]) + ("\n" if text.endswith("\n") else "")

    # 不変条件
    new_cfg = yaml.safe_load(new_text)
    try:
        g_new, s_new = PC._check_grouping(new_cfg), PC._check_style(new_cfg)
    except PC.Stop as e:
        raise SystemExit(f"{path}: 書き換えたあとの config が 2.0.0 の検査を通りません: {e}")
    rest_old = {k: v for k, v in old_cfg.items() if k not in ("grouping", "style")}
    rest_new = {k: v for k, v in new_cfg.items() if k not in ("grouping", "style")}
    if rest_old != rest_new:
        raise SystemExit(f"{path}: grouping・style 以外の値が変わってしまいます (書き換えを止めます)")
    if PC.canonical(g_new, s_new) != PC.canonical(grouping, style):
        raise SystemExit(f"{path}: 群の見た目が 1.x の設定と一致しません (書き換えを止めます)")
    # 各群の色は 1.x と同じ (捨てた群を除く)
    old_cols = g_old["group_subgroup_colors"]
    if isinstance(old_cols, dict):
        for k, v in (s_new["groups"].items() if isinstance(s_new["groups"], dict) else []):
            if str(old_cols[k]).strip().upper() != v["color"].strip().upper():
                raise SystemExit(f"{path}: {k} の色が 1.x と違います")
    return new_text, notes


def convert_figure(text: str, path: Path) -> tuple[str, list[str]]:
    old = yaml.safe_load(text)
    if "colors" not in (old.get("series") or {}):
        raise SystemExit(f"{path}: series.colors がありません (既に 2.0.0 の書き方か、図の設定ではありません)")
    lines, out, inside = text.splitlines(), [], False
    for s in lines:
        if re.match(r"^\s{2}colors:\s*(#.*)?$", s):
            inside = True
            c = s.split("#", 1)[1].strip() if "#" in s else None
            out.append(with_comment("  style:", "# " + c if c else "# 系列ごとの見た目 (color は必須。hatch・marker・open・scale を書ける。2.0.0)"))
            continue
        if re.match(r"^\s{2}colors:\s*\{", s):
            raise SystemExit(f"{path}: series.colors が 1 行の形 {{…}} です。手で書き換えてください")
        if inside:
            m = re.match(r'^(\s{4})("?)(.+?)\2\s*:\s*"?(#[0-9A-Fa-f]{6})"?\s*(#.*)?$', s)
            if m:
                key = m.group(2) + m.group(3) + m.group(2)
                out.append(with_comment(f'    {key}: {{color: "{m.group(4)}"}}', (m.group(5) or "").strip() or None))
                continue
            if s.strip() and not s.startswith("    "):
                inside = False
        out.append(s)
    new_text = "\n".join(out) + ("\n" if text.endswith("\n") else "")
    new = yaml.safe_load(new_text)
    a = [(str(k), str(v).upper()) for k, v in old["series"]["colors"].items()]
    b = [(str(k), str(v["color"]).upper()) for k, v in (new["series"].get("style") or {}).items()]
    if a != b:
        raise SystemExit(f"{path}: 系列の名前・順・色が書き換えの前後で一致しません (書き換えを止めます)")
    if {k: v for k, v in old.items() if k != "series"} != {k: v for k, v in new.items() if k != "series"} or \
            {k: v for k, v in old["series"].items() if k != "colors"} != {k: v for k, v in new["series"].items() if k != "style"}:
        raise SystemExit(f"{path}: series.colors 以外の値が変わってしまいます (書き換えを止めます)")
    for k, v in new["series"]["style"].items():
        try:
            PC._check_look(f"series.style.{k}", v, PC.GROUP_LOOK_KEYS, True)
        except PC.Stop as e:
            raise SystemExit(f"{path}: {e}")
    return new_text, []


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--write", action="store_true", help="書き換える (既定は試すだけ)")
    ap.add_argument("--backup-dir", type=Path, help="--write のとき、元のファイルを写す先 (パスの形を保つ)")
    a = ap.parse_args()
    if a.write and not a.backup_dir:
        sys.exit("--write のときは --backup-dir を指定してください (元のファイルの控え)")
    for p in a.files:
        p = p.expanduser().resolve()
        text = p.read_text(encoding="utf-8")
        is_fig = "series" in (yaml.safe_load(text) or {}) and "grouping" not in (yaml.safe_load(text) or {})
        new_text, notes = (convert_figure if is_fig else convert_pipeline)(text, p)
        print(f"=== {p} ({'図の設定' if is_fig else '16S の config'})")
        for n in notes:
            print(f"  [捨てる] {n}")
        old_l, new_l = text.splitlines(), new_text.splitlines()
        print(f"  行数 {len(old_l)} → {len(new_l)}・不変条件 OK")
        if not a.write:
            import difflib
            for d in difflib.unified_diff(old_l, new_l, lineterm="", n=0):
                if not d.startswith(("---", "+++")):
                    print("  " + d)
            continue
        dst = a.backup_dir.expanduser().resolve() / p.relative_to(p.anchor)
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists():
            sys.exit(f"控えが既にあります (上書きしません): {dst}")
        shutil.copy2(p, dst)
        p.write_text(new_text, encoding="utf-8")
        if p.read_text(encoding="utf-8") != new_text or dst.read_text(encoding="utf-8") != text:
            sys.exit(f"書き込みの確認に失敗しました: {p}")
        print(f"  書き換えました (控え: {dst})")


if __name__ == "__main__":
    main()
