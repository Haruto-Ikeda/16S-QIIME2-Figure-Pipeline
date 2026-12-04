#!/usr/bin/env python3
"""plotcfg.py — 作図の config (群構成・対照群・検定・図ごとのスイッチ)を読み、検証する。

設計の正本は ../README.md「作図パイプラインの設計」節。
群の扱いはメタボローム (Scripts/figure/metabolome/lib/load.py)と同じ規則にしてある:
  - use_subgroup=false → 群 = Group_name
  - use_subgroup=true  → 群 = "Group_name Subgroup_name" (半角スペースでつなぐ)。並び = group_order × subgroup_order
  - 見た目 (色・斜線・記号・白抜き・大きさ) は config の style に群ごとに 1 行で書く (2.0.0・261201 本人決定)。
    統計に効く設定 (grouping) と見た目 (style) を分けた。書いたものは必ず使い、データに無い名前・使わない記録は止める
**16S には群・検体の除外が無い** (260917 決定。除外するなら QIIME 2 解析からやり直す)ので、
データにある群が group_order に無ければ停止する。不整合は黙って直さず止める。
"""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

# 実装済みの図のスイッチ（pipeline.run のキー）。図を実装したらここに足す。
# 図の 14 個のスイッチ（図の番号は #1〜#12。#4 と #7 は 2 種類ずつ）と、図ではない出力の readme (OTHER_SWITCHES) がそろっていなければ停止する。
IMPLEMENTED = ["read_retention", "rarefaction", "alpha", "pcoa", "pcoa_matrix", "permanova", "dendrogram", "stacked_group", "stacked_sample", "heatmap", "venn", "taxon_barplot", "ancombc", "ancombc_summary"]
ALL_FIGURES = ["read_retention", "rarefaction", "alpha", "pcoa", "pcoa_matrix", "permanova", "dendrogram",
               "stacked_group", "stacked_sample", "heatmap", "venn", "taxon_barplot", "ancombc", "ancombc_summary"]
OTHER_SWITCHES = ["readme"]   # 図ではない出力のスイッチ (pipeline.run の最後に書く)。readme = 出力の各フォルダの README.md (lib/readme.py)
METHODS = ("tukey", "dunnett", "welch")   # welch は群が 2 つのときだけ（261009 決定）
# Tol discrete rainbow（29 色）と、色数 n = 1〜23 のときに使う番号（公式 Fig. 25。tol-colors 2.2.0 から転記・公式の 29 色と一致を確認 260924）
TOL_DISCRETE_RAINBOW = ['#E8ECFB', '#D9CCE3', '#D1BBD7', '#CAACCB', '#BA8DB4', '#AE76A3', '#AA6F9E', '#994F88', '#882E72', '#1965B0', '#437DBF', '#5289C7', '#6195CF', '#7BAFDE', '#4EB265', '#90C987', '#CAE0AB', '#F7F056', '#F7CB45', '#F6C141', '#F4A736', '#F1932D', '#EE8026', '#E8601C', '#E65518', '#DC050C', '#A5170E', '#72190E', '#42150A']
TOL_DISCRETE_RAINBOW_INDEX = [[9], [9, 25], [9, 17, 25], [9, 14, 17, 25], [9, 13, 14, 17, 25], [9, 13, 14, 16, 17, 25], [8, 9, 13, 14, 16, 17, 25], [8, 9, 13, 14, 16, 17, 22, 25], [8, 9, 13, 14, 16, 17, 22, 25, 27], [8, 9, 13, 14, 16, 17, 20, 23, 25, 27], [8, 9, 11, 13, 14, 16, 17, 20, 23, 25, 27], [2, 5, 8, 9, 11, 13, 14, 16, 17, 20, 23, 25], [2, 5, 8, 9, 11, 13, 14, 15, 16, 17, 20, 23, 25], [2, 5, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25], [2, 5, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 27], [2, 4, 6, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 27], [2, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 27], [2, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 26, 27], [1, 3, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 26, 27], [1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 19, 21, 23, 25, 26, 27], [1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24, 25, 26, 27], [1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24, 25, 26, 27, 28], [0, 1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24, 25, 26, 27, 28]]
# Tol smooth rainbow（公式 Fig. 23 の 34 色。つないで連続色にし、必要な数だけ等間隔に取り出す＝何色でも作れる）
TOL_SMOOTH_RAINBOW = ['#E8ECFB', '#DDD8EF', '#D1C1E1', '#C3A8D1', '#B58FC2', '#A778B4', '#9B62A7', '#8C4E99', '#6F4C9B', '#6059A9', '#5568B8', '#4E79C5', '#4D8AC6', '#4E96BC', '#549EB3', '#59A5A9', '#60AB9E', '#69B190', '#77B77D', '#8CBC68', '#A6BE54', '#BEBC48', '#D1B541', '#DDAA3C', '#E49C39', '#E78C35', '#E67932', '#E4632D', '#DF4828', '#DA2222', '#B8221E', '#95211B', '#721E17', '#521A13']
PALETTE_NAMES = list(("bright", "high_contrast", "vibrant", "muted", "medium_contrast", "dark", "light", "pale")) + ["discrete_rainbow", "smooth_rainbow"]
NO_COLOR = "#222222"   # style.groups: none（群の色なし。1.x の group_subgroup_colors: none）のときの全群の色 = 前景・軸と同じ（261013 決定）


def palette_colors(name: str, n: int) -> list[str]:
    """配色名から n 色を返す。色数が足りなければ止める (260924 決定)。
    24 色以上が要るときは smooth_rainbow を勧める (Tol の配色で 24 色以上を出せるのは smooth_rainbow だけ)。"""
    import matplotlib.colors as mc
    import numpy as np
    if name in TOL_QUALITATIVE and n <= len(TOL_QUALITATIVE[name]):
        return TOL_QUALITATIVE[name][:n]
    if name == "discrete_rainbow" and 1 <= n <= len(TOL_DISCRETE_RAINBOW_INDEX):
        return [TOL_DISCRETE_RAINBOW[i] for i in TOL_DISCRETE_RAINBOW_INDEX[n - 1]]
    if name != "smooth_rainbow":
        size = len(TOL_QUALITATIVE[name]) if name in TOL_QUALITATIVE else len(TOL_DISCRETE_RAINBOW_INDEX)
        hint = ("24 色以上が要るので smooth_rainbow にしてください (隣どうしの色は近くなります)" if n >= 24
                else "色の多い配色 (例 discrete_rainbow は 23 色まで)にするか、個別に指定してください")
        raise Stop(f"配色 {name} は {size} 色しかありません (必要 {n} 色)。{hint}")
    cm = mc.LinearSegmentedColormap.from_list("tol_smooth_rainbow", TOL_SMOOTH_RAINBOW)
    # 白に近い端 10% を外す (261016 決定・E6a。1 色目 #E8ECFB が白い背景でほぼ見えなかった。点検 F120・F125)
    return [mc.to_hex(cm(v)).upper() for v in np.linspace(0.1, 1, n)]
TOL_QUALITATIVE = {   # Paul Tol のカテゴリ用配色。公式ページの「Colours in default order」をそのまま転記（灰・欠損用は除く）
    # 出典: https://sronpersonalpages.nl/~pault/（260924 取得）。tol-colors 2.2.0 とは dark・pale の色と high/medium-contrast の順が違ったので公式に合わせた
    "bright": ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377"],
    "high_contrast": ["#004488", "#DDAA33", "#BB5566"],
    "vibrant": ["#EE7733", "#0077BB", "#33BBEE", "#EE3377", "#CC3311", "#009988"],
    "muted": ["#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE", "#882255", "#44AA99", "#999933", "#AA4499"],
    "medium_contrast": ["#6699CC", "#004488", "#EECC66", "#994455", "#997700", "#EE99AA"],
    "dark": ["#4477BB", "#CC4466", "#228833", "#2255AA", "#993366", "#006644", "#117788", "#882288", "#BB4488", "#775500"],
    "light": ["#77AADD", "#EE8866", "#EEDD88", "#FFAABB", "#99DDFF", "#44BB99", "#BBCC33", "#AAAA00"],
    "pale": ["#AACCEE", "#CCEEFF", "#BBDDBB", "#EEEEBB", "#FFBBCC", "#EEBBDD"],
}


class Stop(Exception):
    """config やデータの不整合。メッセージを出して止める。"""


def load_samples(out: Path) -> pd.DataFrame:
    """01_metadata/sample-metadata.txt から検体表を返す (列: sample-id, newID, Group_name, Subgroup_name)。"""
    md = pd.read_csv(out / "01_metadata" / "sample-metadata.txt", sep="\t", dtype=str)
    need = ["#SampleID", "newID", "Group_name", "Subgroup_name"]
    miss = [c for c in need if c not in md.columns]
    if miss:
        raise Stop(f"01_metadata/sample-metadata.txt に列がありません: {miss}")
    md = md[need].rename(columns={"#SampleID": "sample-id"})
    for c in md.columns:
        md[c] = md[c].str.strip()
    return md


def check_config(cfg: dict) -> None:
    """config を読むだけで分かる検査 (01 の前に呼ぶ。261021 決定・案 B)。
    データと照らし合わせる検査 (群名・対照群・色の数) は、手順 10 の Groups で行う。"""
    run = switches(cfg)
    g = _check_grouping(cfg)
    _check_style(cfg)
    method, _ = _check_stats(cfg)
    written = _control_written(cfg)
    if method in ("dunnett", "welch") and not written:
        raise Stop(f"stats.method: {method} のときは comparison.control_group に対照群を書いてください (none は不可)")
    if (run.get("ancombc") or run.get("ancombc_summary")) and not written:   # 黙って図を飛ばさない (261021 決定・C3)
        raise Stop("#11・#12 ANCOM-BC を描くときは comparison.control_group に対照群を書いてください"
                   " (描かないなら pipeline.run の ancombc・ancombc_summary を false にしてください)")
    check_plotting(cfg)


def _is_none(v) -> bool:
    return isinstance(v, str) and v.strip().lower() == "none"


def _control_written(cfg: dict) -> str | None:
    """対照群 (comparison.control_group)。必須で、使わないときは none (261021 決定)。
    値はそのときの群の名前で書く: use_subgroup: false なら "Control"、true なら "Control SubA" (control_group_composite は廃止)。"""
    comp = cfg.get("comparison")
    if not isinstance(comp, dict) or "control_group" not in comp:
        raise Stop("config の comparison.control_group がありません (対照群の名前。使わないときは none)")
    v = comp["control_group"]
    if _is_none(v):
        return None
    if not isinstance(v, str) or not v.strip():
        raise Stop(f"comparison.control_group は群の名前か none で書いてください (現在: {v!r})")
    return v.strip()


def _pos_int_or_all(p: dict, k: str) -> None:
    v = p[k]
    if isinstance(v, str) and v.strip().lower() == "all":
        return
    if isinstance(v, bool) or not isinstance(v, int) or v < 1:
        raise Stop(f"plotting.{k} は正の整数か all で書いてください (現在: {v!r})")


def check_plotting(cfg: dict) -> None:
    """plotting の値 (261021 決定・C4。すべて必須)。"""
    p = cfg.get("plotting")
    if not isinstance(p, dict):
        raise Stop("config に plotting がありません")
    for k in ("ranks", "top_n_bacteria", "ancombc_top_n", "ancombc_summary_top_n"):
        if k not in p:
            raise Stop(f"config の plotting.{k} がありません")
    ranks = p["ranks"]
    if not isinstance(ranks, list) or not ranks:
        raise Stop(f"plotting.ranks は階級名のリスト (1 つ以上) で書いてください (現在: {ranks!r})")
    have = [str(x).strip().lower() for x in ((cfg.get("taxonomy") or {}).get("collapse_ranks") or [])]
    bad = [r for r in ranks if str(r).strip().lower() not in have]
    if bad:
        raise Stop(f"plotting.ranks に collapse していない階級があります: {bad} (taxonomy.collapse_ranks: {have})")
    n = p["top_n_bacteria"]
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise Stop(f"plotting.top_n_bacteria は正の整数で書いてください (現在: {n!r})")
    _pos_int_or_all(p, "ancombc_top_n")
    _pos_int_or_all(p, "ancombc_summary_top_n")


OLD_GROUPING_KEYS = ("group_subgroup_colors", "show_group_subgroup", "subgroups", "subgroup_open_note")   # 1.x の書き方
GROUPING_KEYS = ("group_order", "use_subgroup", "subgroup_order")
STYLE_KEYS = ("groups", "subgroups", "open_note")
GROUP_LOOK_KEYS = ("color", "hatch", "marker", "open", "scale")   # style.groups.<群> に書ける項目 (color だけ必須)
SUB_LOOK_KEYS = ("marker", "open", "scale")                       # style.subgroups.<サブグループ> に書ける項目 (どれも省ける)
LOOK_DEFAULT = {"hatch": 0, "marker": "o", "open": False, "scale": 1}   # 省いたときの値: 塗り・丸・塗りつぶし・大きさ 1
CONVERT_HINT = ("1.x の書き方です。~/Claude/Scripts/16S/tools/convert_config_2.py で 2.0.0 の書き方 (grouping と style) に"
                "書き換えてください (書き方は config.example.yaml)")


def _is_hex(v) -> bool:
    return isinstance(v, str) and re.fullmatch(r"#[0-9A-Fa-f]{6}", v.strip()) is not None


def _check_marker(where: str, m, auto_ok: bool) -> None:
    if not isinstance(m, str) or not m.strip():
        raise Stop(f"{where}.marker は記号 (例 \"o\"・\"s\"・\"^\")で書いてください (現在: {m!r})")
    if auto_ok and m.strip().lower() == "auto":
        return
    from matplotlib.markers import MarkerStyle
    try:
        MarkerStyle(m)
    except (ValueError, TypeError):
        raise Stop(f"{where}.marker に matplotlib の記号ではない値があります: {m!r} (例 o・s・^・D・v・P・X)")


def _check_look(where: str, spec, keys: tuple, color_required: bool) -> dict:
    """群・サブグループ 1 つぶんの見た目を確かめ、書いた項目だけの辞書を返す。"""
    if spec is None and not color_required:
        return {}
    if not isinstance(spec, dict):
        raise Stop(f"{where} は {{{', '.join(k + ': …' for k in keys)}}} の形で書いてください (現在: {spec!r})")
    unknown = [k for k in spec if k not in keys]
    if unknown:
        raise Stop(f"{where} に知らない項目があります: {unknown} (書ける項目: {', '.join(keys)})")
    if color_required and "color" not in spec:
        raise Stop(f"{where} に color がありません (色は必須。#RRGGBB で書く)")
    if "color" in spec and not _is_hex(spec["color"]):
        raise Stop(f"{where}.color は #RRGGBB (例 \"#228833\") で書いてください (現在: {spec['color']!r})")
    if "hatch" in spec:   # 書いたものは必ず使う: 0 (塗り) は書かない
        h = spec["hatch"]
        if isinstance(h, bool) or not isinstance(h, int) or h < 1:
            raise Stop(f"{where}.hatch は斜線の本数 (1 以上の整数) で書いてください。塗りにするなら hatch を書かない (現在: {h!r})")
    if "marker" in spec:
        _check_marker(where, spec["marker"], auto_ok=not color_required)
    if "open" in spec and not isinstance(spec["open"], bool):
        raise Stop(f"{where}.open は true / false で書いてください (現在: {spec['open']!r})")
    if "scale" in spec:
        sc = spec["scale"]
        if isinstance(sc, bool) or not isinstance(sc, (int, float)) or sc <= 0:
            raise Stop(f"{where}.scale は正の数で書いてください (現在: {sc!r})")
    return dict(spec)


def _check_grouping(cfg: dict) -> dict:
    """統計に効く群の設定 (group_order・use_subgroup・subgroup_order)。見た目は style (_check_style)。"""
    g = cfg.get("grouping")
    if not isinstance(g, dict):
        raise Stop("config に grouping がありません (group_order・use_subgroup・subgroup_order)")
    old = [k for k in OLD_GROUPING_KEYS if k in g]
    if old:
        raise Stop(f"config の grouping に {', '.join(old)} があります。{CONVERT_HINT}")
    unknown = [k for k in g if k not in GROUPING_KEYS]
    if unknown:
        raise Stop(f"config の grouping に知らないキーがあります: {unknown} (書けるキー: {', '.join(GROUPING_KEYS)})")
    for k in GROUPING_KEYS:
        if k not in g:
            raise Stop(f"config の grouping.{k} がありません" + (" (use_subgroup: false なら none)" if k == "subgroup_order" else ""))
    if not isinstance(g["use_subgroup"], bool):        # "false" などの文字は true 扱いになるので型で確かめる (261021 決定・C1)
        raise Stop(f"grouping.use_subgroup は true / false で書いてください (現在: {g['use_subgroup']!r})")
    # group_order・subgroup_order は名前のリスト。同じ名前を 2 回書かない (261021 決定・C2)
    for k in ("group_order", "subgroup_order"):
        v = g[k]
        if (k == "group_order" and v is False) or (k == "subgroup_order" and _is_none(v)):
            continue
        if not isinstance(v, list) or not v:
            raise Stop(f"grouping.{k} は名前のリストか {'false' if k == 'group_order' else 'none'} で書いてください (現在: {v!r})")
        names = [str(x) for x in v]
        dup = sorted({x for x in names if names.count(x) > 1})
        if dup:
            raise Stop(f"grouping.{k} に同じ名前が 2 回以上あります: {', '.join(dup)}")
    # subgroup_order は use_subgroup: true のときだけ書く (書いたものは必ず使う。2.0.0)
    if g["use_subgroup"] and _is_none(g["subgroup_order"]):
        raise Stop("use_subgroup: true のときは grouping.subgroup_order にサブグループの並びを書いてください (none は不可)")
    if not g["use_subgroup"] and not _is_none(g["subgroup_order"]):
        raise Stop("use_subgroup: false のときは grouping.subgroup_order を none にしてください (使わない記録は残さない)")
    return g


def _check_style(cfg: dict) -> dict:
    """見た目の設定 (style)。config を読むだけで分かる検査。データとの突き合わせは Groups で行う。
    返り値: {"groups": 辞書 or 配色名 or "none", "subgroups": 辞書 or "none", "open_note": 文 or "none"}"""
    s = cfg.get("style")
    if not isinstance(s, dict):
        raise Stop("config に style がありません (groups・subgroups・open_note)。" + CONVERT_HINT)
    unknown = [k for k in s if k not in STYLE_KEYS]
    if unknown:
        raise Stop(f"config の style に知らないキーがあります: {unknown} (書けるキー: {', '.join(STYLE_KEYS)})")
    for k in STYLE_KEYS:
        if k not in s:
            raise Stop(f"config の style.{k} がありません (使わないときは none)")
    # groups: 群ごとの辞書か、配色名 (色だけ並び順に割り当てる) か、none (色なし)。色の名前 red などは受け付けない (261021 決定・C2)
    spec = s["groups"]
    groups: dict | str
    if isinstance(spec, str):
        name = spec.strip().lower().replace("-", "_")
        if name != "none" and name not in PALETTE_NAMES:
            raise Stop(f"style.groups の配色名が不正です: {spec} (使える名前: {', '.join(PALETTE_NAMES)}、または none)")
        groups = name
    elif isinstance(spec, dict) and spec:
        groups = {str(k): _check_look(f"style.groups.{k}", v, GROUP_LOOK_KEYS, True) for k, v in spec.items()}
    else:
        raise Stop("style.groups は、群ごとの辞書か、配色名 (例 muted)か、none (色なし)で書いてください")
    # subgroups: サブグループの記号を点に重ねるときだけ書く (書けば必ず表示する。show_group_subgroup は 2.0.0 で廃止)
    if _is_none(s["subgroups"]):
        subs = "none"
    elif isinstance(s["subgroups"], dict) and s["subgroups"]:
        subs = {str(k): _check_look(f"style.subgroups.{k}", v, SUB_LOOK_KEYS, False) for k, v in s["subgroups"].items()}
    else:
        raise Stop(f"style.subgroups はサブグループの辞書か none で書いてください (現在: {s['subgroups']!r})")
    if isinstance(subs, dict):
        if isinstance(groups, dict):   # 記号は群かサブグループのどちらか一方で決める (2.0.0)
            both = sorted({k for v in groups.values() for k in ("marker", "open", "scale") if k in v})
            if both:
                raise Stop(f"style.subgroups を書いたときは、style.groups に {', '.join(both)} を書けません"
                           " (点の記号・白抜き・大きさはサブグループで決めるため。どちらか一方に書いてください)")
        marks = {}
        for name, v in subs.items():
            if str(v.get("marker", "auto")).strip().lower() != "auto":
                marks.setdefault(v["marker"], []).append(name)
        dup_m = {m: v for m, v in marks.items() if len(v) > 1}
        if dup_m:
            raise Stop("style.subgroups で同じ記号 (marker) が複数のサブグループに使われています: "
                       + "; ".join(f"{m} = {', '.join(v)}" for m, v in dup_m.items()))
    # open_note: 白抜きを使うときは意味の文が必須、使わないときは none (どちらの書き忘れ・消し忘れも止める)
    looks = list(groups.values()) if isinstance(groups, dict) else []
    looks += list(subs.values()) if isinstance(subs, dict) else []
    uses_open = any(v.get("open") for v in looks)
    note = s["open_note"]
    if not isinstance(note, str) or not note.strip():
        raise Stop(f"style.open_note は白抜きの意味の文か none で書いてください (現在: {note!r})")
    if uses_open and _is_none(note):
        raise Stop("open: true (白抜き) を使っています。style.open_note に白抜きの意味を書いてください (凡例に出します)")
    if not uses_open and not _is_none(note):
        raise Stop("open: true (白抜き) を使っていないので、style.open_note は none にしてください (使わない記録は残さない)")
    return {"groups": groups, "subgroups": subs, "open_note": "none" if _is_none(note) else note.strip()}


def filled(spec: dict, keys: tuple = GROUP_LOOK_KEYS) -> dict:
    """省いた項目を既定値で埋めた見た目 (版の比較と描画に使う)。"""
    out = {k: spec[k] for k in keys if k in spec}
    for k in keys:
        if k not in out and k in LOOK_DEFAULT:
            out[k] = LOOK_DEFAULT[k] if not (k == "marker" and keys == SUB_LOOK_KEYS) else "auto"
    if "color" in out:
        out["color"] = out["color"].strip().upper()
    out["scale"] = float(out["scale"])
    return out


def legacy_to_new(g_old: dict) -> tuple[dict, dict]:
    """1.x の grouping (group_subgroup_colors・show_group_subgroup・subgroups・subgroup_open_note) を
    2.0.0 の grouping と style に書き換える (261201)。見た目は 1.x で描いていたものと同じになるように:
      - show_group_subgroup: false のときの subgroups の記号は描いていなかったので捨てる
      - 白抜きを使っていないときの subgroup_open_note は捨てる
    convert_config_2.py と、古い版の settings.yaml を読むとき (figures._settings) に使う。"""
    use, show = bool(g_old.get("use_subgroup")), bool(g_old.get("show_group_subgroup"))
    subs = g_old.get("subgroups")
    subs = {str(k): dict(v or {}) for k, v in subs.items()} if isinstance(subs, dict) else {}
    grouping = {"group_order": g_old.get("group_order"), "use_subgroup": use,
                "subgroup_order": list(subs) if use else "none"}
    colors = g_old.get("group_subgroup_colors")
    if isinstance(colors, dict):
        groups = {str(k): {"color": str(v)} for k, v in colors.items()}
        order = g_old.get("group_order")
        if not use and isinstance(order, list):         # group_order に無い群の色は 1.x でも使っていなかった記録なので捨てる
            groups = {k: v for k, v in groups.items() if k in [str(x) for x in order]}
    else:
        name = str(colors).strip().lower().replace("-", "_")
        if use and not show and name != "none":
            raise Stop("use_subgroup: true・show_group_subgroup: false で配色名を使った config は自動で書き換えられません"
                       " (サブグループごとの色を群ごとに書いてください)")
        groups = name
    if show and subs:
        new_subs = {}
        for k, v in subs.items():
            d = {}
            if str(v.get("marker", "auto")).strip().lower() != "auto":
                d["marker"] = v["marker"]
            if v.get("open"):
                d["open"] = True
            if float(v.get("scale", 1)) != 1:
                d["scale"] = v["scale"]
            new_subs[k] = d
    else:
        new_subs = "none"
    uses_open = isinstance(new_subs, dict) and any(v.get("open") for v in new_subs.values())
    note = g_old.get("subgroup_open_note")
    note = str(note).strip() if uses_open and isinstance(note, str) and not _is_none(note) else "none"
    if uses_open and note == "none":
        raise Stop("白抜き (open: true) を使っているのに subgroup_open_note が none です。意味の文を書いてから書き換えてください")
    return grouping, {"groups": groups, "subgroups": new_subs, "open_note": note}


def canonical(grouping: dict, style: dict) -> dict:
    """版の比較に使う形 (書き方の違いでは版を増やさない。各群・サブグループに付く見た目で比べる。2.0.0)。"""
    groups = style["groups"]
    groups = (groups.strip().lower().replace("-", "_") if isinstance(groups, str)
              else {str(k): filled(v) for k, v in groups.items()})
    subs = style["subgroups"]
    subs = "none" if _is_none(subs) else {str(k): filled(v or {}, SUB_LOOK_KEYS) for k, v in subs.items()}
    return {"grouping": {"group_order": grouping["group_order"], "use_subgroup": grouping["use_subgroup"],
                         "subgroup_order": grouping["subgroup_order"]},
            "style": {"groups": groups, "subgroups": subs,
                      "subgroup_legend_order": list(subs) if isinstance(subs, dict) else "none",
                      "open_note": style["open_note"] if not _is_none(style["open_note"]) else "none"}}


def _check_stats(cfg: dict) -> tuple[str, int]:
    s = cfg.get("stats")
    if not isinstance(s, dict) or "method" not in s:
        raise Stop("config に stats.method がありません (tukey | dunnett | welch)")
    method = str(s["method"]).strip().lower()
    if method not in METHODS:
        raise Stop(f"stats.method が不正です: {s['method']!r} (tukey | dunnett | welch)")
    # 検定に必要な最小の n（261009 決定・D2a）。これ未満の群は検定から外し、図に「n < 3」と書く。必須 (261021)
    if "min_n" not in s:
        raise Stop("config の stats.min_n がありません (2 以上の整数)")
    raw = s["min_n"]
    if isinstance(raw, bool) or not isinstance(raw, int) or raw < 2:
        raise Stop(f"stats.min_n は 2 以上の整数で書いてください (現在: {raw!r})")
    return method, raw


class Groups:
    """検体 → 群ラベル・群の並び・色・対照群・検定法をまとめて持つ。"""

    def __init__(self, cfg: dict, samples: pd.DataFrame):
        g = _check_grouping(cfg)
        st = _check_style(cfg)
        self.use_subgroup = g["use_subgroup"]
        self.show_subgroup = isinstance(st["subgroups"], dict)   # サブグループの記号を重ねるか (style.subgroups を書いたとき。2.0.0)
        data_groups = sorted(set(samples["Group_name"]))
        if g["group_order"] is False:
            # false = 検体情報 CSV の行の順（No. の順）で最初に出てきた順（260928 決定）。
            # ID (M####P####N####) の P → N の順 (CSV が複数なら P 番号の順 → No. の順。261022 に新しい ID へ)
            pn = samples["sample-id"].str.extract(r"^M\d{4}P(\d{4})N(\d{4})$").astype(int)
            order = list(dict.fromkeys(samples.assign(_p=pn[0].values, _n=pn[1].values).sort_values(["_p", "_n"])["Group_name"]))
        else:
            order = [str(x) for x in (g["group_order"] or [])]
        unlisted = [x for x in data_groups if x not in order]
        if unlisted:
            raise Stop(f"grouping.group_order に無い群がデータにあります: {', '.join(unlisted)} (データにある群はすべて書いてください)")
        extra = [x for x in order if x not in data_groups]
        if extra:
            raise Stop(f"grouping.group_order にデータに無い群があります (綴りの違いの可能性): {', '.join(extra)}")

        # サブグループの記号 (style.subgroups)。省いた項目は既定値 (記号 auto・塗りつぶし・大きさ 1) で埋める
        self.subgroups = ({str(k): filled(v, SUB_LOOK_KEYS) for k, v in st["subgroups"].items()}
                          if self.show_subgroup else {})
        self.open_note = "" if _is_none(st["open_note"]) else st["open_note"]
        data_subs = sorted(set(samples["Subgroup_name"]))
        # データのサブグループと、書いた名前をそろえる (書いていないもの・データに無いもの、どちらも止める。2.0.0)
        for key, names in (("grouping.subgroup_order", [str(x) for x in g["subgroup_order"]] if self.use_subgroup else None),
                           ("style.subgroups", list(self.subgroups) if self.show_subgroup else None)):
            if names is None:
                continue
            unl = [x for x in data_subs if x not in names]
            if unl:
                raise Stop(f"{key} に無い Subgroup がデータにあります (綴りの違いの可能性): {unl}"
                           f" (16S のメタデータの綴りで書いてください。例: SubA・SubA-SubB)")
            extra = [x for x in names if x not in data_subs]
            if extra:
                raise Stop(f"{key} にデータに無い Subgroup があります (綴りの違いか、消し忘れ): {extra}")
        if self.use_subgroup:
            subs = [str(x) for x in g["subgroup_order"]]
            label = samples["Group_name"] + " " + samples["Subgroup_name"]
            full = [f"{a} {b}" for a in order for b in subs]
            self.order = [x for x in full if x in set(label)]
        else:
            label = samples["Group_name"]
            self.order = order
        self.label = pd.Series(label.values, index=samples["sample-id"].values)          # sample-id → 群ラベル
        self.label_by_newid = pd.Series(label.values, index=samples["newID"].values)     # newID → 群ラベル
        self.group_by_newid = pd.Series(samples["Group_name"].values, index=samples["newID"].values)
        self.subgroup_by_newid = pd.Series(samples["Subgroup_name"].values, index=samples["newID"].values)
        self.group_order = order                       # Group_name の並び
        # 群の中のサブグループの並び (#7 検体ごとの検体の並び。2.0.0): use_subgroup: true なら subgroup_order、
        # サブグループの記号を重ねるなら style.subgroups の並び、どちらでもなければ検体の ID の順 (P → N) で最初に出てきた順
        if self.use_subgroup:
            self.subgroup_seq = [str(x) for x in g["subgroup_order"]]
        elif self.show_subgroup:
            self.subgroup_seq = list(self.subgroups)
        else:
            pn = samples["sample-id"].str.extract(r"^M\d{4}P(\d{4})N(\d{4})$").astype(int)
            self.subgroup_seq = list(dict.fromkeys(
                samples.assign(_p=pn[0].values, _n=pn[1].values).sort_values(["_p", "_n"])["Subgroup_name"]))

        # 見た目は style.groups の 1 か所で決める (2.0.0・261201 本人決定)。キーは Group_name か、
        # use_subgroup: true なら「群 サブグループ」の名前でもよい (その組だけ別の見た目。無ければ Group_name の行を受け継ぐ)。
        # 同じ色を違う群に使ってよい (止めない)。色・斜線・記号がすべて同じ群の組があるときだけ注記を出す
        spec = st["groups"]
        self.color_note = ""
        base = samples.set_index("sample-id")["Group_name"]
        group_of = {lab: base[sid] for sid, lab in self.label.items()}          # 群ラベル → Group_name
        # none = 群の色なし（261013 決定・案 A）: 全群を前景色 #222222 で描き、色だけで群を見分ける図と群の凡例は描かない
        self.no_color = spec == "none"
        if isinstance(spec, str):
            if self.no_color:
                gcol = {x: NO_COLOR for x in order}
                self.color_note = (f"[注記] style.groups: none のため、全群を {NO_COLOR} で描きます。色だけで群を見分ける図"
                                   " (#2・#4・#6 検体ごと・#7 検体ごと・#9 ベン図) と群の凡例は描きません")
            else:   # 配色名 = Group_name の並び順に色だけ割り当てる。色数が足りなければ止める（24 色以上は smooth_rainbow を勧める）
                gcol = dict(zip(order, palette_colors(spec, len(order))))
                self.color_note = f"[注記] 群の色は配色 {spec} から並び順に自動で割り当てました ({len(order)} 色)"
            looks_by_key = {x: filled({"color": c}) for x, c in gcol.items()}
        else:
            looks_by_key = {k: filled(v) for k, v in spec.items()}
        used, miss, self.look = set(), [], {}
        for lab in self.order:
            key = lab if lab in looks_by_key else group_of[lab]
            if key not in looks_by_key:
                miss.append(lab)
                continue
            used.add(key)
            self.look[lab] = looks_by_key[key]
        if miss:
            raise Stop(f"style.groups に見た目の無い群があります: {miss}"
                       + (" (Group_name か「群 サブグループ」の名前で書きます)" if self.use_subgroup else ""))
        unused = [k for k in looks_by_key if k not in used]
        if unused:
            raise Stop(f"style.groups にデータの群に当たらない名前があります (綴りの違いか、消し忘れ): {unused}")
        self.color = {lab: lk["color"] for lab, lk in self.look.items()}
        # 凡例の単位: 「群 サブグループ」の名前で書いた行があればその単位、無ければ Group_name
        self.color_by_subgroup = self.use_subgroup and any(k in self.order for k in looks_by_key)
        self.group_look = {} if self.color_by_subgroup else {x: looks_by_key[x] for x in order}
        self.group_color = {x: lk["color"] for x, lk in self.group_look.items()}
        self.has_hatch = any(lk["hatch"] for lk in self.look.values())
        self.has_group_marker = isinstance(spec, dict) and any(
            k in v for v in spec.values() for k in ("marker", "open", "scale"))
        # 色・斜線・記号がすべて同じ群の組 (図で見分けが付かない) は注記で知らせる (止めない。2.0.0)
        # use_subgroup: true でサブグループの記号を重ねるときは、群ラベルのサブグループの記号も見た目に含めて比べる
        sub_of = {lab: lab.split(" ", 1)[1] for lab in self.order} if (self.use_subgroup and self.show_subgroup) else {}
        same = {}
        for lab, lk in self.look.items():
            sub = sub_of.get(lab, "")                    # サブグループどうしの記号は必ず違う (同じ記号は止める・auto は重ならないように割り当てる)
            same.setdefault((tuple(sorted(lk.items())), sub), []).append(lab)
        same = [v for v in same.values() if len(v) > 1]
        if same and not self.no_color:
            self.same_look_note = ("[注記] 色・斜線・記号がすべて同じ群があります (図では横軸の名前で見分けます): "
                                   + "; ".join(" = ".join(v) for v in same))
        else:
            self.same_look_note = ""

        self.method, self.min_n = _check_stats(cfg)
        # 群が 2 つなら welch だけ、welch は群が 2 つのときだけ（261009 決定。tukey は 2 群で Student の t と同じになり、
        # dunnett は 2 群で Welch に切り替わっていたため、設定しだいで検定が変わっていた）
        if len(self.order) == 2 and self.method != "welch":
            raise Stop(f"群が 2 つ ({', '.join(self.order)})のときは stats.method: welch を指定してください (現在: {self.method})")
        if self.method == "welch" and len(self.order) != 2:
            raise Stop(f"stats.method: welch は群が 2 つのときだけ使えます (現在 {len(self.order)} 群)。tukey か dunnett を指定してください")

        # 対照群は、書いてあれば方法によらずデータの群にあるか確かめる (tukey でも #11・#12 で使う。261021 決定・C3)
        written = _control_written(cfg)
        if written and written not in self.order:
            hint = " (use_subgroup: true のときは「群 サブグループ」の形で書きます。例 Control SubA)" if self.use_subgroup else ""
            raise Stop(f"対照群 '{written}' (comparison.control_group) がデータの群にありません。存在する群: {self.order}{hint}")
        self.control = None
        if self.method in ("dunnett", "welch"):     # welch も #8 の星を付ける相手として対照群が要る（261009 決定）
            if not written:
                raise Stop(f"stats.method: {self.method} のときは comparison.control_group に対照群を書いてください (none は不可)")
            self.control = written                  # tukey では検定に対照群を使わない (#8 は文字で示す)

    def check_control(self, excluded: set[str]) -> None:
        """dunnett の対照群の n を、rarefaction で除外した検体を引いた数で確かめる (261009 決定・D2c・時点 B)。
        足りなければ設定の誤りとみなして止める。excluded = 06_rarefaction/excluded_samples.tsv の sample-id。"""
        if self.method not in ("dunnett", "welch"):
            return
        n_ctrl = int(((self.label == self.control) & ~self.label.index.isin(list(excluded))).sum())
        if n_ctrl < self.min_n:
            raise Stop(f"対照群 '{self.control}' の検体数 {n_ctrl} (rarefaction の除外後)が stats.min_n ({self.min_n})"
                       "未満です。別の対照群にするか、min_n を下げてください")

    def describe(self) -> list[str]:
        n = self.label.value_counts()
        lines = [x for x in (self.color_note, self.same_look_note) if x] + [f"群の単位 : {'Group × Subgroup' if self.use_subgroup else 'Group_name'} ({len(self.order)} 群)",
                 "群       : " + ", ".join(f"{x}(n={int(n.get(x, 0))})" for x in self.order),
                 f"検定     : {self.method}" + (f" (対照群 = {self.control})" if self.control else " (全ペア)")]
        return lines


def switches(cfg: dict) -> dict[str, bool]:
    """pipeline.run を読む。実装済みの図のキーか readme が欠けていたら止める。
    未実装の図のキーが書かれていても読まない (ログで知らせる)。"""
    run = (cfg.get("pipeline") or {}).get("run")
    if not isinstance(run, dict):
        raise Stop("config に pipeline.run がありません")
    unknown = [k for k in run if k not in ALL_FIGURES + OTHER_SWITCHES]
    if unknown:
        raise Stop(f"pipeline.run に知らないキーがあります: {unknown} (使える名前: {', '.join(ALL_FIGURES + OTHER_SWITCHES)})")
    missing = [k for k in IMPLEMENTED if k not in run]
    if missing:
        raise Stop(f"pipeline.run に実装済みの図のキーがありません: {missing}")
    if "readme" not in run:                              # 1.0.2 までの config には無い行 (ほかの設定と同じく必須)
        raise Stop("pipeline.run に readme がありません。pipeline.run の最後に次の 1 行を足してください"
                   " (出力の各フォルダに README.md を書くかどうか): readme: true")
    for k in IMPLEMENTED + OTHER_SWITCHES:
        if not isinstance(run[k], bool):
            raise Stop(f"pipeline.run.{k} は true / false で書いてください (現在: {run[k]!r})")
    return {k: run[k] for k in IMPLEMENTED + OTHER_SWITCHES}
