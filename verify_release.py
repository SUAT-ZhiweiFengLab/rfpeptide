#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""verify_release.py — RFpeptides release 自检工具（纯标准库，Python 3.8+）

检查项：
  A. CHECKSUMS.txt 一致性（sha256 逐字节）
  B. JSON / JSONL 可解析性
  C. CSV 结构完整性（列数一致、无未闭合引号）
  D. 关键数字回归断言（防止结果文件被误替换）
  E. 权重缺失提示（warning，不判失败）

用法：
  python verify_release.py                 # 全量检查
  python verify_release.py --only-checksums
  python verify_release.py --skip-checksums
  python verify_release.py --verbose

退出码：A/B/C/D 任一失败 → 1；仅 E 警告 → 0
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import sys

RELEASE_ROOT = os.path.dirname(os.path.abspath(__file__))

SKIP_DIRS = {".git", "__pycache__", ".idea", ".vscode", ".pytest_cache", ".mypy_cache"}
SKIP_SUFFIXES = (".pyc", ".pyo")
CHUNK = 1 << 20

# ---------------------------------------------------------------- 统计容器


class Report:
    def __init__(self, verbose=False):
        self.verbose = verbose
        self.passed = 0
        self.failed = 0
        self.warned = 0

    def ok(self, msg):
        self.passed += 1
        print("[OK]   " + msg)

    def fail(self, msg):
        self.failed += 1
        print("[FAIL] " + msg)

    def warn(self, msg):
        self.warned += 1
        print("[WARN] " + msg)

    def detail(self, msg):
        if self.verbose:
            print("       " + msg)

    def section(self, title):
        print("")
        print("=" * 68)
        print(title)
        print("=" * 68)


# ---------------------------------------------------------------- 工具函数


def rel(path):
    return os.path.relpath(path, RELEASE_ROOT).replace(os.sep, "/")


def walk_files(root):
    """遍历 release 目录，跳过 .git / __pycache__ / *.pyc 等。"""
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        for name in sorted(filenames):
            if name.endswith(SKIP_SUFFIXES):
                continue
            yield os.path.join(dirpath, name)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(CHUNK)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def is_true(value):
    return str(value).strip().lower() in ("true", "1", "yes", "t")


def read_csv_rows(path):
    """用 DictReader 读取；返回 (header, rows, error)。"""
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, strict=True)
        header = reader.fieldnames
        rows = list(reader)
    return header, rows, reader


# ---------------------------------------------------------------- A. CHECKSUMS


def parse_checksums(path):
    """解析 `sha256  relative/path`；返回 (entries, errors)。"""
    entries = {}
    errors = []
    with open(path, "r", encoding="utf-8") as f:
        for lineno, line in enumerate(f, 1):
            line = line.rstrip("\n").rstrip("\r")
            if not line.strip():
                continue
            if line.lstrip().startswith("#"):
                continue
            parts = line.split("  ", 1)
            if len(parts) != 2 or len(parts[0]) != 64:
                errors.append("第 %d 行格式非法：%r" % (lineno, line[:80]))
                continue
            digest, relpath = parts[0].strip().lower(), parts[1].strip()
            if relpath.startswith("./"):
                relpath = relpath[2:]
            if relpath in entries:
                errors.append("第 %d 行重复路径：%s" % (lineno, relpath))
                continue
            entries[relpath] = digest
    return entries, errors


def check_checksums(rep):
    rep.section("A. CHECKSUMS.txt 一致性")
    manifest = os.path.join(RELEASE_ROOT, "CHECKSUMS.txt")
    if not os.path.isfile(manifest):
        rep.fail("CHECKSUMS.txt 不存在（%s）" % manifest)
        return

    entries, parse_errors = parse_checksums(manifest)
    if parse_errors:
        for e in parse_errors:
            rep.fail("CHECKSUMS.txt " + e)
    else:
        rep.ok("CHECKSUMS.txt 格式合法，共 %d 条记录" % len(entries))

    mismatch, missing, checked = [], [], 0
    for relpath, expected in sorted(entries.items()):
        abs_path = os.path.join(RELEASE_ROOT, relpath)
        if not os.path.isfile(abs_path):
            missing.append(relpath)
            continue
        actual = sha256_file(abs_path)
        checked += 1
        if actual != expected:
            mismatch.append((relpath, expected, actual))
        else:
            rep.detail("OK  %s  %s" % (relpath, actual))

    if checked and not mismatch:
        rep.ok("sha256 比对通过：%d/%d 个文件逐字节一致" % (checked, len(entries)))
    for relpath, expected, actual in mismatch:
        rep.fail("sha256 不匹配：%s\n        期望 %s\n        实际 %s"
                 % (relpath, expected, actual))
    for relpath in missing:
        rep.fail("清单内文件缺失：%s" % relpath)

    # extra：目录里存在、但清单未收录（CHECKSUMS.txt 自身除外）
    actual_files = set()
    for abs_path in walk_files(RELEASE_ROOT):
        r = rel(abs_path)
        if r == "CHECKSUMS.txt":
            continue
        actual_files.add(r)
    extra = sorted(actual_files - set(entries))
    if extra:
        for relpath in extra:
            rep.fail("清单外多余文件：%s" % relpath)
    else:
        rep.ok("无清单外多余文件（共 %d 个受控文件）" % len(actual_files))

    if not parse_errors and not mismatch and not missing and not extra:
        rep.ok("CHECKSUMS.txt 完全一致（0 mismatch / 0 missing / 0 extra）")


# ---------------------------------------------------------------- B. JSON


def check_json(rep):
    rep.section("B. JSON / JSONL 可解析性")
    json_files, jsonl_files = [], []
    for abs_path in walk_files(RELEASE_ROOT):
        lower = abs_path.lower()
        if lower.endswith(".json"):
            json_files.append(abs_path)
        elif lower.endswith(".jsonl"):
            jsonl_files.append(abs_path)

    ok_count = 0
    for abs_path in json_files:
        try:
            with open(abs_path, "r", encoding="utf-8") as f:
                json.load(f)
        except Exception as exc:  # noqa: BLE001
            rep.fail("JSON 解析失败：%s → %s: %s"
                     % (rel(abs_path), type(exc).__name__, exc))
            continue
        ok_count += 1
        rep.detail("OK  %s" % rel(abs_path))
    if ok_count == len(json_files):
        rep.ok("JSON 全部可解析：%d/%d" % (ok_count, len(json_files)))

    ok_jsonl = 0
    for abs_path in jsonl_files:
        bad_line = None
        count = 0
        try:
            with open(abs_path, "r", encoding="utf-8") as f:
                for lineno, line in enumerate(f, 1):
                    if not line.strip():
                        continue
                    count += 1
                    try:
                        json.loads(line)
                    except Exception as exc:  # noqa: BLE001
                        bad_line = (lineno, type(exc).__name__, str(exc))
                        break
        except Exception as exc:  # noqa: BLE001
            rep.fail("JSONL 读取失败：%s → %s: %s"
                     % (rel(abs_path), type(exc).__name__, exc))
            continue
        if bad_line is not None:
            rep.fail("JSONL 第 %d 行解析失败：%s → %s: %s"
                     % (bad_line[0], rel(abs_path), bad_line[1], bad_line[2]))
        else:
            ok_jsonl += 1
            rep.detail("OK  %s（%d 行）" % (rel(abs_path), count))
    if ok_jsonl == len(jsonl_files):
        rep.ok("JSONL 全部逐行可解析：%d/%d" % (ok_jsonl, len(jsonl_files)))


# ---------------------------------------------------------------- C. CSV


def check_csv(rep):
    rep.section("C. CSV 结构完整性")
    csv_files = [p for p in walk_files(RELEASE_ROOT) if p.lower().endswith(".csv")]
    ok_count = 0
    for abs_path in csv_files:
        try:
            header, rows, reader = read_csv_rows(abs_path)
            if not header:
                rep.fail("空表头：%s" % rel(abs_path))
                continue
            ncol = len(header)
            bad_rows = []
            for idx, row in enumerate(rows, start=2):  # 第 2 行起为数据
                extras = row.get(None)  # DictReader 列数超出时的载荷
                nvals = sum(1 for k, v in row.items() if k is not None)
                if extras or nvals != ncol:
                    bad_rows.append((idx, nvals))
            if bad_rows:
                preview = ", ".join("行%d=%d列" % (i, n) for i, n in bad_rows[:3])
                rep.fail("列数不一致：%s（表头 %d 列；%d 行异常：%s）"
                         % (rel(abs_path), ncol, len(bad_rows), preview))
                continue
        except csv.Error as exc:
            rep.fail("CSV 解析错误（可能含未闭合引号）：%s → %s"
                     % (rel(abs_path), exc))
            continue
        except UnicodeDecodeError as exc:
            rep.fail("CSV 编码错误：%s → %s" % (rel(abs_path), exc))
            continue
        except Exception as exc:  # noqa: BLE001
            rep.fail("CSV 读取失败：%s → %s: %s"
                     % (rel(abs_path), type(exc).__name__, exc))
            continue

        ok_count += 1
        rep.detail("OK  %s：%d 列 × %d 数据行" % (rel(abs_path), ncol, len(rows)))
    if ok_count == len(csv_files):
        rep.ok("CSV 结构全部完整：%d/%d 个文件，列数一致、引号闭合"
               % (ok_count, len(csv_files)))

    # 显式打印每文件行数（非 verbose 也给出，便于审计）
    print("")
    print("  CSV 行数一览（数据行 / 总列数）：")
    for abs_path in csv_files:
        try:
            header, rows, _ = read_csv_rows(abs_path)
        except Exception:  # noqa: BLE001
            continue
        print("    %-58s %4d 行  %2d 列" % (rel(abs_path), len(rows), len(header)))


# ---------------------------------------------------------------- D. 回归断言


CYCLIC_LOG = "results/phase3/cyclic/reconstruction_log.csv"
LINEAR_LOG = "results/phase3/linear/reconstruction_log.csv"
CANDIDATES = "results/phase3/candidates_typical.csv"

EXPECTED_CATEGORIES = {
    "A_best": 5,
    "B_ok": 144,
    "C_borderline": 10,
    "D_rejected": 1,
}
EXPECTED_TOTAL = 160


def _load_rows(rep, relpath, label):
    abs_path = os.path.join(RELEASE_ROOT, relpath)
    if not os.path.isfile(abs_path):
        rep.fail("%s 不存在：%s" % (label, relpath))
        return None
    try:
        header, rows, _ = read_csv_rows(abs_path)
    except Exception as exc:  # noqa: BLE001
        rep.fail("%s 无法解析：%s → %s" % (label, relpath, exc))
        return None
    return header, rows


def check_regressions(rep):
    rep.section("D. 关键数字回归断言")

    # --- cyclic reconstruction_log
    loaded = _load_rows(rep, CYCLIC_LOG, "cyclic reconstruction_log")
    if loaded is not None:
        _, rows = loaded
        n = len(rows)
        if n == EXPECTED_TOTAL:
            rep.ok("cyclic reconstruction_log 行数 == 160")
        else:
            rep.fail("cyclic reconstruction_log 行数 == %d（期望 160）" % n)

        n_ok = sum(1 for r in rows if (r.get("status") or "").strip() == "ok")
        if n_ok == 159:
            rep.ok("cyclic status=='ok' 计数 == 159")
        else:
            rep.fail("cyclic status=='ok' 计数 == %d（期望 159）" % n_ok)

        n_bonded = sum(1 for r in rows if is_true(r.get("disulfide_bonded")))
        ratio = (n_bonded / n) if n else 0.0
        if abs(ratio - 0.9938) <= 1e-4:
            rep.ok("cyclic disulfide_bonded 比例 == %.4f（期望 0.9938，±1e-4）"
                   % ratio)
        else:
            rep.fail("cyclic disulfide_bonded 比例 == %.6f（期望 0.9938，±1e-4；%d/%d）"
                     % (ratio, n_bonded, n))

    # --- linear reconstruction_log
    loaded = _load_rows(rep, LINEAR_LOG, "linear reconstruction_log")
    if loaded is not None:
        _, rows = loaded
        n = len(rows)
        if n == EXPECTED_TOTAL:
            rep.ok("linear reconstruction_log 行数 == 160")
        else:
            rep.fail("linear reconstruction_log 行数 == %d（期望 160）" % n)

        n_bonded = sum(1 for r in rows if is_true(r.get("disulfide_bonded")))
        if n_bonded == 0:
            rep.ok("linear disulfide_bonded 全为 False（0/%d）" % n)
        else:
            rep.fail("linear disulfide_bonded True 计数 == %d（期望 0/%d）"
                     % (n_bonded, n))

    # --- candidates_typical
    loaded = _load_rows(rep, CANDIDATES, "candidates_typical")
    if loaded is not None:
        header, rows = loaded
        n = len(rows)
        # 记录物理行数（含表头），应 == 161
        abs_path = os.path.join(RELEASE_ROOT, CANDIDATES)
        try:
            with open(abs_path, "r", encoding="utf-8-sig", newline="") as f:
                physical = sum(1 for _ in f)
        except Exception:  # noqa: BLE001
            physical = None
        if n == EXPECTED_TOTAL:
            rep.ok("candidates_typical 数据行 == 160（含表头物理行 == %s，期望 161）"
                   % (physical if physical is not None else "?"))
            if physical is not None and physical != 161:
                rep.fail("candidates_typical 物理行数 == %d（期望 161）" % physical)
        else:
            rep.fail("candidates_typical 数据行 == %d（期望 160）" % n)

        counts = {}
        for r in rows:
            cat = (r.get("category") or "").strip()
            counts[cat] = counts.get(cat, 0) + 1
        if counts == EXPECTED_CATEGORIES:
            rep.ok("category 计数 == {A_best:5, B_ok:144, C_borderline:10, D_rejected:1}")
        else:
            rep.fail("category 计数不符：实际 %s（期望 %s）"
                     % (json.dumps(counts, ensure_ascii=False, sort_keys=True),
                        json.dumps(EXPECTED_CATEGORIES, ensure_ascii=False,
                                   sort_keys=True)))


# ---------------------------------------------------------------- E. 权重


def check_weights(rep):
    rep.section("E. RFdiffusion 权重可用性")
    weights_dir = os.path.join(RELEASE_ROOT, "weights")
    candidates = [
        os.path.join(weights_dir, "Base_ckpt.pt"),
        os.path.join(weights_dir, "Complex_base_ckpt.pt"),
    ]
    found = [p for p in candidates if os.path.isfile(p)]
    if found:
        for p in found:
            size = os.path.getsize(p)
            rep.ok("检测到权重：%s（%.1f MB）" % (rel(p), size / 1e6))
    else:
        rep.warn("未检测到 RFdiffusion 权重，完整复现需先运行 scripts/03_fetch_weights.sh")
        rep.detail("期望路径之一：weights/Base_ckpt.pt 或 weights/Complex_base_ckpt.pt")


# ---------------------------------------------------------------- main


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="RFpeptides release 自检工具")
    parser.add_argument("--skip-checksums", action="store_true",
                        help="跳过 CHECKSUMS.txt 一致性检查")
    parser.add_argument("--only-checksums", action="store_true",
                        help="只做 CHECKSUMS.txt 一致性检查")
    parser.add_argument("--verbose", action="store_true",
                        help="打印逐文件明细")
    args = parser.parse_args(argv)

    rep = Report(verbose=args.verbose)

    print("RFpeptides release 自检")
    print("根目录：%s" % RELEASE_ROOT)
    print("Python：%s" % sys.version.split()[0])

    if args.only_checksums and args.skip_checksums:
        rep.fail("--only-checksums 与 --skip-checksums 互斥")
    else:
        if not args.skip_checksums:
            check_checksums(rep)
        if not args.only_checksums:
            check_json(rep)
            check_csv(rep)
            check_regressions(rep)
            check_weights(rep)

    print("")
    print("=" * 68)
    print("汇总：passed %d / failed %d / warned %d"
          % (rep.passed, rep.failed, rep.warned))
    print("结论：%s" % ("全部通过" if rep.failed == 0 else "存在失败项"))
    print("=" * 68)
    return 1 if rep.failed else 0


if __name__ == "__main__":
    sys.exit(main())
