"""Download and validate international lunar exploration orbit-design papers into papers/."""

from __future__ import annotations

import json
import pathlib
import re
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = pathlib.Path(__file__).resolve().parents[2]
PAPERS_DIR = ROOT / "papers"
MANIFEST_PATH = pathlib.Path(__file__).resolve().with_name("intl_papers_manifest.json")
INTL_INDEX_PATH = PAPERS_DIR / "国际月球探测任务论文索引.md"
MAIN_README_PATH = PAPERS_DIR / "README.md"

CHROME_UA = (
    "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/131.0.0.0 Safari/537.36"
)


def is_valid_pdf(path: pathlib.Path) -> bool:
    if not path.is_file() or path.stat().st_size < 15_000:
        return False
    with path.open("rb") as f:
        return f.read(5) == b"%PDF-"


def format_size(num_bytes: int) -> str:
    if num_bytes >= 1024 * 1024:
        return f"{num_bytes / (1024 * 1024):.2f} MB"
    return f"{num_bytes / 1024:.0f} KB"


def download_via_curl(url: str, tmp: pathlib.Path) -> tuple[bool, str]:
    curl_bin = shutil.which("curl") or shutil.which("curl.exe")
    if not curl_bin:
        return False, "curl not found"
    cmd = [
        curl_bin,
        "-fsSL",
        "--retry", "2",
        "--retry-delay", "1",
        "--connect-timeout", "15",
        "--max-time", "90",
        "-A", CHROME_UA,
        "-H", "Accept: application/pdf,*/*;q=0.8",
        "-o", str(tmp),
        url,
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=100)
        if proc.returncode == 0 and is_valid_pdf(tmp):
            return True, "curl"
        err = (proc.stderr or proc.stdout or f"exit {proc.returncode}").strip().splitlines()
        return False, err[-1] if err else f"curl exit {proc.returncode}"
    except Exception as exc:
        return False, str(exc)


def download_one(country: str, folder: str, paper: dict) -> tuple[bool, str, int]:
    dest_dir = PAPERS_DIR / country / folder
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / paper["filename"]
    if is_valid_pdf(dest):
        return True, "cached", dest.stat().st_size

    url = paper["pdf_url"]
    tmp = dest.with_suffix(".pdf.part")
    tmp.unlink(missing_ok=True)

    # 1. Try Windows native curl.exe (uses Schannel TLS + HTTP/2 + system proxy)
    ok, err = download_via_curl(url, tmp)
    if ok:
        tmp.replace(dest)
        return True, "downloaded(curl)", dest.stat().st_size
    tmp.unlink(missing_ok=True)

    # 2. Fallback to urllib
    last_err = err
    try:
        req = urllib.request.Request(url, headers={"User-Agent": CHROME_UA, "Accept": "application/pdf,*/*"})
        with urllib.request.urlopen(req, timeout=45) as resp:
            data = resp.read()
        if len(data) >= 15_000 and data[:5] == b"%PDF-":
            tmp.write_bytes(data)
            tmp.replace(dest)
            return True, "downloaded(urllib)", len(data)
    except Exception as exc:
        last_err = f"{err} | urllib: {exc}"

    tmp.unlink(missing_ok=True)
    if dest.exists() and not is_valid_pdf(dest):
        dest.unlink(missing_ok=True)
    return False, last_err, 0


def build_index(manifest: list[dict]) -> tuple[int, int]:
    country_names = {
        "美国_USA": "美国 (USA)",
        "日本_Japan": "日本 (Japan)",
        "俄罗斯_Russia": "俄罗斯 / 苏联 (Russia / USSR)",
        "其他国家_Others": "其他国家与国际机构 (India / ESA / Korea)",
    }

    lines: list[str] = []
    total_ok = 0
    total_all = 0
    summary_rows: list[str] = []

    for group in manifest:
        country = group["country"]
        folder = group["folder"]
        ok_papers = []
        for p in group["papers"]:
            total_all += 1
            fp = PAPERS_DIR / country / folder / p["filename"]
            if is_valid_pdf(fp):
                p["_size"] = fp.stat().st_size
                ok_papers.append(p)
                total_ok += 1
        group["_ok_papers"] = ok_papers
        rel_dir = f"./{urllib.parse.quote(country)}/{urllib.parse.quote(folder)}/"
        summary_rows.append(
            f"| {country_names.get(country, country)} | [`{folder}`]({rel_dir}) | {group['label']} | {group['focus']} | {len(ok_papers)} |"
        )

    lines.append("# 国际月球探测任务轨道设计论文库（美 / 日 / 俄 / 印 / 欧 / 韩）")
    lines.append("")
    lines.append(
        f"本索引收录美国、日本、俄罗斯（含苏联）、印度、欧洲及韩国代表性月球探测任务的轨道设计、转移轨控、定轨与软着陆制导开放获取全文 PDF，共计 **{total_ok} 篇**已校验 PDF（全部通过 `%PDF-` 文件头及大小校验）。"
    )
    lines.append("")
    lines.append("## 一、按国家与任务总览")
    lines.append("")
    lines.append("| 国家 / 机构 | 目录 | 代表任务与年份 | 轨道设计重点 | 已下载 PDF 数量 |")
    lines.append("| --- | --- | --- | --- | :---: |")
    lines.extend(summary_rows)
    lines.append("")
    lines.append("## 二、分国家与任务论文明细")
    lines.append("")

    current_country = None
    for group in manifest:
        country = group["country"]
        folder = group["folder"]
        if country != current_country:
            current_country = country
            lines.append(f"### {country_names.get(country, country)}")
            lines.append("")
        lines.append(f"#### {folder} — {group['label']}")
        lines.append(f"- **轨道关注点**：{group['focus']}")
        lines.append("")
        for idx, p in enumerate(group["_ok_papers"], 1):
            rel_pdf = f"./{urllib.parse.quote(country)}/{urllib.parse.quote(folder)}/{urllib.parse.quote(p['filename'])}"
            sz = format_size(p["_size"])
            lines.append(f"{idx}. **[{p['title']}]({rel_pdf})** ({p['year']}, *{p['venue']}*, {sz})")
            lines.append(
                f"   - 出处：[DOI / 官方页面]({p['doi_url']}) | [检索记录]({p['record_url']}) | 许可：`{p['license']}`"
            )
        lines.append("")

    lines.append("## 三、数据来源与许可说明")
    lines.append("")
    lines.append(
        "- **检索与下载渠道**：NASA NTRS、NASA JPL DESCANSO、ESA、OpenAlex、arXiv、J-STAGE 及 ISRO/PIB 官方公开文档。"
    )
    lines.append(
        "- **版权提示**：所有文件均经公开/开放获取渠道合法下载，使用与再分发时请遵守各文献标注的许可协议。"
    )
    lines.append("")

    INTL_INDEX_PATH.write_text("\n".join(lines), encoding="utf-8")

    if MAIN_README_PATH.exists():
        readme_txt = MAIN_README_PATH.read_text(encoding="utf-8")
        marker = "## 四、国际月球探测任务论文库"
        addon = (
            f"{marker}\n\n"
            f"除上述中国探月工程 10 次任务（51 篇）外，本目录还按国家分类收录了美国、日本、俄罗斯/苏联、印度、欧洲及韩国月球探测任务的轨道设计论文（共 **{total_ok} 篇**已校验 PDF）：\n\n"
            f"- **美国**：[`美国_USA/`](./%E7%BE%8E%E5%9B%BD_USA/)（Apollo、LRO/LCROSS、GRAIL、LADEE/ARTEMIS、CAPSTONE/Artemis I、CLPS）\n"
            f"- **日本**：[`日本_Japan/`](./%E6%97%A5%E6%9C%AC_Japan/)（Hiten、Kaguya/SELENE、EQUULEUS/OMOTENASHI、SLIM）\n"
            f"- **俄罗斯 / 苏联**：[`俄罗斯_Russia/`](./%E4%BF%84%E7%BD%97%E6%96%AF_Russia/)（Luna-3/9/10/12、Zond-5、Luna-25）\n"
            f"- **其他国家与机构**：[`其他国家_Others/`](./%E5%85%B6%E4%BB%96%E5%9B%BD%E5%AE%B6_Others/)（印度 Chandrayaan、欧洲 SMART-1/Moonlight、韩国 Danuri/KPLO）\n"
            f"- **完整国际任务论文索引**：[`国际月球探测任务论文索引.md`](./%E5%9B%BD%E9%99%85%E6%9C%88%E7%90%83%E6%8E%A2%E6%B5%8B%E4%BB%BB%E5%8A%A1%E8%AE%BA%E6%96%87%E7%B4%A2%E5%BC%95.md)\n"
        )
        if marker in readme_txt:
            readme_txt = re.sub(r"## 四、国际月球探测任务论文库[\s\S]*$", addon, readme_txt)
        else:
            readme_txt = readme_txt.rstrip() + "\n\n" + addon
        MAIN_README_PATH.write_text(readme_txt, encoding="utf-8")

    return total_ok, total_all


def main() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    jobs = []
    for group in manifest:
        for p in group["papers"]:
            jobs.append((group["country"], group["folder"], p))

    print(f"Downloading {len(jobs)} verified international lunar mission papers into {PAPERS_DIR} ...", flush=True)
    failed = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(download_one, c, f, p): (c, f, p) for c, f, p in jobs}
        for fut in as_completed(futs):
            c, f, p = futs[fut]
            ok, status, sz = fut.result()
            if ok:
                print(f"[OK] ({status}, {format_size(sz)}) {c}/{f}/{p['filename']}", flush=True)
            else:
                failed.append((c, f, p["filename"], status))
                print(f"[FAIL] {c}/{f}/{p['filename']} -> {status}", flush=True)

    indexed_ok, indexed_all = build_index(manifest)
    print(f"\nDONE: {indexed_ok}/{indexed_all} valid PDFs saved and indexed at {INTL_INDEX_PATH}", flush=True)
    if failed:
        print(f"Failed ({len(failed)}):", flush=True)
        for item in failed:
            print("  -", item, flush=True)


if __name__ == "__main__":
    main()
