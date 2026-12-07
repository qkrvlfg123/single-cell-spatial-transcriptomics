# -*- coding: utf-8 -*-
"""docs/시각화보고서.md -> docs/시각화보고서.html -> docs/시각화보고서.pdf

실행:  python docs/make_report_pdf.py
PDF 는 Chrome 의 print-to-pdf 로 만든다. 의존성 없음(표준 라이브러리 + Chrome).

그림 경로는 마크다운이 docs/ 기준으로 쓰고 있으므로 그대로 쓴다.
"""
import html as _html
import re
import subprocess
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parent
MD = DOCS / "시각화보고서.md"
HTML = DOCS / "시각화보고서.html"
PDF = DOCS / "시각화보고서.pdf"

# 그림을 PDF 에 넣기 전에 줄이는 상한. CSS 가 높이를 145mm 로 묶으므로 그 이상은 보이지 않는다.
MAX_W, MAX_H = 1800, 1700

CHROME_CANDIDATES = [
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
    "/usr/bin/google-chrome",
    "/usr/bin/chromium",
]

CSS = """
@page { size: A4; margin: 17mm 15mm 16mm; }
* { box-sizing: border-box; }
body { font-family: 'Malgun Gothic','맑은 고딕',sans-serif; font-size: 10pt; line-height: 1.68;
       color: #1d242b; margin: 0; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
h1 { font-size: 16.5pt; font-weight: 800; letter-spacing: -.3px; margin: 0 0 14px;
     padding-bottom: 6px; border-bottom: 2px solid #1d242b; page-break-before: always; page-break-after: avoid; }
h1.title { page-break-before: avoid; font-size: 20pt; border-bottom: none; margin-bottom: 6px; }
h2 { font-size: 12.5pt; font-weight: 800; margin: 18px 0 7px; padding-left: 8px;
     border-left: 4px solid #2f6690; page-break-after: avoid; }
h3 { font-size: 11pt; font-weight: 800; margin: 14px 0 6px; color: #2f4858; page-break-after: avoid; }
p { margin: 0 0 8px; text-align: justify; }
.lead { color: #55626e; font-size: 10.5pt; margin-bottom: 2px; }
blockquote { margin: 10px 0; padding: 8px 12px; border-left: 3px solid #b9c6d2;
             background: #f6f8fa; color: #3d4954; }
blockquote p:last-child { margin-bottom: 0; }
table { width: 100%; border-collapse: collapse; margin: 8px 0 12px; font-size: 8.8pt;
        page-break-inside: avoid; }
th, td { border: 1px solid #c3cedb; padding: 4px 6px; vertical-align: top; text-align: left; }
th { background: #eef3f8; font-weight: 700; }
tr:nth-child(even) td { background: #fafbfd; }
figure { margin: 10px 0 14px; page-break-inside: avoid; }
figure .cap { font-size: 9.2pt; font-weight: 700; color: #2f4858; margin-bottom: 5px; }
/* 세로로 긴 그림은 높이를 묶는다. 안 묶으면 그림 한 장이 쪽 높이를 거의 다 먹어
   통째로 다음 쪽으로 밀리고, 앞 쪽이 비어 버린다(그림 11·22·26·35·36·40). */
img { display: block; max-width: 100%; max-height: 145mm; width: auto; height: auto;
      margin: 0 auto; border: 1px solid #dde4ec; }
code { font-family: Consolas,'Courier New',monospace; font-size: 9pt;
       background: #f1f4f7; padding: 1px 4px; border-radius: 3px; }
pre.ascii { font-family: Consolas,'D2Coding','Malgun Gothic',monospace; font-size: 9pt; line-height: 1.5;
            background: #f6f8fa; border: 1px solid #e1e7ee; border-radius: 4px; padding: 9px 12px;
            margin: 8px 0 12px; white-space: pre; overflow-x: hidden; page-break-inside: avoid; }
hr { border: 0; border-top: 1px solid #dde4ec; margin: 14px 0; }
"""

INLINE_CODE = re.compile(r"`([^`]+)`")
BOLD = re.compile(r"\*\*(.+?)\*\*")
ITALIC = re.compile("\\*([^*\\n]+?)\\*")
LINK = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")
IMAGE_LINE = re.compile(r"^!\[([^\]]*)\]\(([^)]+)\)$")
BOX = re.compile(r"[┌┐└┘├┤┬┴┼]")


def inline(text):
    """인라인 마크다운 -> HTML. 코드 조각을 먼저 빼 두어 그 안은 건드리지 않는다."""
    slots = []

    def stash(m):
        slots.append("<code>%s</code>" % _html.escape(m.group(1)))
        return "\x00%d\x00" % (len(slots) - 1)

    text = INLINE_CODE.sub(stash, text)
    text = _html.escape(text)
    text = BOLD.sub(r"<strong>\1</strong>", text)
    text = ITALIC.sub(r"<em>\1</em>", text)
    text = LINK.sub(r'<a href="\2">\1</a>', text)
    text = text.replace("\\~", "~").replace("\\*", "*").replace("\\_", "_")
    for i, frag in enumerate(slots):
        text = text.replace("\x00%d\x00" % i, frag)
    return text


def split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def is_sep(line):
    return bool(re.match(r"^\|?[\s:|-]+\|[\s:|-]*$", line.strip())) and "-" in line


def shrink(md):
    """PDF 에 넣을 그림만 줄여 둔다. 저장소의 원본 PNG 는 건드리지 않는다.

    CSS 가 그림 높이를 145mm 로 묶으므로 원본 해상도를 그대로 넣으면 보이지 않는 화소까지
    PDF 에 들어가 파일이 커진다(줄이기 전 14.7MB). Pillow 가 없으면 원본을 그대로 쓰고
    그 사실을 알린다 - 조용히 건너뛰지 않는다.
    """
    try:
        from PIL import Image
    except ImportError:
        print("Pillow 가 없어 그림을 줄이지 않는다. PDF 가 커진다.")
        return md
    cache = DOCS / "_pdf_img"
    cache.mkdir(exist_ok=True)
    out, n = md, 0
    links = [x.split(")")[0] for x in md.split("](")[1:]]
    for rel in sorted(set(r for r in links if r.endswith(".png"))):
        src = (DOCS / rel).resolve()
        if not src.is_file():
            sys.exit("그림이 없다: %s" % rel)
        dst = cache / (src.parent.parent.name + "_" + src.name)
        im = Image.open(src)
        w, h = im.size
        scale = min(1.0, MAX_W / w, MAX_H / h)
        if scale < 1.0:
            im = im.convert("RGB").resize((int(w * scale), int(h * scale)), Image.LANCZOS)
        im.convert("RGB").save(dst, "JPEG", quality=88, optimize=True)
        out = out.replace("(" + rel + ")", "(_pdf_img/" + dst.name + ")")
        n += 1
    print("그림 %d장을 PDF 용으로 줄임 (가로 %d·세로 %d 이하)" % (n, MAX_W, MAX_H))
    return out


def unwrap(md):
    """줄바꿈으로 감싸 쓴 문단을 한 줄로 잇는다.

    README 는 한 문단을 여러 줄에 나눠 쓴다. 줄마다 문단으로 바꾸면 **굵게** 가 줄을
    넘을 때 별표가 그대로 보이고, 문단 사이가 줄마다 벌어진다.
    """
    starts = ("#", ">", "|", "!", "-", "*", "+", "`")

    def special(ln):
        t = ln.strip()
        if not t or t.startswith(starts):
            return True
        if BOX.search(ln):
            return True
        head = t.split(". ")[0]
        return head.isdigit() and ". " in t     # 1. 2. 3. 번호 목록

    out, buf = [], ""
    for ln in md.split(chr(10)):
        if not ln.strip():
            if buf:
                out.append(buf)
                buf = ""
            out.append("")
        elif special(ln):
            if buf:
                out.append(buf)
            buf = ln.rstrip()
        else:
            buf = (buf + " " + ln.strip()) if buf else ln.rstrip()
    if buf:
        out.append(buf)
    return chr(10).join(out)


def convert(md):
    md = unwrap(md)
    lines = md.split("\n")
    out, i, first_h1 = [], 0, True
    while i < len(lines):
        raw = lines[i]
        line = raw.strip()

        if not line:
            i += 1
            continue

        if line.startswith("#"):
            level = len(line) - len(line.lstrip("#"))
            text = inline(line[level:].strip())
            if level == 1 and first_h1:
                out.append('<h1 class="title">%s</h1>' % text)
                first_h1 = False
            else:
                out.append("<h%d>%s</h%d>" % (min(level, 4), text, min(level, 4)))
            i += 1
            continue

        # 선으로 그린 도식: 들여쓰기와 줄바꿈을 그대로 둬야 모양이 유지된다
        if BOX.search(raw):
            buf = []
            while i < len(lines) and lines[i].strip():
                buf.append(lines[i])
                i += 1
            if len(buf) > 1:
                joined = chr(10).join(buf)
                out.append('<pre class="ascii">%s</pre>' % _html.escape(joined))
                continue
            line, raw, i = buf[0].strip(), buf[0], i - 1

        if line == "---":
            out.append("<hr>")
            i += 1
            continue

        # 표
        if line.startswith("|") and i + 1 < len(lines) and is_sep(lines[i + 1]):
            head = split_row(line)
            i += 2
            body = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                body.append(split_row(lines[i]))
                i += 1
            out.append("<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>" % (
                "".join("<th>%s</th>" % inline(c) for c in head),
                "".join("<tr>%s</tr>" % "".join("<td>%s</td>" % inline(c) for c in r) for r in body),
            ))
            continue

        # 그림: 캡션 문단(**[그림 n]** …) 과 이미지를 한 덩어리로 묶어 쪽이 갈리지 않게 한다
        cap = None
        if line.startswith("**[") and i + 1 < len(lines):
            nxt = i + 1
            while nxt < len(lines) and not lines[nxt].strip():
                nxt += 1
            if nxt < len(lines) and IMAGE_LINE.match(lines[nxt].strip()):
                cap, i = line, nxt
                line = lines[i].strip()

        m = IMAGE_LINE.match(line)
        if m:
            alt, src = m.group(1), m.group(2)
            parts = ['<figure>']
            if cap:
                parts.append('<div class="cap">%s</div>' % inline(cap))
            parts.append('<img src="%s" alt="%s">' % (src, _html.escape(alt)))
            parts.append("</figure>")
            out.append("".join(parts))
            i += 1
            continue

        if line.startswith("> "):
            buf = []
            while i < len(lines) and lines[i].strip().startswith("> "):
                buf.append(lines[i].strip()[2:])
                i += 1
            out.append("<blockquote><p>%s</p></blockquote>" % inline(" ".join(buf)))
            continue

        head = line.split(". ")[0]
        if head.isdigit() and ". " in line:
            buf = []
            while i < len(lines):
                t = lines[i].strip()
                h = t.split(". ")[0]
                if not (h.isdigit() and ". " in t):
                    break
                buf.append((h, t[len(h) + 2:]))
                i += 1
            out.append("<ol>%s</ol>" % "".join(
                '<li value="%s">%s</li>' % (n, inline(b)) for n, b in buf))
            continue

        if line.startswith("- "):
            buf = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                buf.append(lines[i].strip()[2:])
                i += 1
            out.append("<ul>%s</ul>" % "".join("<li>%s</li>" % inline(b) for b in buf))
            continue

        out.append("<p>%s</p>" % inline(line))
        i += 1
    return chr(10).join(out)


def find_chrome():
    for c in CHROME_CANDIDATES:
        if Path(c).exists():
            return c
    sys.exit("Chrome 을 찾지 못했다. CHROME_CANDIDATES 에 경로를 추가할 것.")


def main():
    md = shrink(MD.read_text(encoding="utf-8"))
    title = md.split(chr(10), 1)[0].lstrip("# ").strip()
    figs = md.count("![")
    HTML.write_text(
        "<!DOCTYPE html>" + chr(10) + '<html lang="ko"><head><meta charset="utf-8">' + chr(10) +
        "<title>%s</title>" % _html.escape(title) + chr(10) +
        "<style>%s</style></head><body>" % CSS + chr(10) +
        convert(md) + chr(10) + "</body></html>" + chr(10),
        encoding="utf-8",
    )
    subprocess.run([
        find_chrome(), "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
        "--print-to-pdf=%s" % PDF, HTML.as_uri(),
    ], check=True)
    pages = PDF.read_bytes().count(b"/Type /Page")
    print("그림 %d장" % figs)
    print("PDF:", PDF, PDF.stat().st_size, "bytes", pages, "쪽쯤")


if __name__ == "__main__":
    main()
