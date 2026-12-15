"""Check the two compiled editions using Poppler, the XeLaTeX logs and the aux files."""
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def output(*args):
    return subprocess.check_output(args, text=True)


def inspect(language, build):
    name = "ECE639_Final_Paper_" + language
    pdf = ROOT / (name + ".pdf")
    folder = build / language.lower()
    log = (folder / (name + ".log")).read_text()
    aux = (folder / (name + ".aux")).read_text()
    problems = r"undefined references|Warning:|Overfull|Underfull|Missing character|multiply defined|Error:"
    assert not re.search(problems, log, re.I), "Inspect the last pass of " + name + ".log"
    assert pdf.read_bytes() == (folder / pdf.name).read_bytes()
    pages = output("pdftotext", "-layout", pdf, "-").split("\f")[:-1]
    assert "612 x 792 pts (letter)" in output("pdfinfo", pdf) and len(pages) == 15
    assert all(len(t.split()) > 130 and "??" not in t and "\ufffd" not in t for t in pages)
    assert ("References" if language == "EN" else "Литература") in pages[10]
    for i, letter in enumerate("ABCD", start=11):
        assert re.search(r"^" + letter + r"\s+", pages[i], re.M)
    labels = re.findall(r"\\newlabel\{((?:eq|fig|tab|app):[\w-]+)\}\{\{([^}]+)\}\{([0-9]+)", aux)
    assert len(labels) == 13 + 8 + 7 + 4
    assert [int(p) for key, _, p in labels if key.startswith("eq:")] == [3]*5 + [4]*3 + [6, 7, 8, 8, 15]
    assert [int(p) for key, _, p in labels if key.startswith("tab:")] == [2, 4, 5, 8, 9, 13, 14]
    cited = {v for k in re.findall(r"\\citation\{(.*?)\}", aux) for v in k.split(",")}
    assert len(cited) == 11 and cited == set(re.findall(r"\\bibcite\{(.*?)\}", aux))
    captions = [(int(n), i) for i, t in enumerate(pages, 1) for n in re.findall(r"Figure (\d+)\.", t)]
    assert captions == list(enumerate([1, 2, 4, 5, 6, 7, 8, 9, 13, 14, 15], 1))
    fonts = output("pdffonts", pdf).splitlines()[2:]
    assert fonts and all(re.search(r"yes\s+yes\s+yes", line) for line in fonts)
    images = [line.split() for line in output("pdfimages", "-list", pdf).splitlines()[2:]
              if line.split()[2] == "image"]
    assert len(images) == 10 and min(int(row[12]) for row in images) >= 300
    urls = set(re.findall(r"https://[^\s]+", output("pdfinfo", "-url", pdf)))
    assert len(urls) == 6
    print(language, "PASS  10 + 1 + 4 US Letter pages, 11 figures, 7 tables, 13 numbered equations,")
    print("         11 references, 6 URLs, fonts embedded, clean final log")
    return labels, urls, [(row[0], row[3:5]) for row in images]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O so that checks remain active.")
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / ".build"
    assert inspect("EN", directory) == inspect("RU", directory), "Edition mismatch"
