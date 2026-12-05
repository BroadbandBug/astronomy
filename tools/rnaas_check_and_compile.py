"""
Check an RNAAS draft against the journal limits and compile it with Tectonic.

Usage: python tools/rnaas_check_and_compile.py <project>/paper
Set TECTONIC_EXE to the tectonic binary if it is not on PATH.
Limits: abstract <= 150 words, total <= 1500 words, at most one figure/table float.
"""
import os
import re
import subprocess
import sys
from pathlib import Path


def rendered_text(tex: str) -> str:
    tex = re.sub(r"(?<!\\)%.*", "", tex)
    tex = re.sub(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", " ", tex, flags=re.S)
    tex = re.sub(r"\\cite[tp]?(\[[^\]]*\])*\{([^}]*)\}", lambda m: " ".join("Author 2026" for _ in m.group(2).split(",")), tex)
    tex = re.sub(r"\\documentclass(\[[^\]]*\])?\{[^}]*\}", "", tex)
    tex = re.sub(r"\\(begin|end)\{[^}]*\}(\[[^\]]*\])?", " ", tex)
    tex = re.sub(r"\\(plotone|label|correspondingauthor|keywords)\{[^}]*\}", " ", tex)
    tex = re.sub(r"\\ref\{[^}]*\}", "1", tex)
    tex = re.sub(r"\\url\{([^}]*)\}", r"\1", tex)
    for _ in range(6):
        tex = re.sub(r"\\[a-zA-Z]+\*?\{([^{}]*)\}", r" \1 ", tex)
    tex = tex.replace("$", " ").replace(r"\,", " ").replace("~", " ")
    tex = re.sub(r"\\[a-zA-Z]+", " ", tex)
    return re.sub(r"[{}^_]", " ", tex)


def count_words(s: str) -> int:
    s = re.sub(r"[-–—/+×=<>]", " ", s)
    return len([w for w in s.split() if any(c.isalnum() for c in w)])


def main(paper_dir: str) -> None:
    paper = Path(paper_dir)
    raw = (paper / "rnaas_note.tex").read_text(encoding="utf-8")
    assert raw.count("{") == raw.count("}"), "brace mismatch"
    floats = len(re.findall(r"\\begin\{(figure|table|deluxetable)\*?\}", raw))
    abstract = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", raw, flags=re.S).group(1)
    n_abs, n_tot = count_words(rendered_text(abstract)), count_words(rendered_text(raw))
    print(f"floats={floats} abstract={n_abs} words total={n_tot} words")
    assert floats <= 1 and n_abs <= 150 and n_tot <= 1500, "RNAAS limits exceeded"
    for bad in ("GPU", "CUDA", "RTX", "4090"):
        assert bad not in raw, f"hardware mention '{bad}' in manuscript"
    exe = os.environ.get("TECTONIC_EXE", "tectonic")
    proc = subprocess.run([exe, "rnaas_note.tex"], cwd=paper, capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout[-3000:], proc.stderr[-3000:])
        raise SystemExit(proc.returncode)
    print(f"compiled {paper / 'rnaas_note.pdf'}")


if __name__ == "__main__":
    main(sys.argv[1])
