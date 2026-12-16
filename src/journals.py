"""Strand 4: fetch open-access articles from PMC and extract reported yields.

Only the matches (with 150 characters of context either side) are kept, not the XML.
Run: .venv/Scripts/python.exe -m src.journals fetch   (resumable)
"""
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "journals")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "round-yields-research"
JOURNALS = {
    "bjoc": '"Beilstein J Org Chem"[journal]',
    "molecules": '"Molecules"[journal]',
    "acs_omega": '"ACS Omega"[journal]',
}
NUM = r"(\d{1,3}(?:\.\d{1,2})?)"
PATTERNS = {
    "p1_pct_yield": re.compile(NUM + r"\s?%\s*yield", re.I),
    "p2_yield_colon": re.compile(r"\byield\s*[:=]?\s*" + NUM + r"\s?%", re.I),
    "p3_mass_mmol_pct": re.compile(r"\(\s*[\d.]+\s*m?g\s*,\s*[\d.]+\s*mmol\s*,\s*" + NUM + r"\s?%\s*\)", re.I),
}
WS = re.compile(r"[\s     ]+")


def get(url, tries=5):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": TOOL})
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:
            time.sleep(2 * (i + 1))
    raise RuntimeError("failed: " + url[:120])


def search_ids(term):
    """One search per publication year keeps each result under the 9,999 paging limit."""
    ids = []
    for yr in range(1995, 2027):
        q = urllib.parse.quote(f"{term} AND open access[filter] AND {yr}[pdat]")
        d = json.loads(get(f"{EUTILS}esearch.fcgi?db=pmc&retmode=json&retmax=9999&term={q}&tool={TOOL}"),
                       strict=False)
        got = d["esearchresult"]["idlist"]
        if int(d["esearchresult"]["count"]) > len(got):
            raise RuntimeError(f"{term} {yr}: more than 9,999 results")
        ids += got
        time.sleep(0.4)
    return sorted(set(ids))


def text_of(article_xml):
    body = re.search(r"<body[^>]*>(.*?)</body>", article_xml, re.S)
    if not body:
        return ""
    t = re.sub(r"<[^>]+>", " ", body.group(1))
    t = (t.replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">")
          .replace("&#x00025;", "%").replace("&#37;", "%"))
    return WS.sub(" ", t)


def extract(text):
    """Return list of (pattern, value_str, start, context)."""
    out = []
    for name, rx in PATTERNS.items():
        last = {}
        for m in rx.finditer(text):
            s = m.start(1)
            before = text[max(0, s - 3):s]
            if re.search(r"[-–—]\s*$|to\s*$", before):
                continue  # end of a range such as 80-90% yield
            v = m.group(1)
            if v in last and s - last[v] < 200:
                continue
            last[v] = s
            out.append((name, v, s, text[max(0, s - 150):s + 150]))
    return out


def meta(article_xml):
    pmc = re.search(r'<article-id pub-id-type="pmc[^"]*">(?:PMC)?(\d+)</article-id>', article_xml)
    am = re.search(r"<article-meta>(.*?)</article-meta>", article_xml, re.S)
    yr = re.search(r"<year>(\d{4})</year>", am.group(1)) if am else None
    return (pmc.group(1) if pmc else None), (int(yr.group(1)) if yr else None)


def fetch():
    os.makedirs(OUT, exist_ok=True)
    done_path = os.path.join(OUT, "done_ids.txt")
    done = set(open(done_path).read().split()) if os.path.exists(done_path) else set()
    for jkey, term in JOURNALS.items():
        id_path = os.path.join(OUT, f"ids_{jkey}.txt")
        if not os.path.exists(id_path):
            found = search_ids(term)
            with open(id_path, "w") as fh_ids:
                fh_ids.write("\n".join(found))
        ids = [i for i in open(id_path).read().split() if i not in done]
        print(jkey, "to fetch", len(ids), flush=True)
        with open(os.path.join(OUT, f"matches_{jkey}.jsonl"), "a", encoding="utf-8") as fh, \
                open(done_path, "a") as dh, \
                open(os.path.join(OUT, f"articles_{jkey}.jsonl"), "a", encoding="utf-8") as ah:
            for b in range(0, len(ids), 50):
                batch = ids[b:b + 50]
                xml = get(f"{EUTILS}efetch.fcgi?db=pmc&id={','.join(batch)}&tool={TOOL}")
                for art in re.findall(r"<article[\s>].*?</article>", xml, re.S):
                    pmc, yr = meta(art)
                    t = text_of(art)
                    ms = extract(t)
                    ah.write(json.dumps({"pmc": pmc, "year": yr, "chars": len(t), "n": len(ms)}) + "\n")
                    for name, v, s, ctx in ms:
                        fh.write(json.dumps({"pmc": pmc, "year": yr, "journal": jkey, "pattern": name,
                                             "value": v, "pos": s, "ctx": ctx}) + "\n")
                dh.write("\n".join(batch) + "\n")
                dh.flush(); fh.flush(); ah.flush()
                time.sleep(0.4)
                if b % 2000 == 0:
                    print(jkey, b, flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["fetch"]:
        fetch()
