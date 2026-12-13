"""Check local asset and navigation link targets in a prebuilt pkgdown site.

Usage: python scripts/audit_static_site.py
External links (GitHub, package registries) are reported as out of scope.
"""
from pathlib import Path
from bs4 import BeautifulSoup
from urllib.parse import urlsplit, unquote
import collections
ROOT=Path(__file__).resolve().parents[1]
SITE=ROOT/'docs'
broken=[]; pages=0; links=0
for path in SITE.rglob('*.html'):
    pages+=1
    soup=BeautifulSoup(path.read_text(encoding='utf-8',errors='replace'),'html.parser')
    for tag,attr in [('a','href'),('img','src'),('script','src'),('link','href')]:
        for t in soup.find_all(tag):
            uri=t.get(attr,'')
            if not uri or uri.startswith(('#','data:','mailto:','javascript:')):continue
            parts=urlsplit(uri)
            if parts.scheme or parts.netloc:continue
            if parts.path.startswith('/'):
                target=SITE/unquote(parts.path.lstrip('/'))
            else:
                target=path.parent/unquote(parts.path)
            links+=1
            if not target.is_file() and not target.is_dir():
                broken.append((str(path.relative_to(SITE)),uri))
print(f'Checked {pages} HTML pages and {links} local links.')
print(f'Broken local links: {len(broken)}')
for a,b in broken[:40]:print('BROKEN',a,'=>',b)
if broken:raise SystemExit(1)
