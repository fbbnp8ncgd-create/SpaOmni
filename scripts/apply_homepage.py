"""Reapply the SpaOmni front page after pkgdown::build_site().

This project archive includes the R package source, vignette source files,
and the prebuilt pkgdown site and its configuration. This script preserves the
pkgdown navbar, search, page scripts, footer and existing internal links.
Run: python scripts/prepare_assets.py && python scripts/apply_homepage.py
"""
from pathlib import Path
from bs4 import BeautifulSoup
import shutil
ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / 'docs'
SRC = ROOT / 'site-src'
index = SITE / 'index.html'
if not index.exists(): raise FileNotFoundError(index)
html = BeautifulSoup(index.read_text(encoding='utf-8'), 'html.parser')
body = html.body
body_classes = list(body.get('class') or [])
if 'spaomni-landing' not in body_classes: body_classes.append('spaomni-landing')
body['class'] = body_classes
old_shell = html.select_one('.template-home')
if not old_shell:
    raise RuntimeError('pkgdown homepage shell not found; page structure may have changed')
old_shell['class'] = ['container-fluid','template-home','spaomni-home-shell']
row = old_shell.select_one(':scope > .row')
if row is None: raise RuntimeError('Homepage main row not found')
main = row.find('main', recursive=False)
if main is None: raise RuntimeError('Homepage main element not found')
main['class'] = ['col-12']
main.clear()
frag = BeautifulSoup((SRC/'home-body.html').read_text(encoding='utf-8'), 'html.parser')
for node in list(frag.contents):
    main.append(node)
for aside in row.find_all('aside',recursive=False):
    aside.decompose()
# Clean up stale duplicate header tags before inserting the new ones.
for tag in html.head.find_all('link',href='assets/home.css'):
    tag.decompose()
for tag in html.find_all('script',src='assets/home.js'):
    tag.decompose()
css = html.new_tag('link',rel='stylesheet',href='assets/home.css')
html.head.append(css)
script=html.new_tag('script',src='assets/home.js',defer='defer')
body.append(script)
html.title.string='SpaOmni — Spatial Transcriptomics, Proteomics & Multi-omics Analysis'
description=('SpaOmni is a modular, Seurat-based R toolkit for spatial transcriptomics, '
             'spatial proteomics and multimodal integration, with spatial niches, '
             'molecular characterization and consistent figure export.')
for meta in html.head.select('meta[name="description"],meta[property="og:description"]'):
    meta['content'] = description
for meta in html.head.select('meta[property="og:title"]'):
    meta['content'] = html.title.string
for meta in html.head.select('meta[property="og:image"]'):
    meta['content'] = 'https://fbbnp8ncgd-create.github.io/SpaOmni/assets/spaomni-framework-full.png'
if not html.head.select_one('meta[property="og:type"]'):
    html.head.append(html.new_tag('meta',attrs={'property':'og:type','content':'website'}))
if not html.head.select_one('meta[name="theme-color"]'):
    html.head.append(html.new_tag('meta',attrs={'name':'theme-color','content':'#ffffff'}))
(SITE/'assets').mkdir(exist_ok=True)
shutil.copy2(SRC/'home.css', SITE/'assets'/'home.css')
shutil.copy2(SRC/'home.js', SITE/'assets'/'home.js')
index.write_text('<!DOCTYPE html>\n'+str(html),encoding='utf-8')
# Keep pkgdown search consistent with the redesigned homepage headings.
import json
search_path=SITE/'search.json'
if search_path.exists():
    items=json.loads(search_path.read_text(encoding='utf-8'))
    homepage_url='https://fbbnp8ncgd-create.github.io/SpaOmni/index.html'
    original_home_urls={x.get('path') for x in items if isinstance(x.get('path'),str) and
                        x.get('path','').endswith('/SpaOmni/index.html')}
    if original_home_urls:
        homepage_url=sorted(original_home_urls)[0]
    items=[x for x in items if x.get('path')!=homepage_url]
    main_root=html.select_one('.spaomni-home')
    sections=[('so-hero-heading','SpaOmni spatial-omics toolkit'),
              ('platforms','Analysis platforms'),('framework','Analytical framework'),
              ('features','Workflow capabilities'),
              ('quick-start','Quick Start'),('documentation','Tutorials and API reference')]
    for sec_id,heading in sections:
        area=main_root.find(id=sec_id)
        if sec_id=='so-hero-heading': area=main_root.select_one('.so-hero')
        snippet=' '.join(area.get_text(' ',strip=True).split())[:1400] if area else ''
        items.append({'path':homepage_url,'id':sec_id,'dir':'',
                      'previous_headings':'','what':heading,'title':html.title.string,
                      'text':snippet,'code':''})
    search_path.write_text(json.dumps(items,ensure_ascii=False,separators=(',',':')),encoding='utf-8')
print('Updated',index,'bytes',index.stat().st_size)
