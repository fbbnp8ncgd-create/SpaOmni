"""Build responsive, non-destructive thumbnails from SpaOmni's supplied result figures."""
from pathlib import Path
from PIL import Image, ImageOps
import shutil
ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / 'docs' / 'articles' / 'figures'
ASSETS = ROOT / 'docs' / 'assets'
THUMBS = ASSETS / 'thumbs'
THUMBS.mkdir(parents=True, exist_ok=True)
FRAMEWORK = ROOT / 'SpaOmni_Figure1 (1)_00.png'
if not FRAMEWORK.exists():
    raise FileNotFoundError(FRAMEWORK)
shutil.copy2(FRAMEWORK, ASSETS / 'spaomni-framework-full.png')

def thumbnail(src, out, max_dim=1040, quality=82):
    im = Image.open(src).convert('RGB')
    im.thumbnail((max_dim, max_dim), Image.Resampling.LANCZOS)
    im.save(out, 'WEBP', quality=quality, method=6)

thumbnail(FRAMEWORK, ASSETS / 'spaomni-framework-preview.webp', 1920, 88)
figures = {
    'st-niche': '06_st_niche_spatial.png',
    'st-markers': '06_st_niche_rna_heatmap.png',
    'st-dotplot': '06_st_niche_rna_dotplot.png',
    'sp-annotation': '12_sp_annotation_spatial.png',
    'sp-niche': '14_sp_niche_spatial.png',
    'sp-markers': '14_sp_niche_protein_heatmap.png',
    'mo-registration': '16_mo_registration.png',
    'mo-joint': '16_mo_joint_niche_spatial.png',
    'mo-correlation': '16_mo_correlation_scatter.png'
}
for dest, src in figures.items():
    path = FIGS / src
    if not path.is_file(): raise FileNotFoundError(path)
    thumbnail(path, THUMBS / f'{dest}.webp', 920, 83)
print('Prepared image assets:', *(f'{p.name} ({p.stat().st_size//1024} KB)' for p in (ASSETS / 'spaomni-framework-preview.webp', *THUMBS.glob('*.webp'))), sep='\n - ')
