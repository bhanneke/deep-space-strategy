# Build the Deep Space Strategy site into docs/ for GitHub Pages: the landing page and the forwarding page that sends the
# old map addresses to solmaps (https://solmaps.deepspacestrategy.org/), where the maps live since 2026-10-31.
import pathlib, shutil

root = pathlib.Path(__file__).resolve().parent.parent
docs = root / 'docs'
docs.mkdir(exist_ok=True)

def wrap(html):
    # pages are written without a document skeleton; standalone hosting needs one
    head = ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover"></head><body>\n')
    return head + html + '\n</body></html>\n'

(docs / 'index.html').write_text(wrap((root / 'site' / 'index.html').read_text()))
for page in ('library.html', 'research.html', 'parameters.html', 'routes.html', 'trade-network.html', 'security.html', 'wallpapers.html'):
    (docs / page).write_text(wrap((root / 'site' / page).read_text()))
shutil.copy(root / 'site' / 'wallpaper.html', docs / 'wallpaper.html')   # full document; the daily workflow renders it to docs/wallpaper/*.png
# refreshed by site/build_library.py, site/fetch_orbits.py and site/build_research.py
for data in ('library.json', 'orbits.json', 'research.json', 'candidates.json', 'parameters.json', 'routes.json', 'security.json', 'topics.json', 'stats.json', 'llms.txt'):
    shutil.copy(root / 'site' / data, docs / data)
shutil.rmtree(docs / 'research', ignore_errors=True)   # detail shards from site/build_research.py
shutil.copytree(root / 'site' / 'research', docs / 'research')
shutil.copy(root / 'site' / '404.html', docs / '404.html')
shutil.copy(root / 'site' / 'page.css', docs / 'page.css')
(docs / '.nojekyll').write_text('')
(docs / 'CNAME').write_text('deepspacestrategy.org\n')   # GitHub Pages custom domain
for p in sorted(docs.iterdir()):
    print(f'{p.name:24s} {p.stat().st_size:>10,d} bytes')
