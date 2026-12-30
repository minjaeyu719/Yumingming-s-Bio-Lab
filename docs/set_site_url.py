#!/usr/bin/env python3
"""Update docs/sitemap.xml and docs/robots.txt with your live GitHub Pages base URL.
Usage: python docs/set_site_url.py https://<username>.github.io/pipette-pipeline-code
"""
import sys, os
from datetime import date

if len(sys.argv) != 2 or not sys.argv[1].startswith("http"):
    print("Usage: python docs/set_site_url.py https://<username>.github.io/pipette-pipeline-code")
    sys.exit(1)

base = sys.argv[1].rstrip("/")
docs_dir = os.path.dirname(os.path.abspath(__file__))
today = date.today().isoformat()

pages = ["/", "/benchmarks.html", "/code-bench.html", "/llms.txt", "/llms-full.txt"]
urls = "\n".join(
    f"  <url><loc>{base}{p}</loc><lastmod>{today}</lastmod></url>" for p in pages
)
sitemap = f"""<?xml version="1.0" encoding="UTF-8"?>
<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">
{urls}
</urlset>
"""
with open(os.path.join(docs_dir, "sitemap.xml"), "w", encoding="utf-8", newline="\n") as f:
    f.write(sitemap)

rob_path = os.path.join(docs_dir, "robots.txt")
rob = open(rob_path, encoding="utf-8").read()
lines = [l for l in rob.splitlines() if not l.startswith("Sitemap:") and not l.startswith("# Sitemap:")]
lines.append(f"Sitemap: {base}/sitemap.xml")
with open(rob_path, "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(lines) + "\n")

print(f"Updated sitemap.xml and robots.txt for {base}")
