"""Give every page a description for search engines, and the site a sitemap.

A search engine shows the `description` of a page under its title, and a program that answers from a search reads it
first: without one, a page is known by its title alone. The description of a page is its first paragraph, so each
guide opens with a sentence that says what it holds. The sitemap lists every page under the published address
(`html_baseurl`), so that the pages reached only through other pages (the benchmark results) are found too.
"""
from html import escape
from pathlib import Path

from docutils import nodes

# A description longer than this is cut by the search engines; the cut is made at a word.
DESCRIPTION_LENGTH = 300


def description_of(doctree):
    """The first paragraph of a page as one line, cut at a word within DESCRIPTION_LENGTH characters."""
    for paragraph in doctree.findall(nodes.paragraph):
        text = " ".join(paragraph.astext().split())
        if not text:
            continue
        if len(text) > DESCRIPTION_LENGTH:
            text = text[:DESCRIPTION_LENGTH].rsplit(" ", 1)[0].rstrip(",;:") + " …"
        return text
    return ""


def add_description(app, pagename, templatename, context, doctree):
    # The pages made without a source (the search page, the indices) have no document tree.
    if doctree is None:
        return
    description = description_of(doctree)
    if description:
        context["metatags"] = context.get("metatags", "") + (
            '<meta name="description" content="%s" />\n' % escape(description, quote=True))


def write_sitemap(app, exception):
    base = app.config.html_baseurl
    if exception is not None or app.builder.format != "html" or not base:
        return
    # The root page is published at the address of the site itself.
    addresses = [base if name == app.config.root_doc else base + name + ".html" for name in sorted(app.env.found_docs)]
    lines = ['<?xml version="1.0" encoding="UTF-8"?>', '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">']
    lines += ["  <url><loc>%s</loc></url>" % escape(address) for address in addresses]
    lines.append("</urlset>")
    Path(app.outdir, "sitemap.xml").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def setup(app):
    app.connect("html-page-context", add_description)
    app.connect("build-finished", write_sitemap)
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
