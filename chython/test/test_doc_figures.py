# -*- coding: utf-8 -*-
#
#  Copyright 2026 Ramil Nugmanov <nougmanoff@protonmail.com>
#  This file is part of chython.
#
#  chython is free software; you can redistribute it and/or modify
#  it under the terms of the GNU Lesser General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
"""Check documentation figure references and render their samples.

Run `python docs/figures.py --check` on the host used to regenerate the figures.
Native layout can change the SVG element order and bond drawing across compilers.
"""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from xml.etree.ElementTree import fromstring
from pytest import approx, mark, skip


def _doc_root():
    """``docs/`` beside the repository's ``chython/``, or ``None`` in an installed package."""
    for parent in Path(__file__).resolve().parents:
        if (parent / 'chython').is_dir() and (parent / 'docs').is_dir():
            return parent / 'docs'
    return None


def _figures():
    """``docs/figures.py`` as a module, loaded by path -- ``docs/`` is not a package and never will be."""
    root = _doc_root()
    if root is None or not (root / 'figures.py').is_file():
        skip('no docs/figures.py beside this package -- an installed copy, not a checkout')
    spec = spec_from_file_location('_doc_figures', root / 'figures.py')
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _pages_with_figures():
    """Cheap text match rather than `items()`: this runs at collection, where a skip is an error.

    `encoding='utf-8'` on every read here and below: the sources are UTF-8 and `read_text` without it
    asks the locale, which is cp1252 on Windows -- and `docs/depiction.rst` holds a `⁻`, so the default
    turns collection of this module into an error rather than a test result.
    """
    root = _doc_root()
    if root is None:
        return []
    return sorted(p for p in root.glob('*.rst')
                  if '.. figure:: images/' in (text := p.read_text(encoding='utf-8'))
                  or ':file: scenes/' in text)


@mark.parametrize('page', [p.name for p in _pages_with_figures()] or ['<no docs/>'])
def test_every_referenced_figure_exists(page):
    """The cheap half: a missing file renders as a broken image and Sphinx only warns.

    Every referenced file, including one whose sample this host skips: a `:skipif:` says the sample
    cannot run here, not that the picture is optional -- the page shows it to every reader.
    """
    root = _doc_root()
    if root is None:
        skip('no docs/ beside this package -- an installed copy, not a checkout')
    figures = _figures()

    missing = [f'{page}:{line} -> {figures.target(kind, name).relative_to(root).as_posix()}'
               for kind, name, line, _ in figures.items(root / page)
               if kind in figures._ASSETS and not figures.target(kind, name).is_file()]
    assert not missing, ('these figures are referenced and not committed; run `python docs/figures.py`: '
                         f'{", ".join(missing)}')


def test_no_committed_image_is_unreferenced():
    """A file no page shows is one no sample can keep true, so it is a stale artefact."""
    root = _doc_root()
    if root is None:
        skip('no docs/ beside this package -- an installed copy, not a checkout')
    figures = _figures()

    orphans = []
    for kind, asset in figures._ASSETS.items():
        directory = root / asset.directory
        if not directory.is_dir():
            continue
        referenced = {name for page in root.glob('*.rst')
                      for k, name, _, _ in figures.items(page) if k == kind}
        orphans.extend(f'{asset.directory}/{p.name}' for p in sorted(directory.glob(f'*{asset.suffix}'))
                       if p.stem not in referenced)
    assert not orphans, f'no page references these; delete them: {", ".join(orphans)}'


def test_the_comparison_still_separates_noise_from_a_different_drawing():
    """The control, and the one thing here whose failure mode is a green module.

    ``same_drawing`` is what every assertion below reads, so a comparison that answered ``None`` for
    anything would pass every page while comparing nothing -- and unlike a byte test it cannot be
    inspected by reading it.  The four cases are the four verdicts it has to give.
    """
    figures = _figures()
    svg = '<path d="M -1.4290 2.0 L 0.5 1.0" fill="#000000"/>'

    # the print boundary, which is what the tolerance exists to absorb: one four-decimal step
    assert figures.same_drawing(svg, svg) is None
    assert figures.same_drawing(svg, svg.replace('-1.4290', '-1.4289')) is None
    # a layout that took the other branch of a tie: most of a bond length, and reported as a number
    assert figures.same_drawing(svg, svg.replace('-1.4290', '-0.6040')) == approx(0.825)
    # not a number at all: a different element, a lost path, a changed style
    assert figures.same_drawing(svg, svg.replace('fill', 'stroke')) == float('inf')
    assert figures.same_drawing(svg, svg.replace(' L 0.5 1.0', '')) == float('inf')


def test_the_content_comparison_drops_the_geometry_and_nothing_else():
    """The second control, for the tier a host that did not render the file is held to.

    ``same_content`` answering ``True`` too easily is the failure mode with no symptom: every page would
    pass while only the geometry differed, which is the one thing it is allowed to ignore.
    """
    figures = _figures()
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 4 2"><path d="M 0 0 L 1 1" '
           'fill="none" stroke="#000000"/><text x="1" y="1" text-anchor="end">O</text></svg>')

    # the geometry, including which side of an atom its label sits on
    assert figures.same_content(svg, svg)
    assert figures.same_content(svg, svg.replace('M 0 0 L 1 1', 'M 0 0 L 0.7 1.3'))
    assert figures.same_content(svg, svg.replace(' text-anchor="end"', ''))
    # everything else: a label, an element, a style, a colour
    assert not figures.same_content(svg, svg.replace('>O<', '>N<'))
    assert not figures.same_content(svg, svg.replace('<text x="1" y="1" text-anchor="end">O</text>', ''))
    assert not figures.same_content(svg, svg.replace('stroke="#000000"', 'stroke="#0000cc"'))
    assert not figures.same_content(svg, svg.replace('fill="none"', 'fill="#000000"'))
    # a scene is an HTML fragment: unparsable is not a match, or two of them would pass as one drawing
    assert not figures.same_content('<div>a scene', '<div>a scene')


@mark.parametrize('page', [p.name for p in _pages_with_figures()] or ['<no docs/>'])
def test_every_figure_sample_renders(page):
    root = _doc_root()
    if root is None:
        skip('documentation is absent from the installation')
    from chython.depict.layout.molecule import ctx

    figures = _figures()
    try:
        rendered = figures.render(root / page)
    except ImportError as exc:
        if ctx is None and str(exc) == 'quickjs is not installed or broken':
            skip('QuickJS is required to render this page')
        raise
    for (kind, name), text in rendered.items():
        if text is None:
            continue
        if kind == 'figure':
            assert fromstring(text).tag == '{http://www.w3.org/2000/svg}svg', name
        else:
            assert '<x3d' in text.lower() and '<scene' in text.lower(), name
