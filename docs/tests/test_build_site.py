import tempfile
import unittest
from pathlib import Path
import re
import shutil
import struct
from xml.etree import ElementTree
import zlib

from build_site import (
    BuildError,
    build,
    collect_figures,
    make_svg_transparent,
    rewrite_repository_links,
    split_manuscript,
    stage_figure_assets,
    wrap_figures,
)


REPO = "https://github.com/example/common-densoviruses"


class ManuscriptParsingTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.fixture_root = Path(self.temporary_directory.name)
        (self.fixture_root / "notes.txt").write_text("notes\n", encoding="utf-8")
        (self.fixture_root / "results").mkdir()

    def tearDown(self):
        self.temporary_directory.cleanup()

    def test_split_manuscript_extracts_masthead(self):
        source = """# Test title

Alice Example<sup>1</sup>, Bob Example<sup>2*</sup>

<sup>1</sup> First Institute<br>
<sup>2*</sup> Corresponding author: <bob@example.org>

## Introduction

Opening paragraph.
"""
        manuscript = split_manuscript(source)
        self.assertEqual(manuscript.title, "Test title")
        self.assertIn("Alice Example", manuscript.authors_html)
        self.assertIn("First Institute", manuscript.affiliations_html)
        self.assertTrue(manuscript.body_markdown.startswith("## Introduction"))

    def test_rewrite_repository_links_distinguishes_files_and_directories(self):
        rendered = (
            '<a href="notes.txt">file</a> <a href="results">directory</a> '
            '<a href="https://example.org">external</a> '
            '<a href="mailto:a@example.org">mail</a> <a href="#figure-1">anchor</a>'
        )
        rewritten = rewrite_repository_links(rendered, self.fixture_root, REPO)
        self.assertIn(f'{REPO}/blob/main/notes.txt', rewritten)
        self.assertIn(f'{REPO}/tree/main/results', rewritten)
        self.assertIn('href="https://example.org"', rewritten)
        self.assertIn('href="mailto:a@example.org"', rewritten)
        self.assertIn('href="#figure-1"', rewritten)

    def test_rewrite_repository_links_preserves_dot_prefixed_paths(self):
        """A leading dot in a repository filename must survive URL rewriting."""
        (self.fixture_root / ".metadata").write_text("metadata\n", encoding="utf-8")

        rewritten = rewrite_repository_links(
            '<a href="./.metadata">metadata</a>', self.fixture_root, REPO
        )

        self.assertIn(f'href="{REPO}/blob/main/.metadata"', rewritten)

    def test_rewrite_repository_links_preserves_query_and_fragment(self):
        """Repository links must retain browser-visible query and fragment components."""
        rewritten = rewrite_repository_links(
            '<a href="notes.txt?download=1&amp;format=raw#details">notes</a>',
            self.fixture_root,
            REPO,
        )

        self.assertIn(
            f'href="{REPO}/blob/main/notes.txt?download=1&amp;format=raw#details"',
            rewritten,
        )

    def test_rewrite_repository_links_rejects_missing_targets(self):
        """Malformed Markdown cannot be published as a nonexistent repository blob."""
        with self.assertRaisesRegex(BuildError, "missing repository target"):
            rewrite_repository_links(
                '<a href="[Citation](https://example.org)">citation</a>',
                self.fixture_root,
                REPO,
            )

    def test_rewrite_repository_links_rejects_paths_outside_repository(self):
        """Parent-relative and root-relative links must not escape the repository root."""
        for href in ("../notes.txt", "/notes.txt", "%2e%2e/notes.txt"):
            with self.subTest(href=href):
                with self.assertRaisesRegex(BuildError, "outside the repository"):
                    rewrite_repository_links(
                        f'<a href="{href}">notes</a>', self.fixture_root, REPO
                    )


class TransparentSvgTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.fixture_root = Path(self.temporary_directory.name)
        self.source = self.fixture_root / "source.svg"
        self.destination = self.fixture_root / "output.svg"

    def tearDown(self):
        self.temporary_directory.cleanup()

    def write_svg(self, contents: str) -> Path:
        self.source.write_text(contents, encoding="utf-8")
        return self.source

    def test_removes_only_direct_full_canvas_white_rect(self):
        """Removing the direct canvas background must retain scientific marks."""
        source = self.write_svg(
            '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="60">'
            '<rect x="0" y="0" width="100" height="60" fill="white"/>'
            '<rect x="10" y="10" width="20" height="20" fill="#163139"/>'
            "</svg>"
        )

        make_svg_transparent(source, self.destination)

        root = ElementTree.parse(self.destination).getroot()
        self.assertEqual(len(list(root)), 1)
        self.assertEqual(list(root)[0].attrib["fill"], "#163139")

    def test_removes_background_group_with_inherited_white_fill(self):
        """A white background-only group must be removed as one unit."""
        source = self.write_svg(
            '<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="60px">'
            '<g style="fill: #fff"><rect x="0" y="0" width="100" height="60"/></g>'
            '<rect x="10" y="10" width="20" height="20" fill="#163139"/>'
            "</svg>"
        )

        make_svg_transparent(source, self.destination)

        root = ElementTree.parse(self.destination).getroot()
        self.assertEqual(len(list(root)), 1)
        self.assertEqual(list(root)[0].attrib["fill"], "#163139")

    def test_removes_igv_percent_canvas_backdrop_with_default_origin(self):
        """The IGV root backdrop is the sole safe percentage-dimension exception."""
        source = self.write_svg(
            '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="60">'
            '<rect id="svg_output_backdrop" width="100%" height="100%" fill="white"/>'
            '<rect x="10" y="10" width="20" height="20" fill="#163139"/>'
            "</svg>"
        )

        make_svg_transparent(source, self.destination)

        root = ElementTree.parse(self.destination).getroot()
        self.assertEqual(len(list(root)), 1)
        self.assertEqual(list(root)[0].attrib["fill"], "#163139")

    def test_rejects_unsafe_igv_percentage_backdrop_variants(self):
        """Only the exact root-level IGV 100%-canvas signature is removable."""
        unsafe_backdrops = {
            "missing ID": '<rect width="100%" height="100%" fill="white"/>',
            "wrong ID": (
                '<rect id="other_backdrop" width="100%" height="100%" fill="white"/>'
            ),
            "nested below root": (
                '<g><rect id="svg_output_backdrop" width="100%" height="100%" '
                'fill="white"/></g>'
            ),
            "nonzero x origin": (
                '<rect id="svg_output_backdrop" x="1" width="100%" height="100%" '
                'fill="white"/>'
            ),
            "nonzero y origin": (
                '<rect id="svg_output_backdrop" y="1" width="100%" height="100%" '
                'fill="white"/>'
            ),
            "partial width": (
                '<rect id="svg_output_backdrop" width="99%" height="100%" fill="white"/>'
            ),
            "partial height": (
                '<rect id="svg_output_backdrop" width="100%" height="50%" fill="white"/>'
            ),
            "other percentage geometry": (
                '<rect id="svg_output_backdrop" width="100.0%" height="100%" '
                'fill="white"/>'
            ),
        }

        for label, backdrop in unsafe_backdrops.items():
            with self.subTest(label=label):
                self.destination.unlink(missing_ok=True)
                source = self.write_svg(
                    '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="60">'
                    f"{backdrop}"
                    '<rect x="10" y="10" width="20" height="20" fill="#163139"/>'
                    "</svg>"
                )
                with self.assertRaises(BuildError):
                    make_svg_transparent(source, self.destination)
                self.assertFalse(self.destination.exists())

    def test_rejects_svg_without_expected_canvas_background(self):
        """A small white annotation must never be mistaken for a background."""
        source = self.write_svg(
            '<svg xmlns="http://www.w3.org/2000/svg" width="100" height="60">'
            '<rect x="10" y="10" width="20" height="20" fill="white"/>'
            "</svg>"
        )

        with self.assertRaises(BuildError):
            make_svg_transparent(source, self.destination)

        self.assertFalse(self.destination.exists())

    def test_rejects_non_svg_xml_without_publishing_destination(self):
        """A matching rectangle in arbitrary XML must not become a figure asset."""
        source = self.write_svg(
            '<document width="100" height="60">'
            '<rect x="0" y="0" width="100" height="60" fill="white"/>'
            "</document>"
        )

        with self.assertRaises(BuildError):
            make_svg_transparent(source, self.destination)

        self.assertFalse(self.destination.exists())


class FigureCollectionTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.fixture_root = Path(self.temporary_directory.name)
        (self.fixture_root / "figures").mkdir()
        (self.fixture_root / "figures" / "one.svg").write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1">'
            '<rect x="0" y="0" width="1" height="1" fill="white"/></svg>',
            encoding="utf-8",
        )

    def tearDown(self):
        self.temporary_directory.cleanup()

    def test_collects_allowed_labels_and_stages_transparent_assets(self):
        """The manuscript figure syntax yields stable published asset paths."""
        markdown_text = "![Figure 5A](figures/one.svg)"

        figures = collect_figures(markdown_text, self.fixture_root)
        staged = stage_figure_assets(figures, self.fixture_root / "site")

        self.assertEqual(figures[0].label, "Figure 5A")
        self.assertEqual(figures[0].asset_name, "figure-5a.svg")
        self.assertEqual(staged, {"figures/one.svg": "assets/figures/figure-5a.svg"})
        published = self.fixture_root / "site" / "assets" / "figures" / "figure-5a.svg"
        self.assertTrue(published.is_file())
        self.assertEqual(len(list(ElementTree.parse(published).getroot())), 0)

    def test_rejects_duplicate_figure_sources(self):
        """One scientific SVG cannot silently represent two manuscript figures."""
        markdown_text = "![Figure 1](figures/one.svg)\n![Figure 2A](figures/one.svg)"

        with self.assertRaises(BuildError):
            collect_figures(markdown_text, self.fixture_root)


class RepositoryContractTests(unittest.TestCase):
    """Protect the committed GitHub Pages manuscript surface."""

    def test_real_manuscript_publishes_all_figures_and_preserves_viewers(self):
        """Missing or stale committed output must fail before a rebuild can hide it."""
        repository_root = Path(__file__).resolve().parents[2]
        docs = repository_root / "docs"
        expected_labels = [
            "Figure 1", "Figure 2A", "Figure 2B", "Figure 3", "Figure 4", "Figure 5A",
            "Figure 5B", "Figure 6", "Figure 7A", "Figure 7B",
        ]
        expected_assets = [
            "figure-1.svg", "figure-2a.svg", "figure-2b.svg", "figure-3.svg", "figure-4.svg",
            "figure-5a.svg", "figure-5b.svg", "figure-6.svg", "figure-7a.svg",
            "figure-7b.svg",
        ]
        viewer_routes = [
            "01-air-samples-tgs",
            "01-air-samples-vsp",
            "02-sra-mining",
            "04-skin-microbiome",
            "05-cameroonian-plasma",
            "06-belgian-air",
            "07-minor-air",
        ]

        figures = collect_figures(
            (repository_root / "README.md").read_text(encoding="utf-8"), repository_root
        )
        self.assertEqual([figure.label for figure in figures], expected_labels)
        self.assertTrue(all(figure.source.is_file() for figure in figures))
        self.assertTrue(all((docs / route / "index.html").is_file() for route in viewer_routes))

        # Check the committed artifact first: this deliberately precedes build().
        published_assets = docs / "assets" / "figures"
        self.assertEqual(
            sorted(asset.name for asset in published_assets.glob("*.svg")), expected_assets
        )
        committed_page = (docs / "index.html").read_text(encoding="utf-8")
        self.assertEqual(committed_page.count('<figure class="ds-figure" id="figure-'), 10)

        output = build(repository_root, docs)
        rebuilt_page = output.read_text(encoding="utf-8")
        self.assertEqual(output, docs / "index.html")
        self.assertEqual(committed_page, rebuilt_page)
        for route in viewer_routes:
            with self.subTest(route=route):
                self.assertIn(f'href="{route}/"', rebuilt_page)
                viewer = (docs / route / "index.html").read_text(encoding="utf-8")
                self.assertIn('href="../"', viewer)
                self.assertIn('class="ds-band"', viewer)
                self.assertIn('class="ds-title"', viewer)
                self.assertIn('class="browser-frame"', viewer)
                for css in ("tokens", "components", "site"):
                    self.assertIn(f'href="../assets/css/{css}.css"', viewer)
                    self.assertIn(f'href="assets/css/{css}.css"', rebuilt_page)

    def test_real_manuscript_publishes_all_viewer_urls_and_valid_citations(self):
        """Committed and rebuilt manuscripts must retain every viewer and both citations."""
        repository_root = Path(__file__).resolve().parents[2]
        docs = repository_root / "docs"
        expected_viewer_urls = [
            "https://dholab.github.io/common-densoviruses/01-air-samples-tgs/",
            "https://dholab.github.io/common-densoviruses/01-air-samples-vsp/",
            "https://dholab.github.io/common-densoviruses/02-sra-mining/",
            "https://dholab.github.io/common-densoviruses/04-skin-microbiome/",
            "https://dholab.github.io/common-densoviruses/05-cameroonian-plasma/",
            "https://dholab.github.io/common-densoviruses/06-belgian-air/",
        ]
        expected_citation_urls = [
            "https://www.medrxiv.org/content/10.1101/2025.10.21.25338488v1",
            "https://doi.org/10.1101/2025.09.22.25336185",
        ]

        committed_page = (docs / "index.html").read_text(encoding="utf-8")
        for url in expected_viewer_urls:
            with self.subTest(artifact="committed", url=url):
                self.assertEqual(committed_page.count(f'href="{url}"'), 1)
        committed_methods = next(
            line for line in committed_page.splitlines()
            if "essentially as previously described" in line
        )
        for url in expected_citation_urls:
            with self.subTest(artifact="committed methods", url=url):
                self.assertEqual(committed_methods.count(f'href="{url}"'), 1)

        rebuilt_page = build(repository_root, docs).read_text(encoding="utf-8")
        for url in expected_viewer_urls:
            with self.subTest(artifact="rebuilt", url=url):
                self.assertEqual(rebuilt_page.count(f'href="{url}"'), 1)
        rebuilt_methods = next(
            line for line in rebuilt_page.splitlines()
            if "essentially as previously described" in line
        )
        for url in expected_citation_urls:
            with self.subTest(artifact="rebuilt methods", url=url):
                self.assertEqual(rebuilt_methods.count(f'href="{url}"'), 1)


class PageRenderingTests(unittest.TestCase):
    def setUp(self):
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.fixture_root = Path(self.temporary_directory.name)
        self.docs = self.fixture_root / "docs"
        self.docs.mkdir()

    def tearDown(self):
        self.temporary_directory.cleanup()

    def write_complete_fixture(self, template: str | None = None) -> None:
        if template is None:
            docs = Path(__file__).resolve().parents[1]
            template = (docs / "template.html").read_text(encoding="utf-8")
            shutil.copytree(docs / "assets" / "css", self.docs / "assets" / "css")
            shutil.copy(docs / "assets" / "favicon.svg", self.docs / "assets")
            for viewer in docs.glob("*/index.html"):
                (self.docs / viewer.parent.name).mkdir()
        labels = [
            "Figure 1", "Figure 2A", "Figure 2B", "Figure 3", "Figure 4", "Figure 5A",
            "Figure 5B", "Figure 6", "Figure 7A", "Figure 7B",
        ]
        manuscript = [
            "# Fixture manuscript",
            "",
            "Alice Example<sup>1*</sup>",
            "",
            "<sup>1</sup> Example Institute",
            "",
            "## Introduction",
            "",
            "Opening evidence paragraph.",
        ]
        for number, label in enumerate(labels, start=1):
            source = f"figures/{number}.svg"
            svg = self.fixture_root / source
            svg.parent.mkdir(parents=True, exist_ok=True)
            svg.write_text(
                '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1">'
                '<rect x="0" y="0" width="1" height="1" fill="white"/></svg>',
                encoding="utf-8",
            )
            manuscript.extend([
                "", f"![{label}]({source})", "", f"> **{label}.** Caption {number}.",
            ])
        (self.fixture_root / "README.md").write_text("\n".join(manuscript), encoding="utf-8")
        (self.docs / "template.html").write_text(template, encoding="utf-8")
        (self.docs / "assets").mkdir(exist_ok=True)
        (self.docs / "assets" / "og.png").write_bytes(b"placeholder social preview")

    def test_wraps_image_and_caption_as_labeled_figure(self):
        """A figure image and its next caption must remain a single display item."""
        body = (
            '<p><img alt="Figure 5A" src="docs/source.svg" /></p>'
            '<blockquote><p><strong>Figure 5A.</strong> Evidence caption.</p></blockquote>'
        )

        wrapped = wrap_figures(
            body, {"docs/source.svg": "assets/figures/figure-5a.svg"}, {"Figure 5A": (800, 500)}
        )

        self.assertIn('<figure class="ds-figure" id="figure-5a">', wrapped)
        self.assertIn('src="assets/figures/figure-5a.svg"', wrapped)
        self.assertIn('href="assets/figures/figure-5a.svg"', wrapped)
        self.assertIn('loading="lazy" width="800" height="500"', wrapped)
        self.assertIn('<strong>Figure 5A.</strong>', wrapped)
        self.assertNotIn("<blockquote>", wrapped)

    def test_rejects_image_without_a_matching_caption(self):
        """A missing caption must fail rather than publish an unlabeled scientific figure."""
        body = '<p><img alt="Figure 5A" src="docs/source.svg" /></p>'

        with self.assertRaises(BuildError):
            wrap_figures(body, {"docs/source.svg": "assets/figures/figure-5a.svg"}, {})

    def test_rejects_caption_without_a_matching_image(self):
        """An orphan caption must fail rather than silently detach its evidence."""
        body = '<blockquote><p><strong>Figure 5A.</strong> Evidence caption.</p></blockquote>'

        with self.assertRaises(BuildError):
            wrap_figures(body, {}, {})

    def test_builds_complete_house_style_manuscript_page(self):
        """A complete fixture must render the masthead and all ten linked figures."""
        self.write_complete_fixture()

        output = build(self.fixture_root, self.docs)
        page = output.read_text(encoding="utf-8")

        self.assertEqual(output, self.docs / "index.html")
        self.assertIn("Fixture manuscript", page)
        self.assertIn('class="ds-band"', page)
        self.assertIn('<h2 id="introduction">Introduction</h2>', page)
        self.assertIn('<a href="#introduction">Introduction</a>', page)
        self.assertIn('class="ds-byline"', page)
        self.assertIn('class="ds-footer"', page)
        self.assertIn('name="theme-color" content="#123360"', page)
        self.assertIn(
            'name="description" content="An evolving manuscript on densoviruses in the human &amp; mammalian virospheres."',
            page,
        )
        self.assertIn('rel="canonical" href="https://dholab.github.io/common-densoviruses/"', page)
        self.assertEqual(page.count('<figure class="ds-figure" id="figure-'), 10)
        self.assertNotRegex(page, r"{{[^}]+}}")
        self.assertEqual((self.docs / "assets" / "og.png").read_bytes(), b"placeholder social preview")

    def test_social_metadata_is_complete(self):
        """Shared manuscript links must expose the canonical card metadata and image."""
        self.write_complete_fixture()

        page = build(self.fixture_root, self.docs).read_text(encoding="utf-8")
        image_url = "https://dholab.github.io/common-densoviruses/assets/og.png"

        self.assertTrue((self.docs / "assets" / "og.png").is_file())
        self.assertIn('rel="canonical" href="https://dholab.github.io/common-densoviruses/"', page)
        self.assertIn('property="og:title" content="Fixture manuscript"', page)
        self.assertIn(
            'property="og:description" content="An evolving manuscript on densoviruses in the human &amp; mammalian virospheres."',
            page,
        )
        self.assertIn('property="og:type" content="website"', page)
        self.assertIn('property="og:url" content="https://dholab.github.io/common-densoviruses/"', page)
        self.assertIn(f'property="og:image" content="{image_url}"', page)
        self.assertIn('name="twitter:card" content="summary_large_image"', page)
        self.assertIn('name="twitter:title" content="Fixture manuscript"', page)
        self.assertIn(
            'name="twitter:description" content="An evolving manuscript on densoviruses in the human &amp; mammalian virospheres."',
            page,
        )
        self.assertIn(f'name="twitter:image" content="{image_url}"', page)

    def test_build_rejects_missing_social_preview(self):
        """The required social card must exist before publication begins."""
        self.write_complete_fixture()
        (self.docs / "assets" / "og.png").unlink()

        with self.assertRaisesRegex(BuildError, "social preview"):
            build(self.fixture_root, self.docs)

    def test_lab_text_meets_wcag_aa_contrast(self):
        """Check the default lab palette on white and on the title band."""
        css = Path(__file__).resolve().parents[1] / "assets" / "css"
        tokens = (css / "tokens.css").read_text(encoding="utf-8")

        def css_hex(variable: str) -> tuple[int, int, int]:
            match = re.search(rf"--{variable}:\s*#([0-9A-Fa-f]{{6}})", tokens)
            self.assertIsNotNone(match)
            value = match.group(1)
            return tuple(int(value[index : index + 2], 16) for index in (0, 2, 4))

        def relative_luminance(color: tuple[int, int, int]) -> float:
            channels = []
            for component in color:
                channel = component / 255
                channels.append(
                    channel / 12.92
                    if channel <= 0.04045
                    else ((channel + 0.055) / 1.055) ** 2.4
                )
            return sum(
                weight * channel
                for weight, channel in zip((0.2126, 0.7152, 0.0722), channels)
            )

        for text, surface in [
            ("ds-primary", "ds-white"), ("ds-ink", "ds-white"),
            ("ds-grey-text", "ds-white"), ("ds-on-band", "ds-primary"),
        ]:
            with self.subTest(text=text, surface=surface):
                dark, light = sorted(relative_luminance(css_hex(key)) for key in (text, surface))
                self.assertGreaterEqual((light + 0.05) / (dark + 0.05), 4.5)

    def test_social_preview_uses_lab_title_band(self):
        """The social card uses a navy band, blue edge, and antialiased light type."""
        preview = Path(__file__).resolve().parents[1] / "assets" / "og.png"
        data = preview.read_bytes()
        self.assertEqual(data[:8], b"\x89PNG\r\n\x1a\n")

        offset = 8
        header = None
        compressed = bytearray()
        while offset < len(data):
            length = struct.unpack(">I", data[offset : offset + 4])[0]
            chunk_type = data[offset + 4 : offset + 8]
            chunk = data[offset + 8 : offset + 8 + length]
            offset += 12 + length
            if chunk_type == b"IHDR":
                header = struct.unpack(">IIBBBBB", chunk)
            elif chunk_type == b"IDAT":
                compressed.extend(chunk)
            elif chunk_type == b"IEND":
                break

        self.assertIsNotNone(header)
        width, height, bit_depth, color_type, compression, filtering, interlace = header
        self.assertEqual((width, height), (1200, 630))
        self.assertEqual((bit_depth, color_type, compression, filtering, interlace), (8, 2, 0, 0, 0))

        row_bytes = width * 3
        inflated = zlib.decompress(compressed)
        self.assertEqual(len(inflated), height * (row_bytes + 1))
        previous = bytearray(row_bytes)
        colors = set()
        cursor = 0

        def paeth(left: int, above: int, upper_left: int) -> int:
            estimate = left + above - upper_left
            left_distance = abs(estimate - left)
            above_distance = abs(estimate - above)
            upper_left_distance = abs(estimate - upper_left)
            if left_distance <= above_distance and left_distance <= upper_left_distance:
                return left
            if above_distance <= upper_left_distance:
                return above
            return upper_left

        for _ in range(height):
            filter_type = inflated[cursor]
            cursor += 1
            filtered = inflated[cursor : cursor + row_bytes]
            cursor += row_bytes
            row = bytearray(row_bytes)
            for index, value in enumerate(filtered):
                left = row[index - 3] if index >= 3 else 0
                above = previous[index]
                upper_left = previous[index - 3] if index >= 3 else 0
                if filter_type == 0:
                    row[index] = value
                elif filter_type == 1:
                    row[index] = (value + left) & 0xFF
                elif filter_type == 2:
                    row[index] = (value + above) & 0xFF
                elif filter_type == 3:
                    row[index] = (value + ((left + above) // 2)) & 0xFF
                elif filter_type == 4:
                    row[index] = (value + paeth(left, above, upper_left)) & 0xFF
                else:
                    self.fail(f"Unsupported PNG filter type: {filter_type}")
            colors.update(tuple(row[index : index + 3]) for index in range(0, row_bytes, 3))
            previous = row

        self.assertTrue({(18, 51, 96), (61, 155, 245), (255, 255, 255)} <= colors)
        self.assertEqual(previous, bytes((61, 155, 245)) * width)

    def test_rejects_completed_page_with_missing_local_asset(self):
        """A local page asset must exist before a build replaces the published page."""
        self.write_complete_fixture(
            "<!doctype html><html><head><title>{{TITLE_TEXT}}</title></head><body>"
            '<header class="masthead"><h1>{{TITLE_HTML}}</h1>{{AUTHORS}}{{AFFILIATIONS}}'
            '</header><main>{{BODY}}'
            '<img src="assets/missing.svg"></main>'
            '<footer class="colophon">{{REPOSITORY_URL}}</footer></body></html>'
        )

        with self.assertRaisesRegex(BuildError, "local asset"):
            build(self.fixture_root, self.docs)

    def test_rejects_repository_only_single_quoted_asset(self):
        """A source-only repository file must not be accepted as a Pages asset."""
        self.write_complete_fixture(
            "<!doctype html><html><head><title>{{TITLE_TEXT}}</title></head><body>"
            '<header class="masthead"><h1>{{TITLE_HTML}}</h1>{{AUTHORS}}{{AFFILIATIONS}}'
            '</header><main>{{BODY}}'
            "<img src='README.md'></main>"
            '<footer class="colophon">{{REPOSITORY_URL}}</footer></body></html>'
        )

        with self.assertRaisesRegex(BuildError, "local asset"):
            build(self.fixture_root, self.docs)

    def test_rejects_stale_single_quoted_generated_figure(self):
        """A figure that publication removes must not validate from the old output."""
        self.write_complete_fixture(
            "<!doctype html><html><head><title>{{TITLE_TEXT}}</title></head><body>"
            '<header class="masthead"><h1>{{TITLE_HTML}}</h1>{{AUTHORS}}{{AFFILIATIONS}}'
            '</header><main>{{BODY}}'
            "<img src='assets/figures/stale.svg'></main>"
            '<footer class="colophon">{{REPOSITORY_URL}}</footer></body></html>'
        )
        stale = self.docs / "assets" / "figures" / "stale.svg"
        stale.parent.mkdir()
        stale.write_text("<svg/>", encoding="utf-8")

        with self.assertRaisesRegex(BuildError, "local asset"):
            build(self.fixture_root, self.docs)
