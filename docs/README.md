# Common Densoviruses GitHub Pages manuscript

`docs/index.html` is the static, GitHub Pages version of the repository's
manuscript. The repository-root `README.md` remains the source of truth for
the manuscript text, captions, and figure references.

## Lab design system

The manuscript and seven genome viewers use the
[Lab GitHub Pages starter](https://github.com/dholab/lab-design-system/tree/0a2e4da54517ad2fe59e32928e3d919dbc9b8794/Lab%20Design%20System/Lab%20themes/Web/github-pages)
(version 2026.12.1, palette 01). To update the theme, copy
`assets/css/tokens.css`, `assets/css/components.css`, and `assets/favicon.svg`
from the starter. Keep project styles in `assets/css/site.css`.
The 1200 × 630 link preview in `assets/og.png` uses the title and byline.
Refresh it if either changes.

The builder derives the section links from the manuscript's level-two headings.
The genome viewer links live in `template.html`. Each viewer has its own static
`index.html` and links back to the manuscript.

## Build and test

Run the automated tests from the repository root:

```bash
cd docs && pixi run test
```

Regenerate the committed Pages artifact after changing the manuscript,
template, site builder, or a source figure:

```bash
cd docs && pixi run build
```

The build writes `docs/index.html` and the ten SVG files in
`docs/assets/figures/`. These are generated files and are committed for
GitHub Pages to serve directly; do not edit them by hand. Regenerate and
commit them with the source change instead.

Each published figure is a validated transparent copy of its source SVG. The
builder removes only the single full-canvas white backdrop, leaving the
scientific source SVGs and their interior content unchanged. A build fails if
that safe transformation cannot be verified.

## Local preview

After building, serve the `docs/` directory:

```bash
cd docs && python -m http.server 8000
```

Open <http://localhost:8000>. No path rewriting is needed for local testing.

The interactive IGV viewers remain published at their existing routes:
`01-air-samples-tgs/`, `01-air-samples-vsp/`, `02-sra-mining/`,
`04-skin-microbiome/`, `05-cameroonian-plasma/`, `06-belgian-air/`, and
`07-minor-air/`.
The manuscript build leaves the viewer directories intact. Use a server that
supports HTTP range requests when testing interactive tracks.

## Deployment

GitHub Pages serves `main:/docs`. The [Pages workflow](../.github/workflows/deploy-igv.yml) publishes the committed
`docs/` directory when a push to `main` changes it. Build and commit the generated
artifact before merging a Pages change.
