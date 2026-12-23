# EGC Analysis Documentation Website

https://EpiGenomicsCode.github.io/EGC-analysis-docs/

## Dependencies

Docusaurus requires Node.js (`>=20.0`, see `package.json`). You can install [NodeJS](https://nodejs.org/en) directly or via [conda-forge](https://anaconda.org/conda-forge/nodejs):

```bash
conda create -n docusaurus -c conda-forge nodejs=20
```

Activate the environment whenever you work on the docs:

```bash
conda activate docusaurus
```

## Docusaurus Instructions

This website is built using [Docusaurus](https://docusaurus.io/), a modern static website generator. Run the commands below from the repository root (`cd /your/path/to/EGC-analysis-docs`).

## Installation

Install locked dependencies using `npm ci` (matching the committed `package-lock.json`), or `yarn` if using Yarn:

```bash
npm ci
# or: yarn
```

## Local Development

```bash
npm start
# or: yarn start
```

This starts a local development server at `http://localhost:3000/EGC-analysis-docs/` and reloads automatically as you edit files.

## Build

```bash
npm run build
# or: yarn build
```

This generates the production static site in `build/` (matching `baseUrl: '/EGC-analysis-docs/'`). You can preview it locally with `npm run serve`.

## Deployment (`EGC-analysis-docs`)

GitHub Pages project URLs are **case-sensitive**, so the repository name (`EGC-analysis-docs`), `docusaurus.config.js` (`organizationName: 'EpiGenomicsCode'`, `projectName: 'EGC-analysis-docs'`, `baseUrl: '/EGC-analysis-docs/'`), and `gh-pages` deployment must stay aligned.

Using SSH:

```bash
USE_SSH=true npm run deploy
# or: USE_SSH=true yarn deploy
```

Using HTTPS (`GIT_USER`):

```bash
GIT_USER=<Your GitHub username> npm run deploy
# or: GIT_USER=<Your GitHub username> yarn deploy
```

This builds `EGC-analysis-docs` and pushes the static output to the `gh-pages` branch for hosting at `https://EpiGenomicsCode.github.io/EGC-analysis-docs/`.
