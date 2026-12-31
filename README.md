# omarkahol.github.io

Personal engineering portfolio, technical case studies, CV, and writing for **Omar Kahol** (Aerospace & Computational Engineer, PhD). Built with **Astro 5**, **TypeScript**, **MDX**, and **KaTeX**, and deployed automatically to **GitHub Pages** via GitHub Actions.

---

## Repository Structure

```text
omarkahol.github.io/
├── .github/workflows/deploy.yml   # GitHub Actions build & Pages deployment
├── public/                        # Static assets (CV PDF, images, figures, videos)
│   ├── cv.pdf
│   └── images/
│       ├── posts/                 # Blog post images & GIFs
│       └── projects/              # Per-project figures, PDFs, and media
├── src/
│   ├── components/                # UI & interactive components (PdfViewer, CmpExplorer, SolarReportViewer, etc.)
│   ├── content/
│   │   ├── config.ts              # Astro content collection schemas
│   │   ├── projects/              # MDX engineering case studies
│   │   └── writing/               # Markdown technical articles
│   ├── data/                      # Structured publications & talks data
│   ├── layouts/                   # BaseLayout, ProjectLayout, WritingLayout
│   ├── pages/                     # Routes (/, /projects, /writing, /cv, /contact)
│   └── styles/global.css          # Design tokens, dark/light themes, typography
├── astro.config.mjs               # Astro + MDX + remark-math + rehype-katex config
├── package.json
└── tsconfig.json
```

---

## Prerequisites

- **Node.js** `>= 20` (LTS recommended)
- **npm** `>= 10`

---

## Local Development & Inspection

Install dependencies:

```bash
npm install
```

Start the local development server with hot reload at `http://localhost:4321`:

```bash
npm run dev
```

Run TypeScript and Astro template type-checking:

```bash
npm run check
```

Build the production static site into `dist/`:

```bash
npm run build
```

Preview the exact production build locally at `http://localhost:4321`:

```bash
npm run preview
```

---

## Editing Content

- **Projects (`src/content/projects/*.mdx`):** Add or edit MDX case studies. Set `featured: true` in frontmatter to display a project on the home page.
- **Writing (`src/content/writing/*.md`):** Add or edit Markdown technical posts. Math equations (`$...$` and `$$...$$`) are rendered at build time with KaTeX (global macros are configured in `astro.config.mjs`).
- **CV, Publications & Talks:** Update `src/data/publications.ts`, `src/data/talks.ts`, `src/pages/cv.astro`, and `public/cv.pdf`.
- **Figures & Media:** Store project visuals under `public/images/projects/<slug>/` and reference them with root-relative paths (`/images/projects/...`).

---

## Deployment (GitHub Pages)

Pushing to `master` (or `main`) triggers `.github/workflows/deploy.yml`, which installs dependencies, runs `withastro/action@v3`, and publishes `dist/` via `actions/deploy-pages@v4`.

> **Note:** In the GitHub repository settings (**Settings → Pages → Build and deployment**), ensure **Source** is set to **GitHub Actions**.
