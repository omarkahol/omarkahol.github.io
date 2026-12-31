import { defineConfig } from 'astro/config';
import mdx from '@astrojs/mdx';
import sitemap from '@astrojs/sitemap';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

export default defineConfig({
  site: 'https://omarkahol.github.io',
  output: 'static',
  integrations: [mdx(), sitemap()],
  markdown: {
    remarkPlugins: [remarkMath],
    rehypePlugins: [
      [
        rehypeKatex,
        {
          macros: {
            '\\muh': '\\hat{\\mu}',
            '\\summ': '\\displaystyle \\sum_{#1=#2}^{#3}',
            '\\dd': '\\text{d}',
            '\\qt': '\\tilde{q}',
            '\\var': '\\text{var}',
            '\\cov': '\\text{cov}',
            '\\vh': '\\hat{V}',
          },
        },
      ],
    ],
    shikiConfig: {
      themes: {
        light: 'github-light',
        dark: 'github-dark',
      },
    },
  },
});
