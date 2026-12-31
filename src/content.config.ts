import { defineCollection, z } from 'astro:content';
import { glob } from 'astro/loaders';

const writing = defineCollection({
  loader: glob({ pattern: '**/*.{md,mdx}', base: './src/content/writing' }),
  schema: z.object({
    title: z.string(),
    description: z.string(),
    pubDate: z.coerce.date(),
    category: z.enum([
      'Statistics & UQ',
      'Aerodynamics',
      'Scientific Computing',
      'EHD',
      'Personal',
    ]),
    tags: z.array(z.string()).default([]),
    readingTime: z.string().optional(),
    draft: z.boolean().default(false),
  }),
});

const projects = defineCollection({
  loader: glob({ pattern: '**/*.{md,mdx}', base: './src/content/projects' }),
  schema: z.object({
    title: z.string(),
    subtitle: z.string(),
    summary: z.string(),
    category: z.enum([
      'CFD & Simulation',
      'ML & Uncertainty Quantification',
      'Solvers & Tooling',
      'Hardware & Prototyping',
    ]),
    tags: z.array(z.string()).default([]),
    featured: z.boolean().default(false),
    status: z.enum(['published', 'in-progress']).default('published'),
    year: z.string(),
    repoUrl: z.string().url().optional(),
    paperUrl: z.string().url().optional(),
    demoUrl: z.string().url().optional(),
    metrics: z
      .array(
        z.object({
          label: z.string(),
          value: z.string(),
        })
      )
      .optional(),
  }),
});

export const collections = { writing, projects };
