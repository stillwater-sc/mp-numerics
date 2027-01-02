import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';

export default defineConfig({
  site: 'https://stillwater-sc.github.io',
  base: '/mp-numerics',
  integrations: [
    starlight({
      title: 'mp-numerics -- Mixed-Precision Numerical Methods',
      description:
        'Classic numerical methods studied across number systems, composing MTL5 and Universal',
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/stillwater-sc/mp-numerics',
        },
      ],
      editLink: {
        // Turns the edit link on. Every page sets its own editUrl (from
        // sync-content.mjs, or in a docs/site/*.mdx frontmatter), because
        // this base would be joined with the generated src/content/docs/ path.
        baseUrl:
          'https://github.com/stillwater-sc/mp-numerics/edit/main/docs/',
      },
      customCss: ['./src/styles/custom.css'],
      sidebar: [
        {
          label: 'Getting Started',
          autogenerate: { directory: 'getting-started' },
        },
        {
          label: 'Studies',
          items: [
            {
              label: 'Linear algebra',
              items: [
                {
                  label: 'Givens and Householder',
                  collapsed: true,   // opens on the study's own pages
                  items: [
                    { label: 'Introduction', slug: 'studies/linalg/givens-householder' },
                    {
                      label: 'Methods',
                      items: [
                        { label: 'Operators', slug: 'studies/linalg/givens-householder/methods/operators' },
                        { label: 'Measures and inputs', slug: 'studies/linalg/givens-householder/methods/measures' },
                        { label: 'Number systems', slug: 'studies/linalg/givens-householder/methods/number-systems' },
                      ],
                    },
                    {
                      label: 'Rotations',
                      items: [
                        { label: 'Range of rotations', slug: 'studies/linalg/givens-householder/rotations/range' },
                        { label: 'Accuracy of rotations', slug: 'studies/linalg/givens-householder/rotations/accuracy' },
                      ],
                    },
                    {
                      label: 'Reflectors',
                      items: [
                        { label: 'Range of reflectors', slug: 'studies/linalg/givens-householder/reflectors/range' },
                        { label: 'Sign of the reflector', slug: 'studies/linalg/givens-householder/reflectors/sign' },
                      ],
                    },
                    {
                      label: 'Results by number system',
                      items: [
                        { label: 'IEEE-like formats', slug: 'studies/linalg/givens-householder/number-systems/cfloat' },
                        { label: 'Posits and takums', slug: 'studies/linalg/givens-householder/number-systems/tapered' },
                        { label: 'Fixed point and lns', slug: 'studies/linalg/givens-householder/number-systems/fixpnt-lns' },
                        { label: 'Double-double, quad-double', slug: 'studies/linalg/givens-householder/number-systems/multi-component' },
                      ],
                    },
                    { slug: 'studies/linalg/givens-householder/repeated-application' },
                    {
                      label: 'Conclusions',
                      items: [
                        { label: 'Recommendations', slug: 'studies/linalg/givens-householder/conclusions/recommendations' },
                        { label: 'Verification in MTL5', slug: 'studies/linalg/givens-householder/conclusions/mtl5-verification' },
                      ],
                    },
                    {
                      label: 'Appendices',
                      items: [
                        { label: 'Reproducibility and data', slug: 'studies/linalg/givens-householder/appendices/reproducibility' },
                      ],
                    },
                  ],
                },
                {
                  label: 'Orthogonal decompositions',
                  collapsed: true,   // opens on the study's own pages
                  items: [
                    { label: 'Introduction', slug: 'studies/linalg/decompositions' },
                    {
                      label: 'Methods',
                      items: [
                        { label: 'Algorithms', slug: 'studies/linalg/decompositions/methods/algorithms' },
                        { label: 'Test problems', slug: 'studies/linalg/decompositions/methods/problems' },
                        { label: 'Measures', slug: 'studies/linalg/decompositions/methods/measures' },
                      ],
                    },
                    {
                      label: 'QR factorization',
                      items: [
                        { label: 'Backward error', slug: 'studies/linalg/decompositions/factorization/backward-error' },
                        { label: 'Number systems compared', slug: 'studies/linalg/decompositions/factorization/number-systems' },
                        { label: 'Orthogonality of Q', slug: 'studies/linalg/decompositions/factorization/orthogonality' },
                      ],
                    },
                    {
                      label: 'Structured matrices',
                      items: [
                        { label: 'Fill-in and operation counts', slug: 'studies/linalg/decompositions/structured/cost' },
                        { label: 'Accuracy', slug: 'studies/linalg/decompositions/structured/accuracy' },
                      ],
                    },
                    {
                      label: 'Least squares',
                      items: [
                        { label: 'Conditioning and method', slug: 'studies/linalg/decompositions/least-squares/conditioning' },
                        { label: 'Reach and precision', slug: 'studies/linalg/decompositions/least-squares/precision' },
                        { label: 'Zero pivots', slug: 'studies/linalg/decompositions/least-squares/zero-pivots' },
                        { label: 'Rounded problems', slug: 'studies/linalg/decompositions/least-squares/rounded-problems' },
                      ],
                    },
                    {
                      label: 'Hessenberg and Schur',
                      items: [
                        { label: 'Accuracy', slug: 'studies/linalg/decompositions/eigen/accuracy' },
                        { label: 'Convergence', slug: 'studies/linalg/decompositions/eigen/convergence' },
                      ],
                    },
                    {
                      label: 'Singular values',
                      items: [
                        { label: 'Accuracy', slug: 'studies/linalg/decompositions/svd/accuracy' },
                        { label: 'Small singular values', slug: 'studies/linalg/decompositions/svd/small-singular-values' },
                        { label: 'Convergence', slug: 'studies/linalg/decompositions/svd/convergence' },
                      ],
                    },
                    { slug: 'studies/linalg/decompositions/conclusions' },
                    { slug: 'studies/linalg/decompositions/reproducibility' },
                  ],
                },
              ],
            },
          ],
        },
        { slug: 'roadmap' },
        {
          label: 'Related',
          items: [
            {
              label: 'MTL5 documentation',
              link: 'https://stillwater-sc.github.io/mtl5/',
            },
            {
              label: 'Givens/Householder explorer (MTL5)',
              link: 'https://stillwater-sc.github.io/mtl5/algorithms/givens-householder-explorer/',
            },
            {
              label: 'Universal documentation',
              link: 'https://stillwater-sc.github.io/universal/',
            },
          ],
        },
      ],
    }),
  ],
});
