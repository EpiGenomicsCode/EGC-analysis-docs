// @ts-check

// This runs in Node.js - Don't use client-side code here (browser APIs, JSX...)

/**
 * Creating a sidebar enables you to:
 - create an ordered group of docs
 - render a sidebar for each doc of that group
 - provide next/previous navigation

 @type {import('@docusaurus/plugin-content-docs').SidebarsConfig}
 */
const sidebars = {
  tutorialSidebar: [
    'intro',
    {
      type: 'category',
      label: 'Assay-Specific Tutorials',
      collapsible: false,
      items: [
        {
          type: 'category',
          label: 'ChIP-exo',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'ChIP-exo/index'},
          items: [
            'ChIP-exo/peak-calling-genetrack',
            'ChIP-exo/peak-calling-chexmix',
            'ChIP-exo/pileup',
            'ChIP-exo/genome-tracks',
          ],
        },
        {
          type: 'category',
          label: 'ChIP-seq',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'ChIP-seq/index'},
          items: ['ChIP-seq/peak-calling', 'ChIP-seq/pileup-and-tracks'],
        },
        {
          type: 'category',
          label: 'ATAC-seq',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'ATAC-seq/index'},
          items: ['ATAC-seq/pileup', 'ATAC-seq/genome-track'],
        },
        {
          type: 'category',
          label: 'MNase-seq',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'MNase-seq/index'},
          items: ['MNase-seq/fragment-sizing', 'MNase-seq/pileup'],
        },
        {
          type: 'category',
          label: 'Benzonase-seq',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'Benzonase-seq/index'},
          items: ['Benzonase-seq/phasing'],
        },
        {
          type: 'category',
          label: 'Benzonase ChIP-exo',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'Benzonase-ChIP-exo/index'},
          items: ['Benzonase-ChIP-exo/tf-nucleosome-pileup'],
        },
        {
          type: 'category',
          label: 'CoPRO',
          collapsible: true,
          collapsed: true,
          link: {type: 'doc', id: 'CoPRO/index'},
          items: ['CoPRO/pileup', 'CoPRO/genome-track'],
        },
      ],
    },
    {
      type: 'category',
      label: 'Generalized Workflows',
      collapsible: false,
      items: [
        'GenomicFeatures/index',
        'GenomicFeatures/pileup',
        'GenomicFeatures/meme-motifs',
        'GenomicFeatures/four-color',
        'Workflows/normalization',
        'CrossAssay/index',
        'Workflows/containers',
      ],
    },
    {
      type: 'category',
      label: 'Reference',
      collapsible: false,
      items: ['glossary'],
    },
  ],
};

export default sidebars;
