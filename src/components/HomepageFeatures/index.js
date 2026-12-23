import clsx from 'clsx';
import Link from '@docusaurus/Link';
import { useColorMode } from '@docusaurus/theme-common';
import Heading from '@theme/Heading';
import styles from './styles.module.css';

const AssayFeatures = [
  {
    title: 'ChIP-exo',
    defaultSvg: require('@site/static/img/assays/ChIP-exo.svg').default,
    darkSvg: require('@site/static/img/assays/ChIP-exo_dark.svg').default,
    docPage: 'docs/ChIP-exo',
    description: (
      <>
        Resolve base-pair transcription factor footprints via 5′ Read 1 exonuclease borders, EGC-genetrack, ChExMix, and heatmaps.
      </>
    ),
  },
  {
    title: 'ChIP-seq',
    defaultSvg: require('@site/static/img/assays/ChIP-seq.svg').default,
    darkSvg: require('@site/static/img/assays/ChIP-seq_dark.svg').default,
    docPage: 'docs/ChIP-seq',
    description: (
      <>
        Call TF and histone enrichment peaks relative to Input/IgG controls and generate normalized pileups and bigWig tracks.
      </>
    ),
  },
  {
    title: 'ATAC-seq',
    defaultSvg: require('@site/static/img/assays/ATAC-seq.svg').default,
    darkSvg: require('@site/static/img/assays/ATAC-seq_dark.svg').default,
    docPage: 'docs/ATAC-seq',
    description: (
      <>
        Apply Tn5 +4/−5 cut-site shifting, fragment size QC, and nucleosome-free accessibility profiling.
      </>
    ),
  },
  {
    title: 'MNase-seq',
    defaultSvg: require('@site/static/img/assays/MNase-seq.svg').default,
    darkSvg: require('@site/static/img/assays/MNase-seq_dark.svg').default,
    docPage: 'docs/MNase-seq',
    description: (
      <>
        Select mononucleosome fragments (120–180 bp) and map translational +1/+2 nucleosome arrays via midpoint pileups.
      </>
    ),
  },
  {
    title: 'Benzonase-seq',
    defaultSvg: require('@site/static/img/assays/MNase-seq.svg').default,
    darkSvg: require('@site/static/img/assays/MNase-seq_dark.svg').default,
    docPage: 'docs/Benzonase-seq',
    description: (
      <>
        Analyze broad endonuclease cleavage profiles capturing both translational positioning and rotational chromatin helical phasing.
      </>
    ),
  },
  {
    title: 'Benzonase ChIP-exo',
    defaultSvg: require('@site/static/img/assays/Benzonase-ChIP-exo.svg').default,
    darkSvg: require('@site/static/img/assays/Benzonase-ChIP-exo_dark.svg').default,
    docPage: 'docs/Benzonase-ChIP-exo',
    description: (
      <>
        Dissect TF–nucleosome crosstalk using combined Benzonase fragmentation and strand-specific ChIP-exo foot-printing.
      </>
    ),
  },
  {
    title: 'CoPRO',
    defaultSvg: require('@site/static/img/assays/CoPRO.svg').default,
    darkSvg: require('@site/static/img/assays/CoPRO_dark.svg').default,
    docPage: 'docs/CoPRO',
    description: (
      <>
        Pinpoint capped RNA 5′ initiation sites and active Pol II 3′ pause coordinates with strand-separated Read 1/Read 2 tracks.
      </>
    ),
  },
];

const WorkflowFeatures = [
  {
    title: 'Peak-Pileups on Features',
    defaultSvg: require('@site/static/img/assays/GenomicFeatures.svg').default,
    darkSvg: require('@site/static/img/assays/GenomicFeatures_dark.svg').default,
    docPage: 'docs/GenomicFeatures/pileup',
    description: (
      <>
        Align called binding midpoints and raw tags relative to TSSs, TESs, and promoter features (12141_TSS_Bound.bed).
      </>
    ),
  },
  {
    title: 'MEME Motif Calling',
    defaultSvg: require('@site/static/img/assays/GenomicFeatures.svg').default,
    darkSvg: require('@site/static/img/assays/GenomicFeatures_dark.svg').default,
    docPage: 'docs/GenomicFeatures/meme-motifs',
    description: (
      <>
        Extract narrow FASTA windows, discover de novo motifs with MEME/FIMO, and visualize aligned four-color DNA tracks.
      </>
    ),
  },
  {
    title: 'Normalization & Replicates',
    defaultSvg: require('@site/static/img/assays/GenomicFeatures.svg').default,
    darkSvg: require('@site/static/img/assays/GenomicFeatures_dark.svg').default,
    docPage: 'docs/Workflows/normalization',
    description: (
      <>
        Choose between Total-Tag RPM/CPM, NCIS background scaling, DESeq2 median-of-ratios, and non-circular holdout replicates.
      </>
    ),
  },
  {
    title: 'Multi-Omic Analysis Integration',
    defaultSvg: require('@site/static/img/assays/GenomicFeatures.svg').default,
    darkSvg: require('@site/static/img/assays/GenomicFeatures_dark.svg').default,
    docPage: 'docs/CrossAssay',
    description: (
      <>
        Compare replicates, peak callers (EGC-genetrack vs. ChExMix), and TSS/motif features at real yeast promoters.
      </>
    ),
  },
  {
    title: 'Containers & Reproducibility',
    defaultSvg: require('@site/static/img/assays/GenomicFeatures.svg').default,
    darkSvg: require('@site/static/img/assays/GenomicFeatures_dark.svg').default,
    docPage: 'docs/Workflows/containers',
    description: (
      <>
        Pull pinned Apptainer images from EGC-containers, configure UB CCR Slurm scratch caching, and check roadmap tool coverage.
      </>
    ),
  },
];

function Feature({defaultSvg, title, docPage, description, darkSvg}) {
  const { colorMode } = useColorMode();
  const Svg = colorMode === 'dark' && darkSvg ? darkSvg : defaultSvg;

  return (
    <div className={clsx('col col--4 margin-bottom--lg')}>
      <Link to={`/${docPage}`} className={styles.featureCardLink}>
        <div className="text--center">
          <Svg className={styles.featureSvg} role="img" aria-label={title} />
        </div>
        <div className="text--center padding-horiz--md">
          <Heading as="h3">{title}</Heading>
          <p>{description}</p>
        </div>
      </Link>
    </div>
  );
}

function FeatureSection({id, heading, subtitle, items}) {
  return (
    <div className="margin-bottom--xl" id={id}>
      <div className="text--center margin-bottom--lg">
        <Heading as="h2">{heading}</Heading>
        <p className={styles.sectionSubtitle}>{subtitle}</p>
      </div>
      <div className="homepage-feature-gallery">
        {items.map((props, idx) => (
          <Feature key={idx} {...props} />
        ))}
      </div>
    </div>
  );
}

export default function HomepageFeatures() {
  return (
    <section className={styles.features}>
      <div className="container">
        <FeatureSection
          id="assay-tutorials"
          heading="Assay-Specific Tutorials"
          subtitle="High-resolution Read 1/fragment workflows tailored to each chromatin and transcription assay."
          items={AssayFeatures}
        />
        <FeatureSection
          id="generalized-workflows"
          heading="Generalized Workflows"
          subtitle="Assay-agnostic interval analysis, motif discovery, normalization, multi-omic integration, and containers."
          items={WorkflowFeatures}
        />
      </div>
    </section>
  );
}
