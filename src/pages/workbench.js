import React, { useState, useEffect } from 'react';
import Link from '@docusaurus/Link';
import Layout from '@theme/Layout';
import Heading from '@theme/Heading';
import BrowserOnly from '@docusaurus/BrowserOnly';
import { GeneTrackCWPairLab } from '@site/src/components/workbench/GeneTrackCWPairLab';
import { PileupHeatmapStudio } from '@site/src/components/workbench/PileupHeatmapStudio';
import { GenomeTrackBrowser } from '@site/src/components/workbench/GenomeTrackBrowser';
import { FeaturePeakPileupLab } from '@site/src/components/workbench/FeaturePeakPileupLab';
import { MemeMotifLab } from '@site/src/components/workbench/MemeMotifLab';
import { FragmentLengthLab } from '@site/src/components/workbench/FragmentLengthLab';
import { NormalizationExplorer } from '@site/src/components/workbench/NormalizationExplorer';
import styles from '@site/src/components/workbench/newLabs.module.css';

const LAB_GROUPS = [
  {
    groupId: 'assay',
    groupTitle: 'Assay & Signal Labs',
    labs: [
      {
        id: 'genetrack',
        title: 'EGC-genetrack Peak Calling',
        desc: '4-stage smoothing, exclusion, C–W pairing & RepMatch',
        docLink: '/docs/ChIP-exo/peak-calling-genetrack',
        docLabel: 'Open ChIP-exo Peak-Calling Tutorial',
      },
      {
        id: 'repmatch',
        title: 'RepMatch Replicate Matching',
        desc: '2-replicate consensus midpoints & DESeq2/legacy scaling',
        docLink: '/docs/ChIP-exo/peak-calling-genetrack',
        docLabel: 'Open ChIP-exo Peak-Calling & RepMatch Tutorial',
      },
      {
        id: 'pileup',
        title: 'Tag Pileup & 4-Color Studio',
        desc: "5' borders, synchronized DNA plot & CDT/GenoPlotter export",
        docLink: '/docs/ChIP-exo/pileup',
        docLabel: 'Open Tag Pileup & 4-Color Tutorial',
      },
      {
        id: 'fragments',
        title: 'Fragment Size Partitioning',
        desc: 'MNase/Benzonase/ATAC nucleosomal ladders & real 12141 TLEN',
        docLink: '/docs/MNase-seq/fragment-sizing',
        docLabel: 'Open Fragment Sizing Tutorial',
      },
    ],
  },
  {
    groupId: 'workflows',
    groupTitle: 'Generalized Workflow Labs',
    labs: [
      {
        id: 'feature_pileup',
        title: 'Feature-Relative Peak Pileups',
        desc: 'TSS, Promoter, TES & Gene Body alignment & rasters',
        docLink: '/docs/GenomicFeatures/pileup',
        docLabel: 'Open Feature Peak-Pileup Tutorial',
      },
      {
        id: 'meme_fimo',
        title: 'MEME & FIMO Motif Lab',
        desc: 'Peak FASTA → Shannon IC sequence logos → genome scan',
        docLink: '/docs/GenomicFeatures/meme-motifs',
        docLabel: 'Open MEME & FIMO Motif Tutorial',
      },
      {
        id: 'normalization',
        title: 'Normalization & Replicates',
        desc: 'Raw vs. RPM vs. NCIS vs. DESeq2 scatter & GenoPlotter NCIS',
        docLink: '/docs/Workflows/normalization',
        docLabel: 'Open Normalization & Replicates Guide',
      },
      {
        id: 'browser',
        title: 'Multi-Omic Track Browser',
        desc: 'Compare 12141/12467 replicates, midpoints, calls & TSSs',
        docLink: '/docs/CrossAssay',
        docLabel: 'Open Multi-Omic Integration Guide',
      },
    ],
  },
];

const ALL_LABS = LAB_GROUPS.flatMap((g) => g.labs);

export default function WorkbenchPage() {
  const [activeLabId, setActiveLabId] = useState('genetrack');

  useEffect(() => {
    if (typeof window === 'undefined') return;
    const params = new URLSearchParams(window.location.search);
    const requested = params.get('lab');
    if (requested && ALL_LABS.some((l) => l.id === requested)) {
      setActiveLabId(requested);
    }
  }, []);

  const activeMeta = ALL_LABS.find((l) => l.id === activeLabId) || ALL_LABS[0];

  return (
    <Layout
      title="Interactive Epigenomics Workbench"
      description="Zero-install browser workbench with interactive real-data epigenomics labs powered by Yeast Epigenome Project (YEP) Reb1 ChIP-exo (12141 & 12467, sacCer3) plus browser-local file upload."
    >
      <main className={styles.portalPage}>
        {/* Hero */}
        <section className={styles.portalHero}>
          <Heading as="h1" className={styles.portalHeroTitle}>
            Interactive Epigenomics Analysis Workbench
          </Heading>
          <p className={styles.portalHeroSub}>
            Explore interactive browser labs built directly on{' '}
            <em>Saccharomyces cerevisiae</em> (<code>sacCer3</code>) Reb1 ChIP-exo data from the
            Yeast Epigenome Project (Rep 1 <code>12141</code>: 1.27M tags; Rep 2{' '}
            <code>12467</code>: 4.82M tags) alongside canonical nucleosomal ladders. Every lab
            supports browser-local file uploads, exports publication-ready files, and pairs with
            exact reproducible <code>EGC-containers</code> CLI commands.
          </p>
          <div className={styles.portalHeroActions}>
            <Link className="button button--secondary button--lg" to="/docs/intro">New to Epigenomics? Start Here</Link>
            <Link className={`button button--outline button--secondary button--lg ${styles.portalHeroOutlineBtn}`} to={activeMeta.docLink}>{activeMeta.docLabel}</Link>
          </div>
        </section>

        {/* Bring Your Own Data vs. JupyterHub Strip */}
        <section
          className={styles.byodStrip}
          aria-label="Bring Your Own Data versus JupyterHub guidance"
        >
          <div>
            <div className={styles.byodColTitle}>
              &uarr; Upload Data (100% Browser-Local, &le; 15 MB)
            </div>
            <p className={styles.byodText}>
              Click <strong>&uarr; Upload Data</strong> in any lab header to inspect your own
              lightweight processed files (<code>.scidx</code>, <code>.gff</code>,{' '}
              <code>.bed</code>, <code>.bedGraph</code>, <code>.cdt</code>, <code>.out</code>,{' '}
              <code>.fa</code>, <code>.tsv</code>). Files are parsed locally in memory and never
              leave your computer.
            </p>
          </div>
          <div>
            <div className={styles.byodColTitle}>
              Raw BAM / FASTQ &amp; Programmable Notebooks
            </div>
            <p className={styles.byodText}>
              For raw multi-GB <code>.bam</code> / <code>.fastq</code> files or genome-wide Python
              notebooks, launch{' '}
              <a
                href="https://github.com/EpiGenomicsCode/EGC-jupyterhub"
                target="_blank"
                rel="noopener noreferrer"
              >
                <strong>EpiGenomicsCode/EGC-jupyterhub</strong>
              </a>{' '}
              or copy the reproducible <code>EGC-containers</code> CLI drawer at the bottom of each
              lab.
            </p>
          </div>
        </section>

        {/* Clean Two-Group 8-Tab Switcher */}
        <nav className={styles.hubGroupsGrid} aria-label="Interactive epigenomics workbench labs">
          {LAB_GROUPS.map((group) => (
            <div key={group.groupId} className={styles.hubGroupCard}>
              <div className={styles.hubGroupTitle}>{group.groupTitle}</div>
              <div className={styles.hubTabList} role="tablist" aria-label={group.groupTitle}>
                {group.labs.map((lab) => {
                  const isActive = activeLabId === lab.id;
                  return (
                    <button
                      key={lab.id}
                      type="button"
                      role="tab"
                      aria-selected={isActive}
                      className={`${styles.hubTabBtn} ${isActive ? styles.hubTabBtnActive : ''}`}
                      onClick={() => setActiveLabId(lab.id)}
                    >
                      <span className={styles.hubTabTitle}>{lab.title}</span>
                      <span className={styles.hubTabDesc}>{lab.desc}</span>
                    </button>
                  );
                })}
              </div>
            </div>
          ))}
        </nav>

        {/* Slim Active-Lab Context & Matching Tutorial Strip */}
        <div className={styles.activeContextBar}>
          <span className={styles.activeContextMeta}>
            <strong>Active Lab:</strong> {activeMeta.title} — {activeMeta.desc}
          </span>
          <Link className={styles.activeContextLink} to={activeMeta.docLink}>
            {activeMeta.docLabel} &rarr;
          </Link>
        </div>

        {/* Active Interactive Lab */}
        <BrowserOnly fallback={<div>Loading interactive epigenomics lab...</div>}>
          {() => (
            <div>
              {activeLabId === 'genetrack' ? (
                <GeneTrackCWPairLab key="genetrack" initialStage={1} />
              ) : null}
              {activeLabId === 'repmatch' ? (
                <GeneTrackCWPairLab key="repmatch" initialStage={4} />
              ) : null}
              {activeLabId === 'pileup' ? (
                <PileupHeatmapStudio initialDataset="reb1_chipexo" />
              ) : null}
              {activeLabId === 'fragments' ? (
                <FragmentLengthLab initialAssay="mnase" initialPreset="mono" />
              ) : null}
              {activeLabId === 'feature_pileup' ? (
                <FeaturePeakPileupLab initialFeature="tss" />
              ) : null}
              {activeLabId === 'meme_fimo' ? <MemeMotifLab /> : null}
              {activeLabId === 'normalization' ? <NormalizationExplorer /> : null}
              {activeLabId === 'browser' ? (
                <GenomeTrackBrowser initialLocus="chr12_divergent" />
              ) : null}
            </div>
          )}
        </BrowserOnly>
      </main>
    </Layout>
  );
}
