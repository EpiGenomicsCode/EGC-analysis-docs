import clsx from 'clsx';
import Link from '@docusaurus/Link';
import useDocusaurusContext from '@docusaurus/useDocusaurusContext';
import Layout from '@theme/Layout';
import HomepageFeatures from '@site/src/components/HomepageFeatures';

import Heading from '@theme/Heading';
import styles from './index.module.css';

function HomepageHeader() {
  const {siteConfig} = useDocusaurusContext();
  return (
    <header className={clsx('hero hero--primary', styles.heroBanner)}>
      <div className="container">
        <Heading as="h1" className="hero__title">
          {siteConfig.title}
        </Heading>
        <p className="hero__subtitle">{siteConfig.tagline}</p>
        <div className={clsx(styles.buttons, 'hero-cta-buttons')}>
          <Link
            className="button button--secondary button--lg"
            to="/docs/intro">
            Browse Analysis Tutorials
          </Link>
          <Link
            className="button button--outline button--secondary button--lg hero-secondary-cta"
            to="/workbench">
            Open Analysis Workbench
          </Link>
        </div>
      </div>
    </header>
  );
}

export default function Home() {
  const {siteConfig} = useDocusaurusContext();
  return (
    <Layout
      title={siteConfig.title}
      description="Interactive epigenomics analysis tutorials and ScriptManager workflows for ChIP-exo, ATAC-seq, MNase-seq, CoPRO, and cross-assay promoter profiling.">
      <HomepageHeader />
      <main>
        <HomepageFeatures />
      </main>
    </Layout>
  );
}
