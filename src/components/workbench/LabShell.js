import React, { useState } from 'react';
import styles from './workbench.module.css';

const MAX_UPLOAD_BYTES = 15 * 1024 * 1024;
const JUPYTERHUB_URL = 'https://github.com/EpiGenomicsCode/EGC-jupyterhub';

/**
 * Shared container shell for all EGC interactive epigenomics labs.
 * Provides dataset badge, collapsible 100%-local file upload drawer (single-file or multi-slot),
 * guided hypothesis prompt, collapsible export bar, and collapsible reproducibility CLI drawer.
 */
export function LabShell({
  title,
  subtitle,
  datasetLabel,
  downloads = [],
  cliCommand = '',
  cliLabel = 'Reproducibility CLI',
  hypothesisPrompt,
  uploadConfig = null,
  children,
}) {
  const [cliOpen, setCliOpen] = useState(false);
  const [exportsOpen, setExportsOpen] = useState(false);
  const [uploadOpen, setUploadOpen] = useState(false);
  const [copied, setCopied] = useState(false);
  const [lastDownloaded, setLastDownloaded] = useState('');
  const [sizeError, setSizeError] = useState('');

  const handleDownload = (dl) => {
    if (typeof window === 'undefined' || typeof document === 'undefined') return;
    const content = typeof dl.getContent === 'function' ? dl.getContent() : (dl.content || '');
    const blob = new Blob([content], { type: dl.mimeType || 'text/plain;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const link = document.createElement('a');
    link.href = url;
    link.download = dl.filename;
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
    URL.revokeObjectURL(url);
    setLastDownloaded(dl.filename);
    setTimeout(() => setLastDownloaded(''), 2500);
  };

  const handleCopyCli = () => {
    if (typeof navigator !== 'undefined' && navigator.clipboard && cliCommand) {
      navigator.clipboard.writeText(cliCommand).then(() => {
        setCopied(true);
        setTimeout(() => setCopied(false), 1800);
      }).catch(() => {});
    }
  };

  const handleFileChange = (e, callback) => {
    const file = e.target.files && e.target.files[0];
    e.target.value = '';
    if (!file || typeof FileReader === 'undefined') return;
    if (file.size > MAX_UPLOAD_BYTES) {
      const sizeMb = (file.size / (1024 * 1024)).toFixed(1);
      setSizeError(
        `File "${file.name}" (${sizeMb} MB) exceeds the 15 MB browser-local cap. For multi-GB raw BAM/FASTQ workflows, launch EGC-jupyterhub instead.`
      );
      setUploadOpen(true);
      return;
    }
    setSizeError('');
    const reader = new FileReader();
    reader.onload = () => {
      const text = typeof reader.result === 'string' ? reader.result : '';
      if (typeof callback === 'function') callback(file, text);
    };
    reader.onerror = () => {
      setSizeError(`Could not read "${file.name}" as UTF-8 text.`);
    };
    reader.readAsText(file);
  };

  const slots = uploadConfig
    ? (Array.isArray(uploadConfig.slots) && uploadConfig.slots.length > 0
      ? uploadConfig.slots
      : [
          {
            id: 'primary',
            label: uploadConfig.label || 'Choose Local File',
            accept: uploadConfig.accept || '*',
            activeFileName: uploadConfig.activeFileName || '',
            onFileSelect: uploadConfig.onFileSelect,
          },
        ])
    : [];

  const activeNames = slots.map((s) => s.activeFileName).filter(Boolean);
  const hasActiveUpload = activeNames.length > 0;
  const combinedError = sizeError || (uploadConfig ? uploadConfig.error : '');
  const isDrawerVisible = Boolean(uploadConfig) && (uploadOpen || Boolean(combinedError));

  return (
    <section className={styles.labShell} aria-label={title}>
      <header className={styles.labHeader}>
        <div className={styles.labTitleBlock}>
          <h3 className={styles.labTitle}>{title}</h3>
          {subtitle ? <p className={styles.labSubtitle}>{subtitle}</p> : null}
        </div>
        <div className={styles.headerMetaCluster}>
          {datasetLabel ? (
            <span className={styles.datasetBadge} title="Active dataset">
              <span>Dataset:</span>
              <span>{datasetLabel}</span>
            </span>
          ) : null}

          {hasActiveUpload ? (
            <span className={styles.activeUploadChip} title="Active local uploaded dataset">
              <span>Local:</span>
              <span>{activeNames.join(' + ')}</span>
            </span>
          ) : null}

          {uploadConfig ? (
            <button
              type="button"
              className={styles.uploadToggleBtn}
              onClick={() => setUploadOpen((v) => !v)}
              aria-expanded={isDrawerVisible}
            >
              <span>↑</span>
              <span>Upload Data</span>
            </button>
          ) : null}
        </div>
      </header>

      {isDrawerVisible ? (
        <div className={styles.uploadDrawer}>
          <div className={styles.uploadDrawerTop}>
            <span className={styles.uploadPrivacyNote}>
              100% browser-local — files never leave your machine.
            </span>
            <span style={{ fontSize: '0.75rem', color: 'var(--wb-text-muted)' }}>
              Max 15 MB processed text · Need raw BAM/FASTQ? Use{' '}
              <a href={JUPYTERHUB_URL} target="_blank" rel="noopener noreferrer">
                EGC-jupyterhub
              </a>
            </span>
          </div>

          {uploadConfig.hint ? (
            <div style={{ color: 'var(--wb-text-muted)' }}>{uploadConfig.hint}</div>
          ) : null}

          <div className={styles.uploadSlotRow}>
            {slots.map((slot) => (
              <label key={slot.id} className={styles.uploadFileLabel}>
                <span>{slot.label}</span>
                <span style={{ opacity: 0.72, fontWeight: 500 }}>
                  {slot.activeFileName ? `(${slot.activeFileName})` : ''}
                </span>
                <input
                  type="file"
                  accept={slot.accept || '*'}
                  style={{ display: 'none' }}
                  onChange={(e) => handleFileChange(e, slot.onFileSelect)}
                />
              </label>
            ))}

            {hasActiveUpload && typeof uploadConfig.onClear === 'function' ? (
              <button
                type="button"
                className={styles.toolBtn}
                onClick={() => {
                  setSizeError('');
                  uploadConfig.onClear();
                }}
              >
                Reset to Built-In
              </button>
            ) : null}
          </div>

          {combinedError ? (
            <div className={styles.uploadErrorBox} role="alert">
              {combinedError}{' '}
              {sizeError ? (
                <a href={JUPYTERHUB_URL} target="_blank" rel="noopener noreferrer">
                  Open EGC-jupyterhub →
                </a>
              ) : null}
            </div>
          ) : null}
        </div>
      ) : null}

      {hypothesisPrompt ? (
        <div className={styles.hypothesisBanner}>
          <span className={styles.hypothesisLabel}>Guided Experiment:</span>
          <span>{hypothesisPrompt}</span>
        </div>
      ) : null}

      <div className={styles.labBody}>{children}</div>

      {(downloads.length > 0 || cliCommand) ? (
        <footer className={styles.labFooter}>
          <div className={styles.footerTriggerRow}>
            {downloads.length > 0 ? (
              <button
                type="button"
                className={styles.cliToggleBtn}
                onClick={() => setExportsOpen((v) => !v)}
                aria-expanded={exportsOpen}
              >
                <span>{exportsOpen ? '▾' : '▸'}</span>
                <span>Export Data ({downloads.length})</span>
              </button>
            ) : null}

            {cliCommand ? (
              <button
                type="button"
                className={styles.cliToggleBtn}
                onClick={() => setCliOpen((v) => !v)}
                aria-expanded={cliOpen}
              >
                <span>{cliOpen ? '▾' : '▸'}</span>
                <span>{cliLabel}</span>
              </button>
            ) : null}

            {cliOpen && cliCommand ? (
              <button
                type="button"
                className={styles.pillBtn}
                onClick={handleCopyCli}
              >
                {copied ? 'Copied!' : 'Copy CLI'}
              </button>
            ) : null}

            {lastDownloaded ? (
              <span style={{ fontSize: '0.76rem', color: 'var(--wb-pair)', fontWeight: 600 }}>
                Saved {lastDownloaded}
              </span>
            ) : null}
          </div>

          {exportsOpen && downloads.length > 0 ? (
            <div className={styles.downloadBar} style={{ marginTop: '0.5rem' }}>
              {downloads.map((dl) => (
                <button
                  key={dl.filename}
                  type="button"
                  className={styles.dlBtn}
                  onClick={() => handleDownload(dl)}
                  title={`Download ${dl.filename}`}
                >
                  <span>⬇</span>
                  <span>{dl.label}</span>
                </button>
              ))}
            </div>
          ) : null}

          {cliOpen && cliCommand ? (
            <div className={styles.cliDrawer} style={{ marginTop: '0.5rem' }}>
              <pre className={styles.cliPre}>
                <code>{cliCommand}</code>
              </pre>
            </div>
          ) : null}
        </footer>
      ) : null}
    </section>
  );
}

export default LabShell;
