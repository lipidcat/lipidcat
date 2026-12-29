/** Files offered on the Downloads page. Keys and record counts come from data/manifest.json. */
export interface DownloadRow {
  title: string;
  note?: string;
  files: { label: string; key: string }[];
}

export interface DownloadGroup {
  title: string;
  /** what is counted */
  unit?: string;
  rows: DownloadRow[];
}

const library = (title: string, key: string, note?: string): DownloadRow => ({
  title,
  note,
  files: [
    { label: 'MSP', key: `${key}.msp` },
    { label: 'MGF', key: `${key}.mgf` },
  ],
});

const table = (title: string, key: string, note?: string): DownloadRow => ({
  title,
  note,
  files: [
    { label: 'CSV', key: `${key}.csv` },
    { label: 'Parquet', key: `${key}.parquet` },
  ],
});

export const DOWNLOADS: DownloadGroup[] = [
  {
    title: 'Spectral libraries',
    unit: 'spectra',
    rows: [
      library('Core, positive', 'Pos_Core_AHigh', 'best quality'),
      library('Core, negative', 'Neg_Core_AHigh', 'best quality'),
      library('Extended, positive', 'Pos_Extended', 'all usable'),
      library('Extended, negative', 'Neg_Extended', 'all usable'),
      library('Authentic standards', 'Level1_Authentic_Standards', 'Triton, PPG, PDMS'),
      { title: 'Artifacts', note: 'not from containers', files: [{ label: 'MSP', key: 'Quarantine_RingingArtifacts.msp' }] },
    ],
  },
  {
    title: 'Tables',
    unit: 'rows',
    rows: [
      table('Entries with MS/MS', 'primary_ms2_features', 'start here'),
      table('All entries', 'features'),
      table('MS1-only entries', 'ms1_candidate_pool', 'less certain'),
      table('Compounds', 'compounds'),
      table('Spectra', 'spectra'),
      table('Container evidence', 'feature_container_evidence'),
      table('Authentic standards', 'level1_authentic_standards'),
      table('Artifact list', 'quarantine_artifacts'),
    ],
  },
  {
    title: 'Database',
    rows: [{ title: 'SQLite', note: 'All tables in one file', files: [{ label: 'SQLite', key: 'database.sqlite' }] }],
  },
];
