import { useDbState } from '../lib/db';
import { megabytes } from '../lib/format';
import { Alert, Button, ProgressBar } from './ui';

/** Shown until the database is ready. */
export function Loading() {
  const { progress, error, retry } = useDbState();
  if (error) {
    return (
      <div className="loading">
        <Alert tone="amber" icon="warn" action={<Button icon="reset" onClick={retry}>Try again</Button>}>
          The database could not be loaded. {error}
        </Alert>
      </div>
    );
  }
  const indexing = progress?.note === 'index';
  const value = progress && !indexing ? progress.done / progress.total : undefined;
  return (
    <div className="loading">
      <div className="loading-card" role="status">
        <p className="loading-title">{indexing ? 'Preparing database' : 'Loading database'}</p>
        <ProgressBar value={value} label="Loading database" />
        <p className="loading-note num">
          {progress && !indexing ? `${megabytes(progress.done)} of ${megabytes(progress.total)}` : ' '}
        </p>
      </div>
      <div className="skeleton" aria-hidden="true">
        <span style={{ height: 92 }} />
        <span style={{ height: 260 }} />
        <span style={{ height: 180 }} />
      </div>
    </div>
  );
}
