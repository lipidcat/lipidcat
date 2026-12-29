import { Icon } from '../components/Icon';
import { PageHeader } from '../components/ui';
import { DOWNLOADS } from '../content/downloads';
import { RELEASES } from '../content/releases';
import { useDbState } from '../lib/db';
import { int, megabytes } from '../lib/format';

export function DownloadPage() {
  const { manifest } = useDbState();
  if (!manifest) return null;
  return (
    <>
      <PageHeader icon="download" title="Downloads" aside={<span className="muted">{manifest.version} · ZIP files</span>} />
      {DOWNLOADS.map((g) => (
        <section className="panel files" key={g.title}>
          <h2>{g.title}</h2>
          <ul>
            {g.rows.map((r) => {
              const records = manifest.downloads[r.files[0].key]?.records;
              return (
                <li key={r.title}>
                  <div>
                    <strong>{r.title}</strong>
                    <span className="muted num">{[records && `${int(records)} ${g.unit}`, r.note].filter(Boolean).join(' · ')}</span>
                  </div>
                  <div className="file-links">
                    {r.files.map((f) => {
                      const d = manifest.downloads[f.key];
                      return (
                        d && (
                          <a key={f.key} className="btn btn-secondary" href={`downloads/${d.file}`} download aria-label={`${r.title}, ${f.label}, ${megabytes(d.size)}`}>
                            <Icon name="download" size={16} />
                            {f.label}
                            <small className="num">{megabytes(d.size)}</small>
                          </a>
                        )
                      );
                    })}
                  </div>
                </li>
              );
            })}
          </ul>
        </section>
      ))}
      <section className="panel files">
        <h2>Releases</h2>
        <ul>
          {RELEASES.map((r) => (
            <li key={r.version}>
              <div>
                <strong>{r.version}</strong>
                <span className="muted">{r.note}</span>
              </div>
              <span className="muted num">{r.date}</span>
            </li>
          ))}
        </ul>
      </section>
      <p className="fine-print">
        <a href="licenses.txt" target="_blank" rel="noreferrer">Licenses of fonts and software</a>
      </p>
    </>
  );
}
