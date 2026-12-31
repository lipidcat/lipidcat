import { useEffect, useMemo, useRef, useState } from 'react';
import { PagedTable, useSort, type Column } from '../components/DataTable';
import { FeatureName } from '../components/FeatureParts';
import { Icon } from '../components/Icon';
import {
  Alert, Button, CancelButton, Checkbox, cx, DropZone, Empty, Field, FileBadge, Help, IconButton, PageHeader, ProgressBar, SaveButton,
  Segmented, Select, Spinner, TextInput, Tip,
} from '../components/ui';
import { ResultTabs } from '../components/Verdict';
import { call, CancelledError, type Progress } from '../engine/client';
import { counts, evidenceText } from '../engine/screen';
import { parseNumber } from '../engine/table';
import { EVIDENCE, VERDICTS, type ColumnMap, type Pol, type ScreenOptions, type ScreenResult, type TableInfo } from '../engine/types';
import { useDb } from '../lib/db';
import { exampleTable } from '../lib/example';
import { openFeature } from '../lib/features';
import { baseName, saveFile } from '../lib/files';
import { cosineText, fixed, int, nameOf, percent, plural, signed } from '../lib/format';
import { CONTAINERS, REASON_TEXT, VERDICT } from '../lib/labels';
import { screeningReport } from '../lib/report';

interface Config {
  columns: ColumnMap;
  pol: Pol;
  ppm: string;
  /** bit mask, 0 = all */
  containers: number;
}

interface Done {
  /** number of the run */
  id: number;
  result: ScreenResult;
  options: ScreenOptions;
  table: TableInfo;
}

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

const range = (s: string, lo: number, hi: number) => {
  const v = parseNumber(s);
  return v >= lo && v <= hi ? null : `Use ${lo} to ${hi}`;
};

export function ScreenPage() {
  const db = useDb();
  const [table, setTable] = useState<TableInfo | null>(null);
  const [config, setConfig] = useState<Config | null>(null);
  const [msms, setMsms] = useState<{ name: string; linked: number } | null>(null);
  const [busy, setBusy] = useState<'reading' | 'msms' | Progress | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [done, setDone] = useState<Done | null>(null);
  const [editing, setEditing] = useState(true);
  const abort = useRef<AbortController>(null);
  const results = useRef<HTMLDivElement>(null);
  const runs = useRef(0);

  const set = (change: Partial<Config>) => setConfig((o) => o && { ...o, ...change });

  const open = async (source: File | string, name: string) => {
    setBusy('reading');
    setError(null);
    try {
      if (/\.(mzml|mzxml|raw|d|wiff)$/i.test(name)) throw new Error('Raw data cannot be opened. Export a feature table as CSV first.');
      const t = await call('open-table', { name, source });
      setTable(t);
      setConfig({ columns: t.guess, pol: t.pol ?? 0, ppm: '10', containers: 0 });
      setMsms(null);
      setDone(null);
      setEditing(true);
    } catch (e) {
      setError(message(e));
    } finally {
      setBusy(null);
    }
  };

  /** Relink attached MGF spectra if ID or m/z column changes. */
  const change = async (c: Partial<Config>) => {
    if (!config || !table) return;
    const next = { ...config, ...c };
    const changed = (key: keyof ColumnMap) => next.columns[key] !== config.columns[key];
    setConfig(next);
    if (msms && (changed('id') || changed('mz'))) {
      const { linked } = await call('link-msms', { table: table.id, source: 'same', columns: next.columns });
      setMsms((o) => o && { ...o, linked });
    }
  };

  const link = async (file: File | null) => {
    if (!table || !config) return;
    setBusy('msms');
    setError(null);
    try {
      const r = await call('link-msms', { table: table.id, source: file, columns: config.columns });
      if (file && !r.linked) throw new Error('No spectrum fits a row of this table. FEATURE_ID or SCANS must equal the row ID, with the same m/z.');
      setMsms(file ? { name: file.name, linked: r.linked } : null);
    } catch (e) {
      setMsms(null);
      setError(message(e));
    } finally {
      setBusy(null);
    }
  };

  const reset = () => {
    setTable(null);
    setConfig(null);
    setDone(null);
    setMsms(null);
    setError(null);
    setEditing(true);
  };

  const run = async (t: TableInfo, c: Config) => {
    const options: ScreenOptions = {
      columns: c.columns, pol: c.pol, ppm: parseNumber(c.ppm), containers: c.containers,
    };
    abort.current = new AbortController();
    setError(null);
    setBusy({ done: 0, total: t.rows });
    try {
      const result = await call('screen', { table: t.id, options }, { signal: abort.current.signal, onProgress: setBusy });
      setDone({ id: ++runs.current, result, options, table: t });
      setEditing(false);
    } catch (e) {
      if (!(e instanceof CancelledError)) setError(message(e));
    } finally {
      setBusy(null);
    }
  };

  // an effect, because it waits if the user reads another page now
  useEffect(() => {
    if (!done || editing) return;
    window.scrollTo({ top: 0 });
    results.current?.focus({ preventScroll: true });
  }, [done, editing]);

  return (
    <>
      <PageHeader icon="table" title="Table Screening" aside={<span className="muted">RT-free · m/z + MS/MS</span>} />

      {!table || !config ? (
        <>
          <DropZone className="drop-large" accept=".csv,.tsv,.txt" label="Open a feature table" busy={busy === 'reading'} onFiles={(f) => open(f[0], f[0].name)}>
            <span className="drop-icon">{busy === 'reading' ? <Spinner size={26} /> : <Icon name="upload" size={26} />}</span>
            <strong>{busy === 'reading' ? 'Reading table' : 'Open or drop a feature table'}</strong>
            <span className="muted">CSV, TSV or TXT from MS-DIAL, MZmine, XCMS or other tools</span>
          </DropZone>
          {error && <Alert tone="amber" icon="warn">{error}</Alert>}
          <div className="under-drop">
            <Button disabled={busy !== null} onClick={() => open(exampleTable(db), 'Example table.txt')}>Try an example table</Button>
            <span className="muted">Matches by m/z and MS/MS across any LC method. Your data stays on this computer.</span>
          </div>
        </>
      ) : editing || !done ? (
        <Setup
          table={table}
          config={config}
          msms={msms}
          busy={busy}
          error={error}
          set={set}
          change={change}
          onLink={link}
          onRemove={reset}
          onRun={() => run(table, config)}
          onCancel={() => abort.current?.abort()}
        />
      ) : (
        <div className="summary-bar">
          <span className="summary-text">
            <strong>{table.fileName}</strong>
            <span>{plural(table.rows, 'row')}</span>
            <span>{done.options.pol ? 'Negative' : 'Positive'}</span>
            <span>± {done.options.ppm} ppm</span>
            <span>RT-free (m/z + MS/MS)</span>
            {done.options.containers > 0 && (
              <span>{db.vocab.containers.filter((_, k) => done.options.containers & (1 << k)).map((c) => CONTAINERS[c].label).join(', ')}</span>
            )}
          </span>
          <Button onClick={() => setEditing(true)}>Edit</Button>
          <Button onClick={reset}>New table</Button>
        </div>
      )}

      {done && (
        <div ref={results} tabIndex={-1} className={cx('results', editing && 'is-old')} inert={editing}>
          <Results key={done.id} done={done} />
        </div>
      )}
    </>
  );
}

/* ----------------------------------------------------------------- setup */

interface SetupProps {
  table: TableInfo;
  config: Config;
  msms: { name: string; linked: number } | null;
  busy: 'reading' | 'msms' | Progress | null;
  error: string | null;
  set: (c: Partial<Config>) => void;
  change: (c: Partial<Config>) => void;
  onLink: (f: File | null) => void;
  onRemove: () => void;
  onRun: () => void;
  onCancel: () => void;
}

function Setup({ table, config, msms, busy, error, set, change, onLink, onRemove, onRun, onCancel }: SetupProps) {
  const db = useDb();
  const running = busy !== null && typeof busy === 'object';
  const neutral = table.columns.some((c) => /^mass$/i.test(c));
  const problems = {
    mz: config.columns.mz < 0 ? `Choose the m/z column${neutral ? '. "Mass" is usually the neutral mass' : ''}` : null,
    ppm: range(config.ppm, 1, 50),
  };
  const invalid = Object.values(problems).some(Boolean);
  const all = (1 << db.vocab.containers.length) - 1;

  return (
    <form
      tabIndex={-1}
      className={cx('panel', 'form', running && 'is-running')}
      onSubmit={(e) => {
        e.preventDefault();
        if (!busy && !invalid) onRun();
      }}
    >
      {running && <span className="run-bar" />}
      <div className="file-card">
        <FileBadge name={table.fileName} />
        <p className="num">
          {table.format !== 'Table' && `${table.format} · `}
          {plural(table.rows, 'row')}
        </p>
        <IconButton label="Remove file" icon="close" disabled={busy !== null} onClick={onRemove} />
      </div>

      {/* locked while an MS/MS file is read, because the ID column links its spectra */}
      <fieldset disabled={busy === 'msms'}>
        <ColumnFields table={table} config={config} error={problems.mz} onChange={change} />
      </fieldset>

      <div className="field-grid">
        <Field label="Polarity" group hint={table.pol === null && 'Not in the file'}>
          <Segmented block value={config.pol} onChange={(pol) => change({ pol })} options={[{ value: 0, label: 'Positive' }, { value: 1, label: 'Negative' }]} />
        </Field>
        <Field label="m/z tolerance" help="Default ± 10 ppm. Older or uncalibrated Q-TOF runs may need ± 20–25 ppm." error={problems.ppm}>
          <TextInput inputMode="decimal" unit="ppm" value={config.ppm} invalid={!!problems.ppm} onChange={(e) => set({ ppm: e.target.value })} />
        </Field>
      </div>

      <div className="field-row">
        <Field label="Containers you used" group>
          <div className="toggles">
            {db.vocab.containers.map((c, k) => (
              <Checkbox
                key={c}
                checked={!config.containers || !!(config.containers & (1 << k))}
                onChange={(on) => {
                  const now = config.containers || all;
                  const next = on ? now | (1 << k) : now & ~(1 << k);
                  // at least one container stays selected
                  if (next) set({ containers: next === all ? 0 : next });
                }}
              >
                {CONTAINERS[c].label}
              </Checkbox>
            ))}
          </div>
        </Field>
        {config.columns.ms2 < 0 && (
          <Field label="MS/MS" group className="grow" help="MGF from MZmine or MS-DIAL. FEATURE_ID or SCANS must equal the row ID.">
            {msms ? (
              <div className="file-inline">
                <FileBadge name={msms.name} />
                <span className={cx('num', msms.linked ? 'muted' : 'caution')}>{plural(msms.linked, 'row')} linked</span>
                <IconButton label="Remove MS/MS file" icon="close" size={16} disabled={busy !== null} onClick={() => onLink(null)} />
              </div>
            ) : (
              <DropZone accept=".mgf" label="Open an MS/MS file" className="drop-small" busy={busy !== null} onFiles={(f) => onLink(f[0])}>
                {busy === 'msms' ? <Spinner /> : <Icon name="upload" size={16} />}
                <span>{busy === 'msms' ? 'Reading file' : <><b>Open MGF</b> or drop it here</>}</span>
              </DropZone>
            )}
          </Field>
        )}
      </div>

      {config.columns.ms2 < 0 && !msms && (
        <Alert>Matching is RT-free (m/z + MS/MS). Without MS/MS, m/z-only hits are marked Review and never removed automatically.</Alert>
      )}
      {table.mixed && (
        <Alert tone="amber" icon="warn">This table has positive and negative ions. Only the {config.pol ? 'negative' : 'positive'} rows are screened.</Alert>
      )}
      {config.pol === 1 && <Alert>Fisherbrand and Axygen were measured in positive mode only.</Alert>}
      {error && <Alert tone="amber" icon="warn">{error}</Alert>}

      <div className="form-actions">
        {running ? (
          <>
            <Button variant="primary" busy>Screening</Button>
            <div className="grow"><ProgressBar value={busy.done / busy.total} label="Screening" /></div>
            <span className="num muted">{int(busy.done)} of {int(busy.total)}</span>
            <CancelButton onCancel={onCancel} />
          </>
        ) : (
          <Button type="submit" variant="primary" icon="play" disabled={invalid || busy !== null}>Screen {plural(table.rows, 'row')}</Button>
        )}
      </div>
    </form>
  );
}

const COLUMNS: [keyof ColumnMap, string][] = [['mz', 'm/z'], ['id', 'ID'], ['name', 'Name'], ['ms2', 'MS/MS']];

function ColumnFields({ table, config, error, onChange }: { table: TableInfo; config: Config; error: string | null; onChange: (c: Partial<Config>) => void }) {
  const [open, setOpen] = useState(config.columns.mz < 0);
  if (!open) {
    return (
      <div className="soft-line">
        <dl className="pairs">
          {COLUMNS.filter(([key]) => config.columns[key] >= 0).map(([key, label]) => (
            <div key={key}>
              <dt>{label}</dt>
              <dd>{table.columns[config.columns[key]]}</dd>
            </div>
          ))}
        </dl>
        <Button variant="ghost" onClick={() => setOpen(true)}>Change columns</Button>
      </div>
    );
  }
  const column = (key: keyof ColumnMap, label: string, empty: string, err: string | null = null) => (
    <Field label={label} error={err}>
      <Select
        value={config.columns[key]}
        options={[{ value: -1, label: empty }, ...table.columns.map((c, i) => ({ value: i, label: c }))]}
        onChange={(v) => onChange({ columns: { ...config.columns, [key]: v } })}
      />
    </Field>
  );
  return (
    <div className="field-grid is-soft">
      {column('mz', 'm/z column', 'Choose', error)}
      {column('id', 'ID column', 'Row number')}
      {column('name', 'Name column', 'None')}
      {column('ms2', 'MS/MS column', 'None')}
    </div>
  );
}

/* --------------------------------------------------------------- results */

/** strongest verdict first */
const LISTED = [...VERDICTS].reverse();

function Results({ done }: { done: Done }) {
  const db = useDb();
  const { result: r, options: o, table } = done;
  const count = useMemo(() => counts(r), [r]);
  const [tab, setTab] = useState(LISTED.find((v) => count[v] > 0) ?? 'keep');

  const rows = useMemo(() => {
    const code = VERDICTS.indexOf(tab);
    const out: number[] = [];
    for (let i = 0; i < r.rows; i++) if (r.verdict[i] === code) out.push(i);
    // strongest evidence first
    if (tab !== 'keep') out.sort((a, b) => r.evidence[b] - r.evidence[a] || (r.cosine[b] || 0) - (r.cosine[a] || 0) || a - b);
    return out;
  }, [r, tab]);

  const base = baseName(table.fileName);
  const ext = table.delimiter === '\t' ? 'txt' : 'csv';
  const save = async (keepOnly: boolean) =>
    saveFile(`${base}_LipidCAT_${keepOnly ? 'cleaned' : 'annotated'}.${ext}`, await call('export-table', { table: table.id, keepOnly }));

  const columns: Column<number>[] = [
    { key: 'id', label: 'ID', value: (i) => r.label[i], cell: (i) => <span className="name is-short">{r.label[i]}</span> },
    { key: 'mz', label: 'm/z', num: true, value: (i) => r.mz[i], cell: (i) => fixed(r.mz[i], 4) },
  ];
  if (o.columns.name >= 0) {
    columns.push({ key: 'name', label: 'Your name', drop: tab === 'keep' ? undefined : tab === 'review' ? 2 : 1, value: (i) => r.name[i], cell: (i) => <span className="name">{r.name[i] || <span className="muted">–</span>}</span> });
  }
  const reason: Column<number> = { key: 'reason', label: 'Reason', value: (i) => REASON_TEXT[r.reason[i]], cell: (i) => <span className="name">{REASON_TEXT[r.reason[i]]}</span> };
  if (tab === 'keep') {
    if (rows.some((i) => r.reason[i])) columns.push(reason);
  } else {
    columns.push(
      { key: 'match', label: 'Match', width: '26%', value: (i) => nameOf(db, r.feat[i]), cell: (i) => <span className="name"><FeatureName feat={r.feat[i]} /></span> },
      { key: 'evidence', label: 'Evidence', drop: tab === 'review' ? 1 : undefined, value: (i) => r.evidence[i], cell: (i) => evidenceText(r, i) },
      { key: 'ppm', label: 'Δ ppm', num: true, drop: 1, value: (i) => r.ppm[i], cell: (i) => signed(r.ppm[i], 1) },
    );
    if (r.withMs2) {
      columns.push({
        key: 'cosine',
        label: 'Cosine',
        num: true,
        drop: 1,
        value: (i) => r.cosine[i],
        cell: (i) => (
          <>
            {cosineText(r.cosine[i])}
            {r.evidence[i] === EVIDENCE.msms && r.matched[i] >= 1 && r.matched[i] <= 2 && (
              <Tip text={`Matched on only ${plural(r.matched[i], 'fragment peak')}. Inspect before removing.`}>
                <span className="low-peaks">{r.matched[i]}p</span>
              </Tip>
            )}
          </>
        ),
      });
    }
    // in the other lists it would repeat the evidence
    if (tab === 'review') columns.push(reason);
  }

  const { sorted, sort, onSort } = useSort(rows, columns);
  const doubtful = r.unproven > 0 && r.chance / r.unproven > 0.1;
  const resultOf = (i: number) => ({ verdict: VERDICTS[r.verdict[i]], reason: r.reason[i] });
  return (
    <>
      <ResultTabs count={count} value={tab} onChange={setTab} />

      {r.otherPol > 0 && (
        <Alert>{plural(r.otherPol, o.pol ? 'positive row' : 'negative row')} not screened. To screen them: Edit, then {o.pol ? 'Positive' : 'Negative'}.</Alert>
      )}
      {r.unproven > 0 && (
        <Alert tone={doubtful ? 'amber' : 'plain'} icon={doubtful ? 'warn' : 'info'}>
          Matching is RT-free, so m/z alone removes nothing. About <strong className="num">{int(Math.round(r.chance))}</strong> of{' '}
          <span className="num">{int(r.unproven)}</span> m/z-only matches may be chance.{!r.withMs2 && ' Add MS/MS for proof.'}{' '}
          <Help>Estimated by repeating the search with shifted m/z.</Help>
        </Alert>
      )}

      <div className="save-row">
        <SaveButton variant="primary" onSave={() => save(true)}>Cleaned table</SaveButton>
        <SaveButton onSave={() => save(false)}>Annotated table</SaveButton>
        <SaveButton
          icon="file"
          onSave={() => saveFile(`${base}_LipidCAT_report.html`, screeningReport(db, table.fileName, o, r, new Date()), 'text/html;charset=utf-8')}
        >
          Report
        </SaveButton>
        <Help>Cleaned: without the {plural(count.remove, 'row')} marked Remove. Annotated: all rows, results in new columns.</Help>
      </div>

      <div className="list-head">
        <p className="list-count">
          <strong className="num">{int(rows.length)}</strong> {rows.length === 1 ? 'row' : 'rows'} <span className="muted num">· {percent(rows.length, r.rows)}</span>
        </p>
        <Help>{VERDICT[tab].help}</Help>
      </div>
      {rows.length ? (
        <PagedTable
          label="Screened features"
          columns={columns}
          rows={sorted}
          rowKey={(i) => i}
          onRow={tab === 'keep' ? undefined : (i) => openFeature(db, r.feat[i], { feats: sorted.map((k) => r.feat[k]), at: sorted.indexOf(i), rows: sorted.map(resultOf) })}
          sort={sort}
          onSort={onSort}
        />
      ) : (
        <Empty icon={VERDICT[tab].icon} title="No rows here" />
      )}
    </>
  );
}
