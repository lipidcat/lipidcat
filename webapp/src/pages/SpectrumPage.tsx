import { useEffect, useMemo, useRef, useState } from 'react';
import { DataTable, PagedTable, useSort, type Column } from '../components/DataTable';
import { Formula, Name, TypeBadge } from '../components/FeatureParts';
import { SpectrumPlot } from '../components/SpectrumPlot';
import {
  Alert, Badge, Button, CancelButton, cx, DropZone, Empty, Field, FileBadge, Help, IconButton, PageHeader, ProgressBar, SaveButton, Segmented, Select, StepButton,
  TextInput, useFieldId,
} from '../components/ui';
import { ResultTabs, VerdictPanel } from '../components/Verdict';
import { call, CancelledError, type Progress } from '../engine/client';
import { peaksOf } from '../engine/bundle';
import { MATCH, WEAK } from '../engine/search';
import { detectSpectrumFormat, intensityColumn, readPeakList, readSpectra, type ReadResult } from '../engine/spectra-io';
import { parseNumber, parseTable, quoteField, withBom } from '../engine/table';
import { readText } from '../engine/text';
import { VERDICTS, type Db, type Pol, type QueryResult, type QuerySpectrum, type SearchOptions, type SpectrumHit, type Verdict } from '../engine/types';
import { useDb } from '../lib/db';
import { compare, openFeature, peaksFor, peakText, precursorOf, spectrumId, spectrumLabel } from '../lib/features';
import { baseName, saveFile } from '../lib/files';
import { cosineText, fixed, int, nameOf, plural, signed } from '../lib/format';
import { PAPER_SOURCE, TYPES, VERDICT } from '../lib/labels';
import { glideTo } from '../lib/scroll';

interface Results {
  /** number of the search */
  id: number;
  queries: QuerySpectrum[];
  results: QueryResult[];
  options: SearchOptions;
  source: string;
}

interface Form {
  text: string;
  mz: string;
  pol: Pol;
  rt: string;
  minMz: 50 | 85;
  scope: 'core' | 'extended';
  ppm: string;
  tol: string;
  rtTol: string;
}

const CORE = 'Best quality only';
const START: Form = { text: '', mz: '', pol: 0, rt: '', minMz: 50, scope: 'extended', ppm: '10', tol: '0.02', rtTol: '0.3' };

const inRange = (s: string, lo: number, hi: number) => {
  const v = parseNumber(s);
  return v >= lo && v <= hi ? null : `Use ${lo} to ${hi}`;
};

/** A table with m/z and RT, or with m/z and names but no peak intensities, belongs on the other page. */
function isFeatureTable(text: string): boolean {
  try {
    const { columns, guess } = parseTable(text);
    return guess.mz >= 0 && (guess.rt >= 0 || ((guess.id >= 0 || guess.name >= 0) && intensityColumn(columns) < 0));
  } catch {
    return false;
  }
}

/** A well-known entry as example input. */
function example(db: Db) {
  const f = db.feat.id.findIndex((_, i) => nameOf(db, i) === 'Irgafos 168' && db.feat.pol[i] === 0 && db.vocab.adducts[db.feat.adduct[i]] === '[M+H]+');
  const s = db.specStart[f];
  return { mz: db.spec.obs[s].toFixed(4), text: peakText(peaksOf(db, 'db', s)) };
}

export function SpectrumPage() {
  const db = useDb();
  const [form, setForm] = useState<Form>(START);
  const [file, setFile] = useState<(ReadResult & { name: string; pol: 'all' | 'some' | 'none' }) | null>(null);
  const [more, setMore] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [touched, setTouched] = useState(false);
  const [busy, setBusy] = useState<Progress | 'reading' | null>(null);
  const [out, setOut] = useState<Results | null>(null);
  const [editing, setEditing] = useState(true);
  const abort = useRef<AbortController>(null);
  const results = useRef<HTMLDivElement>(null);
  const searches = useRef(0);

  const set = (change: Partial<Form>) => setForm((o) => ({ ...o, ...change }));

  /** If all spectra state the same polarity, the control shows it, and a click corrects it. */
  const addFile = (name: string, r: ReadResult) => {
    const pols = new Set(r.spectra.map((s) => s.pol));
    const [pol] = pols;
    if (pols.size === 1 && pol !== null) {
      set({ pol });
      setFile({ name, skipped: r.skipped, spectra: r.spectra.map((s) => ({ ...s, pol: null })), pol: 'all' });
    } else setFile({ name, ...r, pol: pols.size === 1 ? 'none' : 'some' });
  };

  // pasted MGF / MSP text fills the other fields
  const paste = (text: string) => {
    setError(null);
    if (detectSpectrumFormat(text) === 'peaks') {
      set({ text });
      return;
    }
    try {
      const { spectra, skipped } = readSpectra(text);
      if (spectra.length === 1) {
        const s = spectra[0];
        // its RT is left out, as for files: it belongs to another LC method
        set({ text: peakText(s.peaks), mz: s.mz.toFixed(4), pol: s.pol ?? form.pol, rt: '' });
      } else if (spectra.length) addFile('Pasted spectra', { spectra, skipped });
      else set({ text });
    } catch {
      set({ text });
    }
  };

  const openFile = async (f: File) => {
    setError(null);
    setBusy('reading');
    try {
      if (/\.(mzml|mzxml|raw|d|wiff)$/i.test(f.name)) throw new Error('Raw data cannot be opened. Export the MS/MS spectra as MGF or MSP.');
      // the start of the file shows its format; large files are read by the worker only
      if (detectSpectrumFormat(await readText(f.slice(0, 100_000))) === 'peaks') {
        const text = await readText(f);
        if (isFeatureTable(text)) throw new Error('This is a feature table. Use Table Screening.');
        paste(text);
        return;
      }
      const r = await call('read-spectra', { source: f });
      if (!r.spectra.length) throw new Error('No MS/MS spectrum with a precursor m/z was found in this file.');
      addFile(f.name, r);
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(null);
    }
  };

  const peaks = useMemo(() => readPeakList(form.text), [form.text]);
  const problems = {
    peaks: file || peaks.mz.length ? null : form.text.trim() ? 'No peaks found. Use one "m/z intensity" pair per line.' : 'Paste a spectrum',
    mz: file || parseNumber(form.mz) > 0 ? null : 'Enter the precursor m/z',
    rt: file || !form.rt.trim() || parseNumber(form.rt) > 0 ? null : 'Enter a number',
    ppm: inRange(form.ppm, 1, 50),
    tol: inRange(form.tol, 0.001, 0.5),
    rtTol: file || !form.rt.trim() ? null : inRange(form.rtTol, 0.05, 10),
  };
  const invalid = Object.values(problems).some(Boolean);

  const run = async (over: Partial<Form> = {}) => {
    const f = { ...form, ...over };
    const options: SearchOptions = {
      ppm: parseNumber(f.ppm), tol: parseNumber(f.tol), minMz: f.minMz, scope: f.scope, pol: f.pol,
      rtTol: !file && f.rt.trim() ? parseNumber(f.rtTol) : null,
    };
    const queries: QuerySpectrum[] = file && !over.text
      ? file.spectra
      : [{ title: 'Your spectrum', mz: parseNumber(f.mz), pol: f.pol, rt: f.rt.trim() ? parseNumber(f.rt) : null, peaks: readPeakList(f.text) }];
    abort.current = new AbortController();
    setError(null);
    setBusy({ done: 0, total: queries.length });
    try {
      const found = await call('search', { queries, options }, { signal: abort.current.signal, onProgress: setBusy });
      setOut({ id: ++searches.current, queries, results: found, options, source: file && !over.text ? file.name : `m/z ${parseNumber(f.mz).toFixed(4)}` });
      setEditing(false);
    } catch (e) {
      if (!(e instanceof CancelledError)) setError(e instanceof Error ? e.message : String(e));
    } finally {
      setBusy(null);
    }
  };

  useEffect(() => {
    if (!out || editing) return;
    window.scrollTo({ top: 0 });
    results.current?.focus({ preventScroll: true });
  }, [out, editing]);

  const clear = () => {
    setForm({ ...START, pol: form.pol });
    setFile(null);
    setOut(null);
    setError(null);
    setTouched(false);
    setEditing(true);
  };

  const running = busy !== null && busy !== 'reading';

  return (
    <>
      <PageHeader icon="spectrum" title="Spectrum Search" />

      {editing || !out ? (
        <form
          tabIndex={-1}
          className={cx('panel', 'form', running && 'is-running')}
          onSubmit={(e) => {
            e.preventDefault();
            setTouched(true);
            // a wrong value must not stay hidden
            if (problems.ppm || problems.tol || problems.rt || problems.rtTol) setMore(true);
            if (!invalid && !busy) void run();
          }}
        >
          {running && <span className="run-bar" />}
          <div className="spectrum-form">
            {file ? (
              <div className="file-card">
                <FileBadge name={file.name} />
                <p>
                  <strong className="num">{int(file.spectra.length)}</strong> {file.spectra.length === 1 ? 'spectrum' : 'spectra'}
                  {file.skipped > 0 && <span className="muted"> · {int(file.skipped)} skipped (no MS/MS or precursor)</span>}
                </p>
                <IconButton label="Remove file" icon="close" disabled={busy !== null} onClick={() => setFile(null)} />
              </div>
            ) : (
              <Field label="Spectrum" hint={peaks.mz.length > 0 && `${plural(peaks.mz.length, 'peak')} · m/z ${peaks.mz[0].toFixed(2)}–${peaks.mz[peaks.mz.length - 1].toFixed(2)}`} error={touched || (form.text.trim() && !peaks.mz.length) ? problems.peaks : null}>
                <SpectrumInput value={form.text} onChange={paste} onFile={openFile} reading={busy === 'reading'} />
              </Field>
            )}
            <div className="form-side">
              {!file && (
                <Field label="Precursor m/z" error={touched ? problems.mz : null}>
                  <TextInput inputMode="decimal" placeholder="647.4590" value={form.mz} invalid={touched && !!problems.mz} onChange={(e) => set({ mz: e.target.value })} />
                </Field>
              )}
              <Field
                label="Polarity"
                group
                hint={file?.pol === 'none' && 'Not in the file'}
                help={file?.pol === 'some' && 'Used for spectra that do not state it.'}
              >
                <Segmented block value={form.pol} onChange={(pol) => set({ pol })} options={[{ value: 0, label: 'Positive' }, { value: 1, label: 'Negative' }]} />
              </Field>
              <Field label="Compared fragments" group help="Low fragments differ between instruments. Choose m/z ≥ 85 if your instrument has a low-mass cut-off.">
                <Segmented block value={form.minMz} onChange={(minMz) => set({ minMz })} options={[{ value: 50, label: 'm/z ≥ 50' }, { value: 85, label: 'm/z ≥ 85' }]} />
              </Field>
            </div>
          </div>

          {more && (
            <div className="form-more">
              <Field label="Library">
                <Select value={form.scope} onChange={(scope) => set({ scope })} options={[{ value: 'extended', label: 'All spectra' }, { value: 'core', label: CORE }]} />
              </Field>
              <Field label="Precursor tolerance" error={problems.ppm}>
                <TextInput inputMode="decimal" unit="ppm" value={form.ppm} invalid={!!problems.ppm} onChange={(e) => set({ ppm: e.target.value })} />
              </Field>
              <Field label="Fragment tolerance" error={problems.tol}>
                <TextInput inputMode="decimal" unit="Da" value={form.tol} invalid={!!problems.tol} onChange={(e) => set({ tol: e.target.value })} />
              </Field>
              {!file && (
                <>
                  <Field label="RT" help={`Only useful with the LC method of ${PAPER_SOURCE}.`} error={problems.rt}>
                    <TextInput inputMode="decimal" unit="min" placeholder="Not used" value={form.rt} invalid={!!problems.rt} onChange={(e) => set({ rt: e.target.value })} />
                  </Field>
                  <Field label="RT tolerance" error={problems.rtTol}>
                    <TextInput inputMode="decimal" unit="min" value={form.rtTol} disabled={!form.rt.trim()} invalid={!!problems.rtTol} onChange={(e) => set({ rtTol: e.target.value })} />
                  </Field>
                </>
              )}
            </div>
          )}

          {error && <Alert tone="amber" icon="warn">{error}</Alert>}

          <div className="form-actions">
            {running ? (
              <>
                <Button variant="primary" busy>Searching</Button>
                {busy.total > 1 && (
                  <>
                    <div className="grow"><ProgressBar value={busy.done / busy.total} label="Search" /></div>
                    <span className="num muted">{int(busy.done)} of {int(busy.total)}</span>
                    <CancelButton onCancel={() => abort.current?.abort()} />
                  </>
                )}
              </>
            ) : (
              <>
                <Button type="submit" variant="primary" icon="search" disabled={busy === 'reading'}>Search</Button>
                <Button
                  disabled={busy !== null}
                  onClick={() => {
                    const e = example(db);
                    setFile(null);
                    setTouched(false);
                    const next = { ...START, ...e };
                    setForm(next);
                    void run(next);
                  }}
                >
                  Example: Irgafos 168
                </Button>
                <span className="spacer" />
                <Button variant="ghost" icon="sliders" aria-expanded={more} onClick={() => setMore(!more)}>{more ? 'Fewer options' : 'More options'}</Button>
              </>
            )}
          </div>
        </form>
      ) : (
        <div className="summary-bar">
          <span className="summary-text">
            <strong>{out.source}</strong>
            <span>{out.queries.length > 1 ? plural(out.queries.length, 'spectrum', 'spectra') : plural(out.queries[0].peaks.mz.length, 'peak')}</span>
            <span>{polarities(out)}</span>
            <span>± {out.options.ppm} ppm</span>
            {out.options.rtTol !== null && <span>RT {out.queries[0].rt?.toFixed(2)} ± {out.options.rtTol} min</span>}
            <span>Fragments m/z ≥ {out.options.minMz}{out.options.tol === Number(START.tol) ? '' : `, ± ${out.options.tol} Da`}</span>
            {out.options.scope === 'core' && <span>{CORE}</span>}
          </span>
          <Button onClick={() => setEditing(true)}>Edit</Button>
          <Button onClick={clear}>New search</Button>
        </div>
      )}

      {out && (
        <div ref={results} tabIndex={-1} className={cx('results', editing && 'is-old')} inert={editing} key={out.id}>
          {out.queries.length === 1 ? (
            <Single query={out.queries[0]} result={out.results[0]} options={out.options} />
          ) : (
            <Batch out={out} />
          )}
        </div>
      )}
    </>
  );
}

function SpectrumInput({ value, onChange, onFile, reading }: { value: string; onChange: (v: string) => void; onFile: (f: File) => void; reading: boolean }) {
  const id = useFieldId();
  return (
    <div className="spectrum-input">
      <textarea
        id={id}
        className="mono"
        placeholder={'57.0702\t100\n147.1170\t98\n…'}
        value={value}
        spellCheck={false}
        onChange={(e) => onChange(e.target.value)}
      />
      <DropZone accept=".mgf,.msp,.txt,.csv,.tsv" label="Open a spectrum file" busy={reading} onFiles={(f) => onFile(f[0])}>
        <span>{reading ? 'Reading file' : <><b>Open file</b> or drop it here</>}</span>
        <small>MGF, MSP, TXT</small>
      </DropZone>
    </div>
  );
}

/** What was really searched: spectra may state their own polarity. */
function polarities(out: Results): string {
  const used = new Set(out.queries.map((q) => q.pol ?? out.options.pol));
  return used.size > 1 ? 'Positive and negative' : used.has(1) ? 'Negative' : 'Positive';
}

/** Empty = unknown compound */
const hitName = (db: Db, h: SpectrumHit) => (h.kind === 'db' ? nameOf(db, h.feat) : db.strings[db.std.short[h.index]]);
const hitFormula = (db: Db, h: SpectrumHit) => db.strings[h.kind === 'db' ? db.comp.formula[db.feat.comp[h.feat]] : db.std.formula[h.index]];
const hitAdduct = (db: Db, h: SpectrumHit) => db.vocab.adducts[h.kind === 'db' ? db.feat.adduct[h.feat] : db.std.adduct[h.index]];

function sentence(db: Db, r: QueryResult, o: SearchOptions): string {
  if (r.verdict === 'keep') {
    if (!r.usable) return 'No usable fragments after filtering.';
    return r.candidates ? `${plural(r.candidates, 'entry', 'entries')} with this m/z, but no MS/MS match.` : `No reference MS/MS with this precursor m/z${o.rtTol === null ? '' : ' and RT'}.`;
  }
  const h = r.hits[r.decisive];
  const what = hitName(db, h) || 'an unknown contaminant';
  if (r.verdict === 'review') return `Weak match: ${what}, cosine ${cosineText(h.cosine)}.`;
  if (r.verdict === 'flag') return `${what}, cosine ${cosineText(h.cosine)}. Released by containers, but also a natural lipid.`;
  return `Matches ${what}, cosine ${cosineText(h.cosine)}.`;
}

function Single({ query, result, options }: { query: QuerySpectrum; result: QueryResult; options: SearchOptions }) {
  const db = useDb();
  const [picked, setPicked] = useState(Math.max(0, result.decisive));
  const plotCard = useRef<HTMLDivElement>(null);
  const hit = result.hits[picked] as SpectrumHit | undefined;
  const ref = hit && { kind: hit.kind, index: hit.index };
  const peaks = ref && peaksFor(db, ref);
  const cmp = ref && peaks ? compare(query.peaks, query.mz, peaks, precursorOf(db, ref), options.minMz, options.tol) : null;
  // entries without a common peak are not listed, unless there are no others
  const useful = result.hits.filter((h) => h.cosine > 0).length;
  const rows = useful ? result.hits.slice(0, useful) : result.hits;
  const dbHits = useMemo(() => rows.filter((h) => h.kind === 'db'), [rows]);
  const dbFeats = useMemo(() => dbHits.map((h) => h.feat), [dbHits]);

  const openHit = (h: SpectrumHit) => {
    setPicked(result.hits.indexOf(h));
    if (h.kind === 'db') openFeature(db, h.feat, { feats: dbFeats, at: dbHits.indexOf(h) });
    else glideTo(plotCard.current, 'start');
  };

  const columns: Column<SpectrumHit>[] = [
    {
      key: 'name', label: 'Name', width: '30%',
      cell: (h) => (
        <span className="name-cell">
          <span className="name"><Name>{hitName(db, h)}</Name></span>
          <span className="only-small muted">{h.kind === 'db' ? TYPES[db.feat.action[h.feat]].label : 'Standard'}</span>
        </span>
      ),
    },
    { key: 'cos', label: 'Cosine', num: true, cell: (h) => <strong className={cx(h.cosine < WEAK && 'muted')}>{cosineText(h.cosine)}</strong> },
    { key: 'ent', label: 'Entropy', num: true, drop: 1, cell: (h) => h.entropy.toFixed(2) },
    { key: 'match', label: 'Matched peaks', num: true, drop: 1, cell: (h) => h.matched },
    { key: 'ppm', label: 'Δ ppm', num: true, cell: (h) => signed(h.ppm, 1) },
    ...(query.rt !== null ? [{ key: 'rt', label: 'Δ RT', num: true, drop: 1 as const, cell: (h: SpectrumHit) => (h.dRt === null ? '–' : signed(h.dRt, 2)) }] : []),
    { key: 'adduct', label: 'Adduct', drop: 2, cell: (h) => hitAdduct(db, h) },
    { key: 'formula', label: 'Formula', drop: 1, cell: (h) => <Formula>{hitFormula(db, h)}</Formula> },
    { key: 'type', label: 'Type', drop: 2, cell: (h) => (h.kind === 'db' ? <TypeBadge action={db.feat.action[h.feat]} /> : <Badge>Standard</Badge>) },
    {
      key: 'plot',
      label: <span className="sr-only">Compare</span>,
      width: 44,
      cell: (h) => (
        <IconButton
          icon="spectrum"
          size={15}
          label="Compare in mirror plot"
          className={cx('icon-btn-sm', 'row-compare', h === hit && 'is-on')}
          aria-pressed={h === hit}
          onClick={(e) => {
            e.stopPropagation();
            setPicked(result.hits.indexOf(h));
            glideTo(plotCard.current, 'start');
          }}
        />
      ),
    },
  ];

  return (
    <>
      <VerdictPanel verdict={result.verdict}>{sentence(db, result, options)}</VerdictPanel>

      {hit && peaks && cmp && ref ? (
        <>
          <div ref={plotCard} className="panel">
            <div className="section-head">
              <h2><Name>{hitName(db, hit)}</Name></h2>
              <span className="spacer" />
              <span className="num scores">
                Cosine <strong>{cosineText(hit.cosine)}</strong>
                <Help>1 = identical, 0 = nothing in common. {MATCH.toFixed(2)} or more counts as a match.</Help>
              </span>
              <span className="num scores">
                Entropy <strong>{hit.entropy.toFixed(2)}</strong>
              </span>
              {hit.kind === 'db' && <Button onClick={() => openFeature(db, hit.feat, { feats: dbFeats, at: dbHits.indexOf(hit) })}>View entry</Button>}
            </div>
            <SpectrumPlot
              key={spectrumId(db, ref)}
              top={{ peaks: query.peaks, label: 'Your spectrum', compared: cmp.a }}
              bottom={{ peaks, label: spectrumLabel(db, ref), compared: cmp.b }}
              precursor={query.mz}
            />
          </div>
          <div className="list-head">
            <p className="list-count">
              <strong className="num">{int(rows.length)}</strong> {rows.length === 1 ? 'entry' : 'entries'} within ± {options.ppm} ppm
              {rows.length < result.candidates && ' with matched peaks'}
            </p>
          </div>
          <DataTable
            label="Matching entries"
            columns={columns}
            rows={rows}
            rowKey={(h) => `${h.kind}${h.index}`}
            selected={(h) => h === hit}
            onRow={openHit}
          />
        </>
      ) : (
        <div className="panel">
          <SpectrumPlot top={{ peaks: query.peaks, label: 'Your spectrum' }} precursor={query.mz} />
        </div>
      )}
    </>
  );
}

const VERDICT_ORDER: Verdict[] = ['remove', 'flag', 'review', 'keep'];

function Batch({ out }: { out: Results }) {
  const db = useDb();
  const count = useMemo(() => {
    const c = Object.fromEntries(VERDICTS.map((v) => [v, 0])) as Record<Verdict, number>;
    for (const r of out.results) c[r.verdict]++;
    return c;
  }, [out]);
  const [tab, setTab] = useState<Verdict>(VERDICT_ORDER.find((v) => count[v] > 0) ?? 'keep');
  const [picked, setPicked] = useState(-1);
  const list = useRef<HTMLDivElement>(null);
  const detail = useRef<HTMLDivElement>(null);
  const rows = useMemo(() => out.results.map((_, i) => i).filter((i) => out.results[i].verdict === tab), [out, tab]);

  const csv = () => {
    const head = ['title', 'id', 'precursor_mz', 'rt_min', 'verdict', 'name', 'formula', 'adduct', 'cosine', 'entropy', 'matched_peaks', 'ppm', 'reference', 'db_action', 'db_version'];
    const lines = out.results.map((r, i) => {
      const q = out.queries[i];
      const h = r.hits[Math.max(0, r.decisive)];
      const hit = h && r.verdict !== 'keep' ? [
        hitName(db, h) || 'Unknown', hitFormula(db, h), hitAdduct(db, h), h.cosine.toFixed(3), h.entropy.toFixed(3), h.matched, h.ppm.toFixed(2),
        h.kind === 'db' ? db.feat.id[h.feat] : db.std.id[h.index], h.kind === 'db' ? db.vocab.actions[db.feat.action[h.feat]] : 'AUTHENTIC_STANDARD',
      ] : new Array(9).fill('');
      return [q.title, q.key ?? '', q.mz.toFixed(5), q.rt === null ? '' : q.rt.toFixed(3), r.verdict, ...hit, db.version].map((v) => quoteField(v, ',')).join(',');
    });
    saveFile(`${baseName(out.source)}_LipidCAT.csv`, withBom(`${[head.join(','), ...lines].join('\r\n')}\r\n`), 'text/csv;charset=utf-8');
  };

  const best = (i: number) => out.results[i].hits[out.results[i].decisive];
  const columns: Column<number>[] = [
    { key: 'title', label: 'Spectrum', width: tab === 'keep' ? '60%' : '34%', value: (i) => out.queries[i].title, cell: (i) => <span className="name is-title">{out.queries[i].title}</span> },
    { key: 'mz', label: 'm/z', num: true, value: (i) => out.queries[i].mz, cell: (i) => out.queries[i].mz.toFixed(4) },
    { key: 'rt', label: 'RT', num: true, drop: 1, value: (i) => out.queries[i].rt ?? NaN, cell: (i) => fixed(out.queries[i].rt ?? NaN, 2) },
  ];
  if (tab !== 'keep') {
    columns.push(
      { key: 'hit', label: 'Match', width: '34%', value: (i) => hitName(db, best(i)), cell: (i) => <span className="name"><Name>{hitName(db, best(i))}</Name></span> },
      { key: 'cos', label: 'Cosine', num: true, value: (i) => best(i).cosine, cell: (i) => cosineText(best(i).cosine) },
      {
        key: 'open',
        label: <span className="sr-only">Entry</span>,
        width: 44,
        cell: (i) => {
          const h = best(i);
          if (h.kind !== 'db') return null;
          return (
            <IconButton
              icon="eye"
              size={15}
              label="View entry"
              className="icon-btn-sm row-compare"
              onClick={(e) => {
                e.stopPropagation();
                openFeature(db, h.feat);
              }}
            />
          );
        },
      },
    );
  }
  const { sorted, sort, onSort } = useSort(rows, columns);
  const at = sorted.indexOf(picked);
  const query = out.queries[picked];
  const back = () => {
    const row = list.current?.querySelector('.is-selected');
    glideTo(row ?? list.current, row ? 'center' : 'start');
  };

  return (
    <>
      <ResultTabs count={count} value={tab} onChange={(v) => { setTab(v); setPicked(-1); }} />
      <div className="list-head">
        <p className="list-count">{VERDICT[tab].help}</p>
        <span className="spacer" />
        <SaveButton onSave={csv}>Results (CSV)</SaveButton>
      </div>
      {rows.length ? (
        <div ref={list}>
          <PagedTable
            label="Searched spectra"
            columns={columns}
            rows={sorted}
            rowKey={(i) => i}
            sort={sort}
            onSort={onSort}
            selected={(i) => i === picked}
            onRow={(i) => {
              setPicked(i);
              requestAnimationFrame(() => glideTo(detail.current));
            }}
          />
        </div>
      ) : (
        <Empty icon={VERDICT[tab].icon} title="No spectra here" />
      )}
      {query && (
        <div ref={detail} className="batch-detail">
          <div className="list-head">
            <p className="list-count" aria-live="polite">
              <strong>{query.title}</strong>{' '}
              <span className="muted num">m/z {query.mz.toFixed(4)}{query.rt !== null && ` · RT ${query.rt.toFixed(2)} min`}</span>
            </p>
            <span className="spacer" />
            <Button icon="up" onClick={back}>Back to list</Button>
            <StepButton label="Previous spectrum" icon="left" end={at <= 0} onClick={() => setPicked(sorted[at - 1])} />
            <StepButton label="Next spectrum" icon="right" end={at === sorted.length - 1} onClick={() => setPicked(sorted[at + 1])} />
          </div>
          <Single key={picked} query={query} result={out.results[picked]} options={out.options} />
        </div>
      )}
    </>
  );
}
