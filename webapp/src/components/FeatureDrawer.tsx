import { useEffect, useMemo, useReducer, useRef, useState } from 'react';
import { MATCH } from '../engine/search';
import { writeSpectrum } from '../engine/spectra-io';
import { ACTION, GRADE_D } from '../engine/types';
import { useDb } from '../lib/db';
import {
  compare, featureIndex, getPlaylist, peaksFor, peakText, precursorOf, qualityOf, refKey, spectraOf, spectrumId, spectrumLabels,
  standardsOf, stepTo, type RowResult, type SpectrumRef,
} from '../lib/features';
import { copyText, saveFile, useFlash } from '../lib/files';
import { cosineText, fixed, fold, formulaOf, nameOf, percent } from '../lib/format';
import {
  BLANKS, CONTAINERS, ELUTION, GRADES, INSTRUMENTS, LEVELS, MS1_ADVICE, PAPER, paperNumber, REASON_TEXT, sourceLabel, TYPES, unitLabel, VERDICT,
} from '../lib/labels';
import { closeParam, href, setParam, useRoute } from '../lib/router';
import { hasSelection } from './DataTable';
import { FeatureName, Formula, TypeBadge } from './FeatureParts';
import { Icon } from './Icon';
import { SpectrumPlot } from './SpectrumPlot';
import { Structure } from './Structure';
import { Badge, CopyButton, cx, Empty, Help, IconButton, Menu, Select, Tip } from './ui';

const close = () => closeParam('feature');

/** Details of one entry. Open whenever the address contains ?feature=ID */
export function FeatureDrawer() {
  const db = useDb();
  const { page, params } = useRoute();
  const id = params.get('feature');
  const feat = id ? featureIndex(db, id) : -1;
  const dialog = useRef<HTMLDialogElement>(null);
  const body = useRef<HTMLDivElement>(null);
  const shown = useRef(false);
  /** the mouse was pressed beside the panel */
  const beside = useRef(false);

  useEffect(() => {
    const d = dialog.current!;
    if (id && !d.open) {
      // the page behind keeps its width when its scroll bar goes
      const root = document.documentElement;
      root.style.setProperty('--bar', `${window.innerWidth - root.clientWidth}px`);
      d.showModal();
      body.current?.focus(); // so that the keyboard scrolls the content
    } else if (!id && shown.current) {
      d.close();
      // opened by a link: there is no row that gets the focus back
      if (document.activeElement === document.body) document.getElementById('main')?.focus({ preventScroll: true });
    }
    shown.current = !!id;
    body.current?.scrollTo(0, 0);
  }, [id]);

  // the focused row or button may be gone or disabled now: without focus the arrow keys do nothing
  useEffect(() => {
    const at = document.activeElement as HTMLButtonElement | null;
    if (dialog.current!.open && (!dialog.current!.contains(at) || at?.disabled)) body.current?.focus({ preventScroll: true });
  });

  const list = getPlaylist();
  // another entry was opened inside the panel: it may be in the list too
  const at = useMemo(() => (list.feats[list.at] === feat ? list.at : Array.prototype.indexOf.call(list.feats, feat)), [list, feat]);
  const [, redraw] = useReducer((n: number) => n + 1, 0);
  const step = (d: number) => {
    if (at < 0 || list.feats[at + d] === undefined) return;
    stepTo(db, at + d);
    redraw(); // the next row can have the same entry
  };

  return (
    <dialog
      ref={dialog}
      className="drawer"
      aria-label="Entry details"
      onCancel={(e) => {
        e.preventDefault();
        close();
      }}
      onPointerDown={(e) => {
        beside.current = e.target === dialog.current;
      }}
      // not after marking text in the panel, and not by the second click of the double click that opened it
      onClick={(e) => e.target === dialog.current && beside.current && e.detail < 2 && close()}
      onKeyDown={(e) => {
        if (e.altKey || e.ctrlKey || e.metaKey || e.shiftKey) return; // Alt + Left is Back
        if ((e.target as Element).closest('input, select, textarea, .plot-area, .menu-list')) return;
        if (e.key === 'ArrowLeft') step(-1);
        if (e.key === 'ArrowRight') step(1);
      }}
    >
      {id && (
        <div className="drawer-inner">
          <header className="drawer-bar">
            <span className="mono drawer-id">{id}</span>
            {feat >= 0 && <CopyButton label="Copy ID" text={id} />}
            <span className="spacer" />
            {at >= 0 && list.feats.length > 1 && (
              <>
                <IconButton label="Previous entry" icon="left" disabled={at === 0} onClick={() => step(-1)} />
                <IconButton label="Next entry" icon="right" disabled={at === list.feats.length - 1} onClick={() => step(1)} />
              </>
            )}
            <IconButton label="Close" icon="close" onClick={close} />
          </header>
          <div className="drawer-body" ref={body} tabIndex={-1}>
            {feat >= 0 ? <Detail key={feat} feat={feat} row={page === 'screen' ? list.rows?.[at] : undefined} /> : <Empty icon="search" title={`${id} is not in this version.`} />}
          </div>
        </div>
      )}
    </dialog>
  );
}

/** `row`: the entry was opened from a screened table, so its result is shown and not the general advice */
function Detail({ feat, row }: { feat: number; row?: RowResult }) {
  const db = useDb();
  const { comp, strings, vocab, structures } = db;
  const f = db.feat;
  const c = f.comp[feat];
  const full = strings[comp.name[c]];
  const short = nameOf(db, feat);
  const structure = comp.structure[c];
  const type = TYPES[f.action[feat]];
  const lipid = f.action[feat] === ACTION.lipid;
  const weak = f.grade[feat] === GRADE_D && !lipid;
  const verdict = row && VERDICT[row.verdict];
  const level = LEVELS[f.level[feat]];
  const grade = GRADES[f.grade[feat]];
  const spectra = useMemo(() => spectraOf(db, feat), [db, feat]);
  const [linked, flash] = useFlash();

  const exportSpectra = (format: 'msp' | 'mgf') =>
    saveFile(`${f.id[feat]}.${format}`, spectra.map((s) => writeSpectrum(db, s.index, format)).join('\n'));

  return (
    <>
      <div className="detail-head">
        <h2>{short || <span className="muted">Unknown</span>}</h2>
        {full && full !== short && <p className="muted detail-full">{full}</p>}
        <div className="badges">
          <TypeBadge action={f.action[feat]} />
          <Tip focusable text={level.help}><Badge>{level.label}</Badge></Tip>
          <Tip focusable text={grade.help}><Badge>Grade {grade.label}</Badge></Tip>
          {comp.family[c] === 1 && <Tip focusable text="One name for many related entries. The exact structure is open."><Badge>Family name</Badge></Tip>}
        </div>
      </div>

      <div className={cx('verdict-line', `tone-${verdict?.tone ?? (lipid ? 'amber' : 'plain')}`)}>
        <Icon name={verdict?.icon ?? (lipid ? 'flag' : 'info')} size={18} />
        <span>{verdict ? `${verdict.label}. ${REASON_TEXT[row.reason]}.` : weak ? MS1_ADVICE : type.advice}</span>
        <Menu
          label={linked ? 'Link copied' : 'Export'}
          icon={linked ? 'check' : 'download'}
          items={[
            ...(spectra.length
              ? [
                  { label: 'Spectra', hint: 'MSP', onSelect: () => exportSpectra('msp') },
                  { label: 'Spectra', hint: 'MGF', onSelect: () => exportSpectra('mgf') },
                ]
              : []),
            {
              label: 'Copy link',
              onSelect: async () => {
                await copyText(new URL(href('database', { feature: f.id[feat] }), document.baseURI).href);
                flash();
              },
            },
          ]}
        />
      </div>

      <div className={cx('facts-grid', structure < 0 && 'no-structure')}>
        {structure >= 0 && (
          <div className="structure-box">
            <Structure db={db} index={structure} title={short} />
          </div>
        )}
        <dl className="facts">
          <div><dt>m/z</dt><dd className="num strong">{f.mz[feat].toFixed(4)}</dd></div>
          <div><dt>Reference RT</dt><dd className="num strong">{fixed(f.rt[feat], 2)} min</dd></div>
          <div><dt>Adduct</dt><dd>{vocab.adducts[f.adduct[feat]]}</dd></div>
          <div><dt>Formula</dt><dd><Formula>{strings[comp.formula[c]]}</Formula></dd></div>
          <div><dt>Class</dt><dd>{vocab.categories[comp.cat[c]].label}</dd></div>
          <div><dt>Elution</dt><dd>{ELUTION[f.elution[feat]]}</dd></div>
          {structure >= 0 && (
            <>
              <div className="is-wide">
                <dt>InChIKey</dt>
                <dd>
                  <span className="mono ellipsis">{structures.inchikey[structure]}</span>
                  <CopyButton label="Copy InChIKey" text={structures.inchikey[structure]} />
                </dd>
              </div>
              <div className="is-wide">
                <dt>SMILES</dt>
                <dd>
                  <span className="mono ellipsis">{structures.smiles[structure]}</span>
                  <CopyButton label="Copy SMILES" text={structures.smiles[structure]} />
                </dd>
              </div>
            </>
          )}
        </dl>
      </div>

      <Spectra feat={feat} spectra={spectra} />
      <Containers feat={feat} />
      <RetentionTimes feat={feat} />
      <Related feat={feat} />
      <Note feat={feat} />
    </>
  );
}

function Spectra({ feat, spectra }: { feat: number; spectra: SpectrumRef[] }) {
  const db = useDb();
  const standards = useMemo(() => standardsOf(db, feat), [db, feat]);
  const labels = useMemo(() => spectrumLabels(db, [...spectra, ...standards]), [db, spectra, standards]);
  const label = (s: SpectrumRef) => labels.get(refKey(s))!;
  const [shown, setShown] = useState(0);
  // first choice for the comparison: a standard, then another instrument
  const [other, setOther] = useState<string>(() => {
    const best = standards[0] ?? spectra.find((s) => db.spec.inst[s.index] !== db.spec.inst[spectra[0]?.index]);
    return best ? refKey(best) : '';
  });

  if (!spectra.length) {
    return (
      <section>
        <h3>MS/MS</h3>
        <Empty icon="spectrum" title="No usable MS/MS spectrum" />
      </section>
    );
  }

  const a = spectra[Math.min(shown, spectra.length - 1)];
  const choices = [...spectra.filter((s) => s !== a), ...standards];
  const b = choices.find((s) => refKey(s) === other);
  const pa = peaksFor(db, a);
  const pb = b && peaksFor(db, b);
  const cmp = b && pb ? compare(pa, precursorOf(db, a), pb, precursorOf(db, b), 50) : null;
  const purity = db.spec.purity[a.index];

  return (
    <section>
      <div className="section-head">
        <h3>MS/MS</h3>
        <span className="spacer" />
        {cmp && (
          <span className="num scores">
            Cosine <strong>{cosineText(cmp.cosine)}</strong>
            <Help>1 = identical, 0 = nothing in common. {MATCH.toFixed(2)} or more counts as a match.</Help>
          </span>
        )}
      </div>
      <div className="plot-controls">
        <Select
          label="Spectrum"
          value={shown}
          onChange={(i) => {
            // the compared spectrum moves to the top: swap the two
            if (refKey(spectra[i]) === other) setOther(refKey(a));
            setShown(i);
          }}
          options={spectra.map((s, i) => ({ value: i, label: label(s) }))}
        />
        {choices.length > 0 && (
          <>
            <span className="muted">vs</span>
            <Select
              label="Compare with"
              value={b ? other : ''}
              onChange={setOther}
              options={[{ value: '', label: 'No comparison' }, ...choices.map((s) => ({ value: refKey(s), label: label(s) }))]}
            />
          </>
        )}
      </div>
      <SpectrumPlot
        top={{ peaks: pa, label: b && label(a), compared: cmp?.a }}
        bottom={b && pb ? { peaks: pb, label: label(b), compared: cmp?.b } : undefined}
        precursor={precursorOf(db, a)}
      />
      <div className="plot-meta">
        {db.spec.conflict[a.index] > 0 && <span className="caution"><Icon name="warn" size={14} /> Differs from another platform</span>}
        <span>{qualityOf(db, a)}</span>
        {Number.isFinite(purity) && <span>Purity {percent(purity, 1)}</span>}
        <span className="num">{pa.mz.length} peaks</span>
        <span className="mono">{spectrumId(db, a)}</span>
        <span className="spacer" />
        <CopyButton label="Copy peaks" text={() => peakText(pa)} />
      </div>
    </section>
  );
}

function Containers({ feat }: { feat: number }) {
  const db = useDb();
  const { evid, vocab } = db;
  const rows: number[] = [];
  for (let i = db.evidStart[feat]; i < db.evidStart[feat + 1]; i++) rows.push(i);
  return (
    <section>
      <h3>Containers</h3>
      <div className="table-wrap">
        <table className="table is-compact">
          <thead>
            <tr>
              <th>Container</th>
              <th>Platforms</th>
              <th className="is-num">
                <span className="th-help">vs blank <Help>Signal in the container extract divided by the blank.</Help></span>
              </th>
              <th className="is-num drop-2">Replicates</th>
              <th className="is-num">MS/MS</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((i) => (
              <tr key={i}>
                <td>{CONTAINERS[vocab.containers[evid.cont[i]]].label}</td>
                <td className="may-wrap">{vocab.instruments.filter((_, k) => evid.plat[i] & (1 << k)).map((p) => INSTRUMENTS[p]).join(', ')}</td>
                <td className="is-num may-wrap">{Number.isFinite(evid.fc[i]) ? fold(evid.fc[i]) : (BLANKS[vocab.coverage[evid.coverage[i]]] ?? '–')}</td>
                <td className="is-num drop-2">{evid.reps[i]}</td>
                <td className="is-num">{evid.ms2[i] ? <Icon name="check" size={15} className="yes" /> : <span className="muted">–</span>}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </section>
  );
}

function RetentionTimes({ feat }: { feat: number }) {
  const f = useDb().feat;
  const predicted = (code: number) => code >= 2;
  const items = [
    { label: 'Reference', rt: f.rt[feat] },
    { label: 'Bruker maXis II', rt: f.rtB[feat] },
    { label: 'Q Exactive HF', rt: f.rtQ[feat] },
    { label: 'Agilent 6546', rt: f.rtA[feat], predicted: predicted(f.rtAs[feat]) },
    { label: 'Exploris 240', rt: f.rtE[feat], predicted: predicted(f.rtEs[feat]) },
  ].filter((x) => Number.isFinite(x.rt));
  return (
    <section>
      <h3>
        RT per platform (min) <Help>Two LC batches were run on the Exploris 240. Use the reference RT to compare entries.</Help>
      </h3>
      <ul className="rt-list num">
        {items.map((x) => (
          <li key={x.label}>
            <span className="muted">{x.label}</span>
            <strong>
              {x.predicted && '≈ '}
              {x.rt.toFixed(2)}
            </strong>
            {x.predicted && <small className="muted">Predicted</small>}
          </li>
        ))}
      </ul>
    </section>
  );
}

/** Other ions of the compound, and other members of its homologue series. */
function Related({ feat }: { feat: number }) {
  const db = useDb();
  const { comp, compFeat, compStart } = db;
  const f = db.feat;
  const c = f.comp[feat];
  const ions = Array.from(compFeat.subarray(compStart[c], compStart[c + 1])).filter((i) => i !== feat);
  const series = useMemo(() => {
    if (comp.series[c] < 0) return [];
    // show every member with the same adduct, if it was found
    const member = (k: number) => {
      const found = compFeat.subarray(compStart[k], compStart[k + 1]);
      return found.find((i) => f.adduct[i] === f.adduct[feat] && f.pol[i] === f.pol[feat]) ?? found[0];
    };
    return comp.series
      .flatMap((s, k) => (s === comp.series[c] ? [k === c ? feat : member(k)] : []))
      .sort((a, b) => f.mz[a] - f.mz[b]);
  }, [comp, compFeat, compStart, f, c, feat]);
  const unit = unitLabel(db.strings[comp.step[c]]);
  // a new step in the history, so that Back returns to this entry
  const goTo = (i: number) => setParam('feature', f.id[i]);

  const table = (rows: number[], first: string, cell: (i: number) => React.ReactNode) => (
    <div className="table-wrap is-short">
      <table className="table is-compact is-clickable">
        <thead>
          <tr>
            <th>{first}</th>
            <th className="is-num">m/z</th>
            <th className="is-num">RT</th>
          </tr>
        </thead>
        <tbody>
          {rows.map((i) => (
            <tr
              key={i}
              tabIndex={i === feat ? undefined : 0}
              className={cx(i === feat && 'is-selected')}
              onClick={() => !hasSelection() && goTo(i)}
              onKeyDown={(e) => {
                if (e.key !== 'Enter' && e.key !== ' ') return;
                e.preventDefault();
                goTo(i);
              }}
            >
              <td>{cell(i)}</td>
              <td className="is-num">{f.mz[i].toFixed(4)}</td>
              <td className="is-num">{fixed(f.rt[i], 2)}</td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );

  return (
    <>
      {ions.length > 0 && (
        <section>
          <h3>Other ions of this compound</h3>
          {table(ions, 'Adduct', (i) => `${db.vocab.adducts[f.adduct[i]]}${f.pol[i] !== f.pol[feat] ? (f.pol[i] ? ' · negative' : ' · positive') : ''}`)}
        </section>
      )}
      {series.length > 1 && (
        <section>
          <h3>Homologue series {unit && <span className="muted">+ <Formula>{unit}</Formula></span>}</h3>
          {table(series, 'Member', (i) => (
            <>
              <FeatureName feat={i} /> {formulaOf(db, i) && <span className="muted"><Formula>{formulaOf(db, i)}</Formula></span>}
            </>
          ))}
        </section>
      )}
    </>
  );
}

function Note({ feat }: { feat: number }) {
  const db = useDb();
  const { strings, vocab } = db;
  const f = db.feat;
  const note = strings[f.note[feat]];
  const source = vocab.sources[f.source[feat]];
  const canopus = strings[f.canopus[feat]];
  const paper = strings[f.paper[feat]];
  const from = sourceLabel(source);
  if (!note && !from && !canopus && !paper) return null;
  return (
    <details className="fold">
      <summary>
        Annotation note <Icon name="down" size={15} />
      </summary>
      <dl className="note">
        {from && <div><dt>Source</dt><dd title={source}>{from}</dd></div>}
        {canopus && <div><dt>Predicted class</dt><dd>{canopus}</dd></div>}
        {paper && <div><dt>{PAPER}</dt><dd>{paperNumber(paper)}</dd></div>}
        {note && <div><dt>Note</dt><dd>{note}</dd></div>}
      </dl>
    </details>
  );
}
