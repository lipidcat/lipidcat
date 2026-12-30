import { useEffect, useMemo, useReducer, useRef, useState } from 'react';
import { explanationOf } from '../engine/bundle';
import { writeSpectrum } from '../engine/spectra-io';
import type { Pol, SpectrumExplanation } from '../engine/types';
import { useDb } from '../lib/db';
import {
  featureIndex, getPlaylist, peaksFor, peakText, precursorOf, refKey, spectraOf, spectrumLabels,
  stepTo, type SpectrumRef,
} from '../lib/features';
import { copyText, saveFile, useFlash } from '../lib/files';
import { fold, formulaOf, nameOf } from '../lib/format';
import {
  BLANKS, CONTAINERS, ELUTION, GRADES, INSTRUMENTS, LEVELS, PAPER, paperNumber, sourceLabel, unitLabel,
} from '../lib/labels';
import { closeParam, href, setParam, useRoute } from '../lib/router';
import { hasSelection } from './DataTable';
import { FeatureName, Formula, TypeBadge } from './FeatureParts';
import { Icon } from './Icon';
import { annotationColor, fragmentColor, ionChargeSign, SpectrumPlot } from './SpectrumPlot';
import { Structure, type StructureHighlight } from './Structure';
import { Badge, CopyButton, cx, Empty, Help, IconButton, Menu, Select, Tip } from './ui';

const close = () => closeParam('feature');

type PeakCategory = 'structure' | 'product' | 'formula' | 'isotope';

/** Details of one entry. Open whenever the address contains ?feature=ID */
export function FeatureDrawer() {
  const db = useDb();
  const { params } = useRoute();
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
            {feat >= 0 ? <Detail key={feat} feat={feat} /> : <Empty icon="search" title={`${id} is not in this version.`} />}
          </div>
        </div>
      )}
    </dialog>
  );
}

function Detail({ feat }: { feat: number }) {
  const db = useDb();
  const { comp, strings, vocab, structures } = db;
  const f = db.feat;
  const c = f.comp[feat];
  const full = strings[comp.name[c]];
  const short = nameOf(db, feat);
  const structure = comp.structure[c];
  const level = LEVELS[f.level[feat]];
  const grade = GRADES[f.grade[feat]];
  const pol = f.pol[feat];
  const adduct = vocab.adducts[f.adduct[feat]];
  const spectra = useMemo(() => spectraOf(db, feat), [db, feat]);
  const [shown, setShown] = useState(0);
  const [explain, setExplain] = useState(false);
  const [hoveredPeak, setHoveredPeak] = useState<number | null>(null);
  const [focusedPeak, setFocusedPeak] = useState<number | null>(null);
  const [lockedCategory, setLockedCategory] = useState<PeakCategory | null>(null);
  const [hoveredCategory, setHoveredCategory] = useState<PeakCategory | null>(null);
  const [linked, flash] = useFlash();

  const activeSpec = spectra.length ? spectra[Math.min(shown, spectra.length - 1)] : null;
  const explanation = useMemo(
    () => (activeSpec ? explanationOf(db, activeSpec.kind, activeSpec.index) : null),
    [db, activeSpec],
  );
  const activeExplanation = explain ? explanation : null;
  const activePeak = hoveredPeak ?? focusedPeak;
  const activeAnn = activeExplanation && activePeak !== null ? (activeExplanation.byPeak.get(activePeak) ?? null) : null;
  const isRearrangedActive = Boolean(activeAnn && activeAnn.kind === 'product');
  const isAdductProduct = Boolean(
    isRearrangedActive && (activeAnn?.mech === 'h2o_adduct' || activeAnn?.mech === 'n2_adduct'),
  );
  const categoryFilter: PeakCategory | null = explain ? (hoveredCategory ?? lockedCategory) : null;

  const highlights = useMemo<StructureHighlight[] | undefined>(() => {
    if (!activeExplanation || structure < 0 || activeExplanation.tier !== 1) return undefined;
    if (activePeak !== null) {
      if (!activeAnn || activeAnn.kind !== 'structure' || activeAnn.atoms.length === 0) return undefined;
      return [{ atoms: activeAnn.atoms, color: fragmentColor(activeAnn.color) ?? 'var(--accent)', opacity: 0.38 }];
    }
    const out: StructureHighlight[] = [];
    for (const item of activeExplanation.items) {
      if (item.kind !== 'structure' || item.mech === 'precursor' || item.color < 0 || item.atoms.length === 0) continue;
      if (activeExplanation.totalAtoms > 0 && item.atoms.length >= activeExplanation.totalAtoms) continue;
      const color = fragmentColor(item.color);
      if (color) out.push({ atoms: item.atoms, color, opacity: 0.2 });
    }
    return out.length ? out : undefined;
  }, [activeExplanation, structure, activePeak, activeAnn]);

  const toggleCategory = (cat: PeakCategory) => {
    if (lockedCategory === cat) {
      setLockedCategory(null);
      setHoveredCategory(null);
    } else {
      setLockedCategory(cat);
    }
  };

  const exportSpectra = (format: 'msp' | 'mgf') =>
    saveFile(`${f.id[feat]}.${format}`, spectra.map((s) => writeSpectrum(db, s.index, format)).join('\n'));

  return (
    <>
      <div className="detail-head">
        <div className="detail-head-row">
          <div className="detail-titles">
            <h2>{short || <span className="muted">Unknown</span>}</h2>
            {full && full !== short && <p className="muted detail-full">{full}</p>}
          </div>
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
        <div className="badges">
          <TypeBadge action={f.action[feat]} />
          <Tip focusable text={level.help}><Badge>{level.label}</Badge></Tip>
          <Tip focusable text={grade.help}><Badge>Grade {grade.label}</Badge></Tip>
          {comp.family[c] === 1 && <Tip focusable text="One name for many related entries. The exact structure is open."><Badge>Family name</Badge></Tip>}
        </div>
      </div>

      <div className={cx('facts-grid', structure < 0 && 'no-structure')}>
        {structure >= 0 && (
          <div className={cx('structure-box', isRearrangedActive && 'is-rearranged')}>
            <Structure db={db} index={structure} title={short} highlights={highlights} />
            {isRearrangedActive && (
              <span className="structure-context-note" role="status">
                <i className="structure-context-dot" aria-hidden="true" />
                <span>
                  {isAdductProduct
                    ? 'Gas-phase adduct · shown on peak'
                    : 'Rearranged product · parent bonds cleaved'}
                </span>
              </span>
            )}
          </div>
        )}
        <dl className="facts">
          <div><dt>m/z</dt><dd className="num strong">{f.mz[feat].toFixed(4)}</dd></div>
          <div><dt>Adduct</dt><dd>{adduct}</dd></div>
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

      <Spectra
        spectra={spectra}
        shown={shown}
        onSelectSpectrum={(i) => {
          setShown(i);
          setHoveredPeak(null);
          setFocusedPeak(null);
          setLockedCategory(null);
          setHoveredCategory(null);
        }}
        explanation={explanation}
        explain={explain}
        onToggleExplain={() => {
          setExplain((v) => !v);
          setHoveredPeak(null);
          setFocusedPeak(null);
          setLockedCategory(null);
          setHoveredCategory(null);
        }}
        structure={structure}
        structureTitle={short}
        polarity={pol}
        adduct={adduct}
        focusedPeak={focusedPeak}
        categoryFilter={categoryFilter}
        lockedCategory={lockedCategory}
        onHoverCategory={setHoveredCategory}
        onToggleCategory={toggleCategory}
        onHoverPeak={setHoveredPeak}
        onSelectPeak={setFocusedPeak}
      />
      <Containers feat={feat} />
      <Related feat={feat} />
      <Note feat={feat} />
    </>
  );
}

function Spectra({
  spectra,
  shown,
  onSelectSpectrum,
  explanation,
  explain,
  onToggleExplain,
  structure,
  structureTitle,
  polarity,
  adduct,
  focusedPeak,
  categoryFilter,
  lockedCategory,
  onHoverCategory,
  onToggleCategory,
  onHoverPeak,
  onSelectPeak,
}: {
  spectra: SpectrumRef[];
  shown: number;
  onSelectSpectrum: (i: number) => void;
  explanation: SpectrumExplanation | null;
  explain: boolean;
  onToggleExplain: () => void;
  structure: number;
  structureTitle: string;
  polarity: Pol;
  adduct: string;
  focusedPeak: number | null;
  categoryFilter: PeakCategory | null;
  lockedCategory: PeakCategory | null;
  onHoverCategory: (cat: PeakCategory | null) => void;
  onToggleCategory: (cat: PeakCategory) => void;
  onHoverPeak: (peakIdx: number | null) => void;
  onSelectPeak: (peakIdx: number | null) => void;
}) {
  const db = useDb();
  const labels = useMemo(() => spectrumLabels(db, spectra), [db, spectra]);
  const label = (s: SpectrumRef) => labels.get(refKey(s))!;
  const a = spectra.length ? spectra[Math.min(shown, spectra.length - 1)] : null;
  const pa = useMemo(() => (a ? peaksFor(db, a) : null), [db, a]);
  const activeExplanation = explain ? explanation : null;

  const categoryCounts = useMemo(() => {
    let directCount = 0;
    let productCount = 0;
    let formulaCount = 0;
    let isotopeCount = 0;
    let hasIsotope = false;
    let hasArtifact = false;
    if (activeExplanation) {
      for (const item of activeExplanation.items) {
        if (item.kind === 'structure') directCount++;
        else if (item.kind === 'product') productCount++;
        else if (item.kind === 'formula') formulaCount++;
        else if (item.kind === 'isotope') {
          isotopeCount++;
          hasIsotope = true;
        } else if (item.kind === 'artifact') {
          isotopeCount++;
          hasArtifact = true;
        }
      }
    }
    return { directCount, productCount, formulaCount, isotopeCount, hasIsotope, hasArtifact };
  }, [activeExplanation]);

  if (!a || !pa) {
    return (
      <section>
        <h3>MS/MS</h3>
        <Empty icon="spectrum" title="No usable MS/MS spectrum" />
      </section>
    );
  }

  const focusedAnn = activeExplanation && focusedPeak !== null ? (activeExplanation.byPeak.get(focusedPeak) ?? null) : null;
  const allMotifs = Boolean(
    activeExplanation &&
      activeExplanation.orbitsCovered > 0 &&
      activeExplanation.totalOrbits > 0 &&
      activeExplanation.orbitsCovered === activeExplanation.totalOrbits &&
      activeExplanation.atomsCovered < activeExplanation.totalAtoms,
  );
  const hasAtomCoverage = Boolean(
    activeExplanation &&
      activeExplanation.tier === 1 &&
      activeExplanation.totalAtoms > 0 &&
      activeExplanation.directCount > 0 &&
      activeExplanation.atomsCovered > 0,
  );
  const showInlineAtoms = Boolean(
    hasAtomCoverage &&
      activeExplanation &&
      (activeExplanation.directCount >= 2 || activeExplanation.productCount === 0),
  );

  const directTip =
    !showInlineAtoms && hasAtomCoverage && activeExplanation
      ? allMotifs
        ? `Direct cleavage from parent structure · ${activeExplanation.atomsCovered}/${activeExplanation.totalAtoms} atoms — All unique structural motifs covered (symmetric molecule)`
        : `Direct cleavage from parent structure · ${activeExplanation.atomsCovered}/${activeExplanation.totalAtoms} atoms covered`
      : 'Direct cleavage from parent structure — click to spotlight';

  const isotopeTip =
    categoryCounts.hasIsotope && categoryCounts.hasArtifact
      ? 'Isotope satellites and instrument background peaks — click to spotlight'
      : categoryCounts.hasArtifact
        ? 'Instrument background peaks — click to spotlight'
        : 'Isotope satellite peaks (M+1 / M+2) — click to spotlight';

  const legendItems: {
    key: PeakCategory;
    label: string;
    count: number;
    tone: 'direct' | 'product' | 'formula' | 'isotope';
    tip: string;
  }[] = [];
  if (categoryCounts.directCount > 0) {
    legendItems.push({ key: 'structure', label: 'Direct', count: categoryCounts.directCount, tone: 'direct', tip: directTip });
  }
  if (categoryCounts.productCount > 0) {
    legendItems.push({
      key: 'product',
      label: 'Product',
      count: categoryCounts.productCount,
      tone: 'product',
      tip: 'Rearranged or adduct product ions (2D structure shown on peak) — click to spotlight',
    });
  }
  if (categoryCounts.formulaCount > 0) {
    legendItems.push({
      key: 'formula',
      label: 'Formula',
      count: categoryCounts.formulaCount,
      tone: 'formula',
      tip: 'Subformula-matched fragment ions — click to spotlight',
    });
  }
  if (categoryCounts.isotopeCount > 0) {
    legendItems.push({
      key: 'isotope',
      label: 'Isotope',
      count: categoryCounts.isotopeCount,
      tone: 'isotope',
      tip: isotopeTip,
    });
  }

  return (
    <section>
      <div className="msms-head">
        <h3>MS/MS</h3>
        {explanation && (
          <button
            type="button"
            className={cx('explain-toggle', explain && 'is-on')}
            aria-pressed={explain}
            onClick={onToggleExplain}
          >
            <span className="explain-dot" aria-hidden="true" />
            Explain fragments
          </button>
        )}
      </div>
      <div className="plot-controls">
        <Select
          label="Spectrum"
          value={shown}
          onChange={onSelectSpectrum}
          options={spectra.map((s, i) => ({ value: i, label: label(s) }))}
        />
        <CopyButton label="Copy peaks" text={() => peakText(pa)} />
      </div>
      {activeExplanation && (
        <div className="frag-summary" aria-live="polite">
          <span className="frag-kpis num">
            <span><strong>{activeExplanation.explainedPeaks}/{activeExplanation.totalPeaks}</strong> peaks</span>
            <span className="frag-sep" aria-hidden="true">·</span>
            <span><strong>{activeExplanation.explainedIntensityPct.toFixed(1)}%</strong> intensity</span>
            {showInlineAtoms && (
              <>
                <span className="frag-sep" aria-hidden="true">·</span>
                {allMotifs ? (
                  <Tip focusable text="All unique structural motifs covered (symmetric molecule)">
                    <span className="frag-atoms-tip">
                      <strong>{activeExplanation.atomsCovered}/{activeExplanation.totalAtoms}</strong> atoms
                    </span>
                  </Tip>
                ) : (
                  <span>
                    <strong>{activeExplanation.atomsCovered}/{activeExplanation.totalAtoms}</strong> atoms
                  </span>
                )}
              </>
            )}
            {activeExplanation.precursorOnly && (
              <Tip focusable text="Intact precursor only; no diagnostic cleavage ions observed at this collision energy.">
                <span className="explain-qc-pill">Precursor-only</span>
              </Tip>
            )}
            {activeExplanation.lowPurityOrChimeric && (
              <Tip focusable text="Precursor purity < 85% or co-isolated chimeric ions present in the isolation window.">
                <span className="explain-qc-pill is-warn">Mixed isolation</span>
              </Tip>
            )}
          </span>
          {legendItems.length > 0 && (
            <div className="frag-legend" role="group" aria-label="Highlight fragment categories">
              {legendItems.map((item) => {
                const isLocked = lockedCategory === item.key;
                const isActive = categoryFilter === item.key;
                const isDimmed = categoryFilter !== null && !isActive;
                return (
                  <Tip key={item.key} text={item.tip}>
                    <button
                      type="button"
                      className={cx(
                        'frag-legend-chip',
                        `is-${item.tone}`,
                        isActive && 'is-active',
                        isDimmed && 'is-dimmed',
                      )}
                      aria-pressed={isLocked}
                      onPointerEnter={(e) => {
                        if (e.pointerType === 'mouse') onHoverCategory(item.key);
                      }}
                      onPointerLeave={(e) => {
                        if (e.pointerType === 'mouse') onHoverCategory(null);
                      }}
                      onClick={() => onToggleCategory(item.key)}
                    >
                      <i
                        className={
                          item.tone === 'isotope'
                            ? 'frag-legend-dash'
                            : cx('frag-legend-dot', `is-${item.tone}`)
                        }
                        aria-hidden="true"
                      />
                      <span>{item.label}</span>
                      <b>{item.count}</b>
                    </button>
                  </Tip>
                );
              })}
            </div>
          )}
          {focusedAnn && (
            <button type="button" className="frag-reset" onClick={() => onSelectPeak(null)}>
              <i
                className="frag-reset-dot"
                style={{ background: annotationColor(focusedAnn) }}
                aria-hidden="true"
              />
              <span>
                <Formula>{focusedAnn.formula}</Formula>
                <sup>{ionChargeSign(focusedAnn, polarity)}</sup>
              </span>
              <span className="frag-reset-action">Show all</span>
            </button>
          )}
        </div>
      )}
      <SpectrumPlot
        key={refKey(a)}
        top={{ peaks: pa, label: label(a) }}
        precursor={precursorOf(db, a)}
        explanation={activeExplanation}
        db={db}
        structure={structure}
        structureTitle={structureTitle}
        polarity={polarity}
        adduct={adduct}
        focusedPeak={focusedPeak}
        categoryFilter={categoryFilter}
        onHoverPeak={onHoverPeak}
        onSelectPeak={onSelectPeak}
      />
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
