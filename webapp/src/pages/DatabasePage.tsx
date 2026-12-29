import { useDeferredValue, useEffect, useMemo, useRef, useState } from 'react';
import { PagedTable, type Column } from '../components/DataTable';
import { ContainerMarks, FeatureName, Formula, TypeBadge } from '../components/FeatureParts';
import { Icon } from '../components/Icon';
import { ScatterMap, type Box } from '../components/ScatterMap';
import { Button, Checkbox, cx, Empty, Help, IconButton, Menu, PageHeader, Select } from '../components/ui';
import { call } from '../engine/client';
import { useDb } from '../lib/db';
import { openFeature } from '../lib/features';
import { saveFile } from '../lib/files';
import { GRADE_D } from '../engine/types';
import { fixed, formulaOf, int, nameOf, plural } from '../lib/format';
import { CONTAINERS, ELUTION, GRADES, INSTRUMENTS, LEVELS, TYPES, TYPE_ORDER } from '../lib/labels';
import { filterFeatures, NO_FILTERS, parseQuery, searchOnly, sortFeatures, type Filters, type Sort, type SortKey } from '../lib/query';
import { setParam, useRoute } from '../lib/router';

const ORDER = [1, 2, 3, 0];
const COLORS = TYPES.map((t) => t.color);

export function DatabasePage() {
  const db = useDb();
  const { feat, vocab } = db;
  const route = useRoute();
  const [filters, setFilters] = useState<Filters>(() => ({ ...NO_FILTERS, q: route.params.get('q') ?? '' }));
  const [sort, setSort] = useState<Sort>({ key: 'best', desc: false });
  const [more, setMore] = useState(false);
  // on a phone it would fill the screen
  const [map, setMap] = useState(() => window.innerWidth > 560);
  const field = useRef<HTMLInputElement>(null);

  const set = (change: Partial<Filters>) => setFilters((o) => ({ ...o, ...change }));
  /** The address keeps the search text for Back, reload and links. */
  const search = (q: string) => {
    set({ q });
    setSort({ key: 'best', desc: false });
    setParam('q', q || null, true);
  };

  // a link such as #/database?q=erucamide sets the search text
  const linked = route.page === 'database' ? route.params.get('q') : null;
  useEffect(() => {
    if (linked !== null) setFilters((o) => (o.q === linked ? o : { ...o, q: linked }));
    // the menu leads back to this page without the search text
    else if (route.page === 'database') setParam('q', filters.q || null, true);
  }, [linked, route.page]);

  const slow = useDeferredValue(filters);
  const query = useMemo(() => parseQuery(slow.q, slow.ppm), [slow.q, slow.ppm]);
  const { rows, perType } = useMemo(() => filterFeatures(db, slow), [db, slow]);
  const sorted = useMemo(() => sortFeatures(db, rows, sort, query), [db, rows, sort, query]);
  // zooming the map must not remove its own points
  const mapped = useMemo(() => (slow.box ? filterFeatures(db, { ...slow, box: null }).rows : rows), [db, slow, rows]);
  const points = useMemo(
    () => ({
      x: Float64Array.from(mapped, (f) => feat.rt[f]),
      y: Float64Array.from(mapped, (f) => feat.mz[f]),
      group: Uint8Array.from(mapped, (f) => feat.action[f]),
    }),
    [mapped, feat],
  );
  const domain = useMemo<Box>(() => {
    let rt = 0;
    let mz = 0;
    for (let i = 0; i < feat.mz.length; i++) {
      if (feat.rt[i] > rt) rt = feat.rt[i];
      if (feat.mz[i] > mz) mz = feat.mz[i];
    }
    return { x: [0, Math.ceil(rt)], y: [0, Math.ceil(mz / 100) * 100] };
  }, [feat]);

  const total = perType.reduce((a, b) => a + b, 0);
  const extra = [filters.grade >= 0, filters.platform >= 0, filters.elution >= 0].filter(Boolean).length;
  const filtered = JSON.stringify(filters) !== JSON.stringify(searchOnly(filters));
  const reset = () => setFilters(searchOnly(filters));
  const withSpectra = useMemo(() => sorted.some((f) => feat.grade[f] !== GRADE_D), [sorted, feat]);

  /** Nothing is listed: is the entry only hidden, or not in the database? */
  const hidden = useMemo(() => {
    if (sorted.length) return null;
    const count = (o: Filters) => filterFeatures(db, o).rows.length;
    const ms1: Filters = { ...slow, ms1: true };
    if (count(ms1)) return { title: `${plural(count(ms1), 'MS1-only entry', 'MS1-only entries')} hidden`, show: ms1 };
    // without a search text, Reset shows them
    if (!slow.q.trim()) return null;
    const all: Filters = { ...searchOnly(slow), ms1: true };
    return count(all) ? { title: `${plural(count(all), 'entry', 'entries')} hidden by filters`, show: all } : null;
  }, [db, slow, sorted]);

  const open = (f: number) => openFeature(db, f, { feats: sorted, at: sorted.indexOf(f) });

  const save = async (format: 'csv' | 'msp' | 'mgf') =>
    saveFile(`LipidCAT_${db.version}_${sorted.length === db.counts.primary_ms2_features ? 'primary' : 'selection'}.${format}`, await call('export-features', { features: sorted, format }));

  const columns: Column<number>[] = [
    {
      key: 'name', label: 'Name', sortable: true,
      cell: (f) => (
        <span className="name-cell">
          <span className="name" title={nameOf(db, f)}><FeatureName feat={f} /></span>
          <span className="only-small muted">{vocab.adducts[feat.adduct[f]]}</span>
        </span>
      ),
    },
    { key: 'formula', label: 'Formula', sortable: true, drop: 1, cell: (f) => <Formula>{formulaOf(db, f)}</Formula> },
    { key: 'mz', label: 'm/z', num: true, sortable: true, cell: (f) => feat.mz[f].toFixed(4) },
    { key: 'adduct', label: 'Adduct', drop: 2, cell: (f) => vocab.adducts[feat.adduct[f]] },
    { key: 'rt', label: 'RT', num: true, sortable: true, cell: (f) => fixed(feat.rt[f], 2) },
    { key: 'type', label: 'Type', sortable: true, cell: (f) => <TypeBadge action={feat.action[f]} /> },
    { key: 'level', label: 'Level', sortable: true, drop: 2, cell: (f) => LEVELS[feat.level[f]].label.replace('Level ', '') },
    { key: 'grade', label: 'Grade', sortable: true, drop: 1, cell: (f) => GRADES[feat.grade[f]].label },
    { key: 'containers', label: 'Containers', sortable: true, drop: 2, cell: (f) => <ContainerMarks mask={feat.cont[f]} /> },
  ];

  const any = { value: -1 };
  return (
    <>
      <PageHeader icon="database" title="Database" />

      <div className="search-row">
        <label className="search">
          <Icon name="search" size={19} />
          <input
            ref={field}
            type="search"
            aria-label="Search the database"
            placeholder="Name, formula, m/z or ID"
            value={filters.q}
            spellCheck={false}
            autoComplete="off"
            onChange={(e) => search(e.target.value)}
          />
          {filters.q && <IconButton label="Clear search" icon="close" size={16} onClick={() => { search(''); field.current?.focus(); }} />}
        </label>
        {parseQuery(filters.q, 10).kind === 'mz' && (
          <Select label="m/z tolerance" value={filters.ppm} onChange={(ppm) => set({ ppm })} options={[5, 10, 20].map((v) => ({ value: v, label: `± ${v} ppm` }))} />
        )}
      </div>

      <div className="filter-row">
        <Select label="Container" active={filters.container !== -1} value={filters.container} onChange={(container) => set({ container })}
          options={[{ ...any, label: 'All containers' }, ...vocab.containers.map((c, i) => ({ value: i, label: CONTAINERS[c].label })), { value: -2, label: '2 or more containers' }]} />
        <Select label="Class" active={filters.cat >= 0} value={filters.cat} onChange={(cat) => set({ cat })}
          options={[{ ...any, label: 'All classes' }, ...vocab.categories.map((c, i) => ({ value: i, label: c.label }))]} />
        <Select label="Annotation level" active={filters.level >= 0} value={filters.level} onChange={(level) => set({ level })}
          options={[{ ...any, label: 'All levels' }, ...LEVELS.map((l, i) => ({ value: i, label: `${l.label} · ${l.help}` }))]} />
        <Select label="Polarity" active={filters.pol >= 0} value={filters.pol} onChange={(pol) => set({ pol })}
          options={[{ ...any, label: 'Both polarities' }, { value: 0, label: 'Positive' }, { value: 1, label: 'Negative' }]} />
        <Button variant="ghost" icon="sliders" aria-expanded={more} onClick={() => setMore(!more)}>
          {more ? 'Fewer filters' : `More filters${extra ? ` (${extra})` : ''}`}
        </Button>
        {filtered && <Button variant="ghost" icon="reset" onClick={reset}>Reset</Button>}
      </div>
      {more && (
        <div className="filter-row is-extra">
          <Select label="Grade" active={filters.grade >= 0} value={filters.grade} onChange={(grade) => set({ grade })}
            options={[{ ...any, label: 'All grades' }, ...GRADES.map((g, i) => ({ value: i, label: `Grade ${g.label} · ${g.help}` }))]} />
          <Select label="Platform" active={filters.platform >= 0} value={filters.platform} onChange={(platform) => set({ platform })}
            options={[{ ...any, label: 'All platforms' }, ...vocab.instruments.map((p, i) => ({ value: i, label: INSTRUMENTS[p] }))]} />
          <Select label="Elution" active={filters.elution >= 0} value={filters.elution} onChange={(elution) => set({ elution })}
            options={[{ ...any, label: 'All elution types' }, ...ELUTION.map((l, i) => ({ value: i, label: l }))]} />
        </div>
      )}

      <div className="panel map-panel">
        <div className="map-head">
          <div className="chips" role="group" aria-label="Type">
            <TypeChip label="All" count={total} on={filters.type < 0} onClick={() => set({ type: -1 })} />
            {TYPE_ORDER.map((t) => (
              <TypeChip key={t} label={TYPES[t].label} color={TYPES[t].color} count={perType[t]} on={filters.type === t} help={TYPES[t].help} onClick={() => set({ type: filters.type === t ? -1 : t })} />
            ))}
          </div>
          <Button variant="ghost" className="map-toggle" aria-expanded={map} onClick={() => setMap(!map)}>{map ? 'Hide map' : 'Show map'}</Button>
        </div>
        {map && (
          <ScatterMap
            {...points}
            colors={COLORS}
            order={ORDER}
            domain={domain}
            zoom={filters.box}
            onZoom={(box) => set({ box })}
            onPick={(i) => open(mapped[i])}
            describe={(i) => (
              <>
                <strong>{nameOf(db, mapped[i]) || 'Unknown'}</strong>
                <span className="num">m/z {feat.mz[mapped[i]].toFixed(4)}</span>
                <span className="num">{fixed(feat.rt[mapped[i]], 2)} min</span>
              </>
            )}
            label={`Map of ${mapped.length} entries by RT and m/z. The table below lists the same entries.`}
          />
        )}
      </div>

      <div className="list-head">
        <p className="list-count" role="status">
          <strong className="num">{int(sorted.length)}</strong> {sorted.length === 1 ? 'entry' : 'entries'}
        </p>
        <div className="with-help">
          <Checkbox checked={filters.ms1 || filters.grade === GRADE_D} disabled={filters.grade === GRADE_D} onChange={(ms1) => set({ ms1 })}>Include MS1-only</Checkbox>
          <Help>{int(db.counts.ms1_candidate_pool)} more entries without a usable MS/MS spectrum. Less certain.</Help>
        </div>
        {filters.box && !map && <Button variant="ghost" icon="reset" onClick={() => set({ box: null })}>Reset zoom</Button>}
        <span className="spacer" />
        {sorted.length > 0 && (
          <Menu
            label="Export"
            icon="download"
            items={[
              { label: 'Table', hint: 'CSV', onSelect: () => save('csv') },
              ...(withSpectra
                ? [
                    { label: 'Spectra', hint: 'MSP', onSelect: () => save('msp') },
                    { label: 'Spectra', hint: 'MGF', onSelect: () => save('mgf') },
                  ]
                : []),
            ]}
          />
        )}
      </div>

      {sorted.length ? (
        <PagedTable
          label="Database entries"
          className="entries"
          columns={columns}
          rows={sorted}
          rowKey={(f) => f}
          onRow={open}
          sort={sort}
          onSort={(key) => setSort((s) => (s.key !== key ? { key: key as SortKey, desc: false } : s.desc ? { key: 'best', desc: false } : { ...s, desc: true }))}
        />
      ) : (
        <Empty
          icon="search"
          title={hidden?.title ?? 'No entry found'}
          action={hidden ? <Button onClick={() => setFilters(hidden.show)}>Show</Button> : filtered && <Button icon="reset" onClick={reset}>Reset</Button>}
        />
      )}
    </>
  );
}

function TypeChip({ label, count, color, on, onClick, help }: { label: string; count: number; color?: string; on: boolean; onClick: () => void; help?: string }) {
  return (
    <button type="button" aria-pressed={on} title={help} className={cx('chip', on && 'is-on')} onClick={onClick}>
      {color && <i className="dot" style={{ background: `var(${color})` }} />}
      {label}
      <span className="num">{int(count)}</span>
    </button>
  );
}
