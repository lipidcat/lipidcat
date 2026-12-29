import { useMemo, useRef, useState, type KeyboardEvent, type ReactNode } from 'react';
import { int } from '../lib/format';
import { Icon } from './Icon';
import { cx, StepButton } from './ui';

export interface Column<R> {
  key: string;
  label: ReactNode;
  cell: (row: R) => ReactNode;
  /** right-aligned numbers */
  num?: boolean;
  /** the page sorts this column itself */
  sortable?: boolean;
  /** what `useSort` sorts this column by */
  value?: (row: R) => number | string;
  /** hidden on small screens: 1 = first to go */
  drop?: 1 | 2;
  width?: number | string;
}

interface Props<R> {
  columns: Column<R>[];
  rows: R[];
  rowKey: (row: R) => string | number;
  onRow?: (row: R) => void;
  selected?: (row: R) => boolean;
  sort?: { key: string; desc: boolean };
  onSort?: (key: string) => void;
  label: string;
  className?: string;
}

/** The user marks text to copy it. One or two letters are only a click that slipped. */
export const hasSelection = () => (window.getSelection()?.toString().length ?? 0) > 2;

export function DataTable<R>({ columns, rows, rowKey, onRow, selected, sort, onSort, label, className }: Props<R>) {
  const open = (row: R) => (e: KeyboardEvent) => {
    if ((e.key === 'Enter' || e.key === ' ') && e.target === e.currentTarget) {
      e.preventDefault();
      onRow?.(row);
    }
  };
  return (
    <div className={cx('table-wrap', className)} tabIndex={-1}>
      <table className={cx('table', onRow && 'is-clickable')} aria-label={label}>
        <thead>
          <tr>
            {columns.map((c) => {
              const on = sort?.key === c.key;
              return (
                <th
                  key={c.key}
                  className={cx(c.num && 'is-num', c.drop && `drop-${c.drop}`)}
                  style={{ width: c.width }}
                  aria-sort={on ? (sort.desc ? 'descending' : 'ascending') : undefined}
                >
                  {(c.sortable || c.value) && onSort ? (
                    <button type="button" className={cx('th-sort', on && 'is-on')} onClick={() => onSort(c.key)}>
                      {c.label}
                      <Icon name={on ? (sort.desc ? 'down' : 'up') : 'sort'} size={13} />
                    </button>
                  ) : (
                    c.label
                  )}
                </th>
              );
            })}
          </tr>
        </thead>
        <tbody>
          {rows.map((r) => (
            <tr
              key={rowKey(r)}
              className={cx(selected?.(r) && 'is-selected')}
              tabIndex={onRow ? 0 : undefined}
              aria-selected={selected ? selected(r) : undefined}
              onClick={onRow ? () => !hasSelection() && onRow(r) : undefined}
              onKeyDown={onRow ? open(r) : undefined}
            >
              {columns.map((c) => (
                <td key={c.key} className={cx(c.num && 'is-num', c.drop && `drop-${c.drop}`)}>
                  {c.cell(r)}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

const collator = new Intl.Collator('en', { numeric: true, sensitivity: 'base' });
const isEmpty = (v: number | string) => v === '' || Number.isNaN(v);

/** Click on a column: ascending, descending, then the original order again. Empty values stay last. */
export function useSort<R>(rows: R[], columns: Column<R>[]) {
  const [sort, setSort] = useState<{ key: string; desc: boolean }>();
  const sorted = useMemo(() => {
    const get = columns.find((c) => c.key === sort?.key)?.value;
    if (!get) return rows;
    const dir = sort!.desc ? -1 : 1;
    return rows
      .map((row) => ({ row, v: get(row) }))
      .sort((a, b) => {
        if (isEmpty(a.v) || isEmpty(b.v)) return Number(isEmpty(a.v)) - Number(isEmpty(b.v));
        return dir * (typeof a.v === 'number' ? a.v - (b.v as number) : collator.compare(a.v, String(b.v)));
      })
      .map((x) => x.row);
    // the columns are built anew each time, but always from the same data as the rows
  }, [rows, sort]); // eslint-disable-line react-hooks/exhaustive-deps
  const onSort = (key: string) => setSort((s) => (s?.key !== key ? { key, desc: false } : s.desc ? undefined : { key, desc: true }));
  return { sorted, sort, onSort };
}

/** DataTable that shows 50 rows at a time. New `rows` start at the first page. */
export function PagedTable<R>({ rows, size = 50, ...rest }: Omit<Props<R>, 'rows'> & { rows: ArrayLike<R>; size?: number }) {
  const [at, setAt] = useState({ rows, page: 0 });
  const page = at.rows === rows ? at.page : 0;
  const top = useRef<HTMLDivElement>(null);
  const shown = useMemo(() => Array.prototype.slice.call(rows, page * size, (page + 1) * size) as R[], [rows, page, size]);
  return (
    <div className="paged" ref={top}>
      <DataTable rows={shown} {...rest} />
      <Pager
        page={page}
        size={size}
        total={rows.length}
        onPage={(p) => {
          setAt({ rows, page: p });
          top.current?.scrollIntoView({ block: 'start' });
        }}
      />
    </div>
  );
}

function Pager({ page, size, total, onPage }: { page: number; size: number; total: number; onPage: (p: number) => void }) {
  if (total <= size) return null;
  const last = Math.ceil(total / size) - 1;
  return (
    <nav className="pager" aria-label="Pages">
      <span className="num muted">
        {int(page * size + 1)}–{int(Math.min(total, (page + 1) * size))} of {int(total)}
      </span>
      <StepButton label="Previous page" icon="left" end={page === 0} onClick={() => onPage(page - 1)} />
      <StepButton label="Next page" icon="right" end={page >= last} onClick={() => onPage(page + 1)} />
    </nav>
  );
}
