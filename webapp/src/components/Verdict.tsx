import type { ReactNode } from 'react';
import type { Verdict } from '../engine/types';
import { int } from '../lib/format';
import { VERDICT } from '../lib/labels';
import { Icon } from './Icon';
import { cx } from './ui';

/** Main result of a search: one word and one short sentence. */
export function VerdictPanel({ verdict, children }: { verdict: Verdict; children: ReactNode }) {
  const v = VERDICT[verdict];
  return (
    <div className={cx('verdict-panel', `tone-${v.tone}`)} role="status">
      <span className="verdict-icon">
        <Icon name={v.icon} size={22} />
      </span>
      <div>
        <p className="verdict-title">{v.label}</p>
        <p className="verdict-text">{children}</p>
      </div>
    </div>
  );
}

const ORDER: Verdict[] = ['remove', 'flag', 'review', 'keep'];

/** Result counts that also filter the table. */
export function ResultTabs({ count, value, onChange }: { count: Record<Verdict, number>; value: Verdict; onChange: (v: Verdict) => void }) {
  return (
    <div className="result-tabs" role="group" aria-label="Result">
      {ORDER.map((v) => (
        <button
          key={v}
          type="button"
          aria-pressed={v === value}
          className={cx('result-tab', `tone-${VERDICT[v].tone}`, v === value && 'is-on')}
          onClick={() => onChange(v)}
        >
          <span className="result-label">
            <Icon name={VERDICT[v].icon} size={16} />
            {VERDICT[v].label}
          </span>
          <span className="result-count num">{int(count[v])}</span>
        </button>
      ))}
    </div>
  );
}
