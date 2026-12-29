import { useDb } from '../lib/db';
import { formulaParts, nameOf } from '../lib/format';
import { CONTAINERS, TYPES } from '../lib/labels';
import { Badge, cx, Tip } from './ui';

export function Formula({ children }: { children: string }) {
  if (!children) return <span className="muted">–</span>;
  return (
    <span className="formula">
      {formulaParts(children).map((p, i) => (/^\d/.test(p) ? <sub key={i}>{p}</sub> : p))}
    </span>
  );
}

/** A compound name, or "Unknown" in grey */
export const Name = ({ children }: { children: string }) => (children ? <>{children}</> : <span className="muted">Unknown</span>);

export const FeatureName = ({ feat }: { feat: number }) => <Name>{nameOf(useDb(), feat)}</Name>;

/** On small screens, tables show the dot only. */
export function TypeBadge({ action }: { action: number }) {
  const t = TYPES[action];
  return (
    <Badge className="type-badge">
      <i className="dot" style={{ background: `var(${t.color})` }} />
      <span>{t.label}</span>
    </Badge>
  );
}

/** Four letters; filled = found in this container */
export function ContainerMarks({ mask }: { mask: number }) {
  const { vocab } = useDb();
  const found = vocab.containers.filter((_, k) => mask & (1 << k)).map((c) => CONTAINERS[c].label);
  return (
    <Tip text={found.join(', ')}>
      <span className="marks" role="img" aria-label={found.join(', ')}>
        {vocab.containers.map((c, k) => (
          <i key={c} className={cx(!!(mask & (1 << k)) && 'is-on')}>
            {CONTAINERS[c].letter}
          </i>
        ))}
      </span>
    </Tip>
  );
}
