import type { Db } from '../engine/types';

/** 2D structure. Drawn from stored paths, so it follows the text colour. */
export function Structure({ db, index, title }: { db: Db; index: number; title: string }) {
  const { size, lines, shapes } = db.structures;
  return (
    <svg className="structure" viewBox={`0 0 ${size[0]} ${size[1]}`} role="img" aria-label={`Structure of ${title}`}>
      <path d={lines[index]} fill="none" stroke="currentColor" strokeWidth="1.4" strokeLinecap="round" strokeLinejoin="round" />
      <path d={shapes[index]} fill="currentColor" />
    </svg>
  );
}
