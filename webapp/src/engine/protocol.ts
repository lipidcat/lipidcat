import type {
  AnchorPick,
  ColumnMap,
  Db,
  Pol,
  QueryResult,
  QuerySpectrum,
  RtUnit,
  ScreenOptions,
  ScreenResult,
  SearchOptions,
  TableInfo,
} from './types';
import type { ReadResult } from './spectra-io';

/** Messages from the page to the worker, with their results. */
export interface Calls {
  load: { in: { url: string; gzSize: number; rawSize: number }; out: Db };
  'read-spectra': { in: { source: File }; out: ReadResult };
  search: { in: { queries: QuerySpectrum[]; options: SearchOptions }; out: QueryResult[] };
  'open-table': { in: { name: string; source: string | File }; out: TableInfo };
  /** `source`: a new file, null = remove the file, 'same' = other columns, same file */
  'link-msms': { in: { table: number; source: File | 'same' | null; columns: ColumnMap }; out: { linked: number } };
  anchors: { in: { table: number; columns: ColumnMap; rtUnit: RtUnit; pol: Pol; ppm: number }; out: AnchorPick[] };
  screen: { in: { table: number; options: ScreenOptions }; out: ScreenResult };
  'export-features': { in: { features: Uint32Array; format: 'csv' | 'msp' | 'mgf' }; out: Blob };
  'export-table': { in: { table: number; keepOnly: boolean }; out: Blob };
}

export type CallName = keyof Calls;
export type RequestBody = { [K in CallName]: { type: K } & Calls[K]['in'] }[CallName];
export type Request = (RequestBody & { id: number }) | { type: 'cancel'; id: number };

export type Response =
  | { id: number; kind: 'progress'; done: number; total: number; note?: string }
  | { id: number; kind: 'done'; value: unknown }
  | { id: number; kind: 'error'; message: string; cancelled: boolean };
