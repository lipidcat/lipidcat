/// <reference lib="webworker" />
import { decodeBundle } from './bundle';
import { featuresCsv, featuresSpectra } from './export';
import { Library } from './library';
import type { Request, RequestBody, Response as Reply } from './protocol';
import { findAnchors } from './rt';
import { exportTable, readColumns, screen, spectraByRow } from './screen';
import { searchOne } from './search';
import { readSpectra } from './spectra-io';
import { parseTable, splitFields, withBom, type ParsedTable } from './table';
import { readText } from './text';
import type { QuerySpectrum, QueryResult, ScreenResult } from './types';

declare const self: DedicatedWorkerGlobalScope;

let lib: Library | null = null;

interface OpenTable {
  parsed: ParsedTable;
  /** MS/MS spectra by row ID */
  msms: Map<string, QuerySpectrum[]> | undefined;
  result: ScreenResult | null;
}
const tables = new Map<number, OpenTable>();
let nextTable = 1;

const cancelled = new Set<number>();
class Cancelled extends Error {}

const send = (m: Reply, transfer: Transferable[] = []) => self.postMessage(m, transfer);

function library(): Library {
  if (!lib) throw new Error('The database is no longer in memory. Reload the page.');
  return lib;
}

function table(id: number): OpenTable {
  const t = tables.get(id);
  if (!t) throw new Error('This file is no longer open. Please add it again.');
  return t;
}

/** Report progress and let queued messages (cancel) run, about every 40 ms. */
function stepper(id: number) {
  let last = performance.now();
  return async (done: number, total: number) => {
    const now = performance.now();
    if (now - last < 40) return;
    send({ id, kind: 'progress', done, total });
    await new Promise((r) => setTimeout(r));
    last = performance.now();
    if (cancelled.has(id)) throw new Cancelled();
  };
}

/** Download with real byte progress, then unpack and index. */
async function load(id: number, url: string, gzSize: number, rawSize: number) {
  const res = await fetch(url);
  if (!res.ok || !res.body) throw new Error(`Download failed (${res.status || 'network'})`);
  const reader = res.body.getReader();
  const chunks: Uint8Array<ArrayBuffer>[] = [];
  let done = 0;
  let packed = true;
  for (;;) {
    const { value, done: end } = await reader.read();
    if (end) break;
    // Some hosts unpack .gz files on the way. The first two bytes tell.
    if (!chunks.length) packed = value[0] === 0x1f && value[1] === 0x8b;
    chunks.push(value as Uint8Array<ArrayBuffer>);
    done += value.length;
    const total = packed ? gzSize : rawSize;
    send({ id, kind: 'progress', done: Math.min(done, total), total });
  }
  send({ id, kind: 'progress', done: 1, total: 1, note: 'index' });
  const blob = new Blob(chunks);
  const head = new Uint8Array(await blob.slice(0, 2).arrayBuffer());
  const text = head[0] === 0x1f && head[1] === 0x8b
    ? await new Response(blob.stream().pipeThrough(new DecompressionStream('gzip'))).text()
    : await blob.text();
  const db = decodeBundle(JSON.parse(text));
  lib = new Library(db);
  return db;
}

async function handle(id: number, m: RequestBody): Promise<unknown> {
  switch (m.type) {
    case 'load':
      return load(id, m.url, m.gzSize, m.rawSize);

    case 'read-spectra':
      return readSpectra(await readText(m.source));

    case 'search': {
      const l = library();
      const step = stepper(id);
      const out: QueryResult[] = [];
      for (let i = 0; i < m.queries.length; i++) {
        await step(i, m.queries.length);
        out.push(searchOne(l, m.queries[i], m.options));
      }
      return out;
    }

    case 'open-table': {
      const parsed = parseTable(typeof m.source === 'string' ? m.source : await readText(m.source));
      // Without a header, the first value shows what a column holds.
      const first = parsed.header ? [] : splitFields(parsed.records[0], parsed.delimiter);
      const tableId = nextTable++;
      tables.clear(); // one table at a time keeps memory low
      tables.set(tableId, { parsed, msms: undefined, result: null });
      return {
        id: tableId,
        fileName: m.name,
        format: parsed.format,
        delimiter: parsed.delimiter,
        rows: parsed.records.length,
        columns: parsed.columns.map((c, i) => (first[i] ? `${c}: ${first[i].slice(0, 24)}` : c)),
        guess: parsed.guess,
        rtUnit: parsed.rtUnit,
        units: parsed.units,
        pol: parsed.pol,
        mixed: parsed.mixed,
      };
    }

    case 'link-msms': {
      const t = table(m.table);
      const byRow = m.source === 'same' ? t.msms : m.source ? spectraByRow(readSpectra(await readText(m.source)).spectra) : undefined;
      const { ms2 } = byRow ? readColumns(t.parsed, { columns: { ...m.columns, ms2: -1 }, rtUnit: 'min' }, byRow) : { ms2: [] };
      const linked = ms2.filter((x) => x.length > 0).length;
      // a new file that fits no row is not kept
      t.msms = linked || m.source === 'same' ? byRow : undefined;
      return { linked };
    }

    case 'anchors': {
      const c = readColumns(table(m.table).parsed, { columns: m.columns, rtUnit: m.rtUnit });
      return findAnchors(library().db, m.pol, c.mz, c.rt, m.ppm);
    }

    case 'screen': {
      const t = table(m.table);
      // spectra come from a column of the table or from a file, not from both
      const cols = readColumns(t.parsed, m.options, m.options.columns.ms2 < 0 ? t.msms : undefined);
      t.result = await screen(library(), cols, m.options, stepper(id));
      return t.result;
    }

    case 'export-features': {
      const { db } = library();
      const parts = m.format === 'csv' ? [featuresCsv(db, m.features)] : featuresSpectra(db, m.features, m.format);
      return new Blob(parts, { type: m.format === 'csv' ? 'text/csv;charset=utf-8' : 'text/plain;charset=utf-8' });
    }

    case 'export-table': {
      const t = table(m.table);
      if (!t.result) throw new Error('Run the screening first.');
      return new Blob([withBom(exportTable(library(), t.parsed, t.result, m.keepOnly))], { type: 'text/csv;charset=utf-8' });
    }
  }
}

self.onmessage = async (e: MessageEvent<Request>) => {
  const m = e.data;
  if (m.type === 'cancel') {
    cancelled.add(m.id);
    return;
  }
  try {
    const value = await handle(m.id, m);
    send({ id: m.id, kind: 'done', value });
  } catch (err) {
    send({
      id: m.id,
      kind: 'error',
      cancelled: err instanceof Cancelled,
      message: err instanceof Error ? err.message : String(err),
    });
  } finally {
    cancelled.delete(m.id);
  }
};
