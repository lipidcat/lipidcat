import type { CallName, Calls, Request, Response } from './protocol';

export interface Progress {
  done: number;
  total: number;
  note?: string;
}

export class CancelledError extends Error {}

interface Pending {
  resolve: (v: unknown) => void;
  reject: (e: Error) => void;
  onProgress?: (p: Progress) => void;
}

let worker: Worker | null = null;
let nextId = 1;
const pending = new Map<number, Pending>();

function getWorker(): Worker {
  if (worker) return worker;
  worker = new Worker(new URL('./worker.ts', import.meta.url), { type: 'module' });
  worker.onmessage = (e: MessageEvent<Response>) => {
    const m = e.data;
    const p = pending.get(m.id);
    if (!p) return;
    if (m.kind === 'progress') {
      p.onProgress?.(m);
      return;
    }
    pending.delete(m.id);
    if (m.kind === 'done') p.resolve(m.value);
    else p.reject(m.cancelled ? new CancelledError('Cancelled') : new Error(m.message));
  };
  worker.onerror = (e) => {
    // the worker itself failed (e.g. out of memory): fail everything that waits for it
    for (const p of pending.values()) p.reject(new Error(e.message || 'The calculation stopped unexpectedly.'));
    pending.clear();
    // the next call starts a new one
    worker?.terminate();
    worker = null;
  };
  return worker;
}

/** Run one job in the worker. */
export function call<K extends CallName>(
  type: K,
  input: Calls[K]['in'],
  opts: { onProgress?: (p: Progress) => void; signal?: AbortSignal } = {},
): Promise<Calls[K]['out']> {
  const id = nextId++;
  const w = getWorker();
  return new Promise((resolve, reject) => {
    pending.set(id, { resolve: resolve as (v: unknown) => void, reject, onProgress: opts.onProgress });
    opts.signal?.addEventListener('abort', () => w.postMessage({ type: 'cancel', id } satisfies Request), { once: true });
    w.postMessage({ type, id, ...input } as Request);
  });
}
