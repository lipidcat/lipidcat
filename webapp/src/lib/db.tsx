import { createContext, useCallback, useContext, useEffect, useMemo, useState, type ReactNode } from 'react';
import { call, type Progress } from '../engine/client';
import type { Db } from '../engine/types';

export interface Download {
  file: string;
  size: number;
  raw: number;
  sha256: string;
  /** spectra or table rows, null if not counted */
  records?: number | null;
}

export interface Manifest {
  version: string;
  bundle: Download;
  downloads: Record<string, Download>;
}

interface State {
  db: Db | null;
  manifest: Manifest | null;
  progress: Progress | null;
  error: string | null;
}

const EMPTY: State = { db: null, manifest: null, progress: null, error: null };
const Context = createContext<State & { retry: () => void }>({ ...EMPTY, retry: () => {} });

const url = (file: string) => new URL(file, document.baseURI).href;

async function load(set: (s: Partial<State>) => void) {
  const res = await fetch(url('data/manifest.json'), { cache: 'no-cache' });
  if (!res.ok) throw new Error(`Download failed (${res.status})`);
  const manifest = (await res.json()) as Manifest;
  const { file, size, raw, sha256 } = manifest.bundle;
  set({ manifest, progress: { done: 0, total: size } });
  const db = await call(
    'load',
    // the checksum in the address makes sure a rebuilt file is not taken from the cache
    { url: url(`data/${file}?v=${sha256.slice(0, 8)}`), gzSize: size, rawSize: raw },
    { onProgress: (progress) => set({ progress }) },
  );
  set({ db, progress: null });
}

let started = false;

export function DbProvider({ children }: { children: ReactNode }) {
  const [state, setState] = useState(EMPTY);

  const run = useCallback(() => {
    setState(EMPTY);
    load((s) => setState((old) => ({ ...old, ...s }))).catch((e: unknown) =>
      setState({ ...EMPTY, error: e instanceof Error ? e.message : String(e) }),
    );
  }, []);

  useEffect(() => {
    if (started) return; // React runs effects twice in development
    started = true;
    run();
  }, [run]);

  const value = useMemo(() => ({ ...state, retry: run }), [state, run]);
  return <Context value={value}>{children}</Context>;
}

export const useDbState = () => useContext(Context);

/** The loaded database. Only for components rendered after loading. */
export function useDb(): Db {
  const { db } = useContext(Context);
  if (!db) throw new Error('Database not loaded');
  return db;
}
