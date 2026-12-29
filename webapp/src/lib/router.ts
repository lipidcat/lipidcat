import { useSyncExternalStore } from 'react';

export type Page = 'database' | 'spectrum' | 'screen' | 'download';
const PAGES: Page[] = ['database', 'spectrum', 'screen', 'download'];

export interface Route {
  page: Page;
  /** open entry (?feature=ID) and search text (?q=...) */
  params: URLSearchParams;
}

function parse(hash: string): Route {
  const [path, query = ''] = hash.replace(/^#\/?/, '').split('?');
  return { page: PAGES.find((p) => p === path) ?? 'database', params: new URLSearchParams(query) };
}

let current = parse(location.hash);
const listeners = new Set<() => void>();

function show(hash: string): void {
  current = parse(hash);
  listeners.forEach((l) => l());
}
window.addEventListener('hashchange', () => show(location.hash));

const subscribe = (l: () => void) => {
  listeners.add(l);
  return () => listeners.delete(l);
};

export const useRoute = () => useSyncExternalStore(subscribe, () => current);

export function href(page: Page, params: Record<string, string> = {}): string {
  const q = new URLSearchParams(params).toString();
  return `#/${page}${q ? `?${q}` : ''}`;
}

/** Number of steps setParam() has added since the page was opened by a link */
const steps = (): number => history.state?.steps ?? 0;

/** Change one parameter of the current address. `replace` adds no step to the browser history. */
export function setParam(key: string, value: string | null, replace = false): void {
  const params = new URLSearchParams(current.params);
  if (value) params.set(key, value);
  else params.delete(key);
  const next = href(current.page, Object.fromEntries(params));
  if (next === href(current.page, Object.fromEntries(current.params))) return;
  try {
    if (replace) history.replaceState(history.state, '', next);
    else history.pushState({ steps: steps() + 1 }, '', next);
  } catch {
    // Safari allows 100 changes in 30 s. The page still changes, only the address stays behind.
  }
  show(next);
}

/** Set while closeParam() waits for the browser to go back */
let closing: { key: string; timer: ReturnType<typeof setTimeout> } | null = null;

function finish(): void {
  if (!closing) return;
  clearTimeout(closing.timer);
  const { key } = closing;
  closing = null;
  show(location.hash);
  // after a link to an entry, the first address holds the parameter too
  setParam(key, null, true);
}
window.addEventListener('popstate', finish);

/** Remove a parameter and the steps added for it, so that Back does not pass through them again. */
export function closeParam(key: string): void {
  if (!steps()) setParam(key, null, true);
  else if (!closing) {
    history.go(-steps());
    // in case the browser has dropped the old steps
    closing = { key, timer: setTimeout(finish, 500) };
  }
}
