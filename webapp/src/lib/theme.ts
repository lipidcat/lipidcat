import { useSyncExternalStore } from 'react';

export type ThemeChoice = 'light' | 'system' | 'dark';
const KEY = 'lipidcat-theme';
const system = matchMedia('(prefers-color-scheme: dark)');
const listeners = new Set<() => void>();

const read = (): ThemeChoice => {
  try {
    const v = localStorage.getItem(KEY);
    return v === 'light' || v === 'dark' ? v : 'system';
  } catch {
    return 'system';
  }
};

let choice = read();
const isDark = () => choice === 'dark' || (choice === 'system' && system.matches);

function apply() {
  document.documentElement.dataset.theme = isDark() ? 'dark' : 'light';
  listeners.forEach((l) => l());
}
system.addEventListener('change', apply);

const subscribe = (l: () => void) => {
  listeners.add(l);
  return () => listeners.delete(l);
};

export const useThemeChoice = () => useSyncExternalStore(subscribe, () => choice);
/** Changes when the colours change; canvas drawings depend on it. */
export const useDark = () => useSyncExternalStore(subscribe, isDark);

export function setTheme(next: ThemeChoice): void {
  choice = next;
  try {
    if (next === 'system') localStorage.removeItem(KEY);
    else localStorage.setItem(KEY, next);
  } catch {
    /* storage blocked: keep it for this visit */
  }
  apply();
}
