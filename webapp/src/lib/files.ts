import { useCallback, useEffect, useRef, useState } from 'react';

/** Save text or a blob as a file. Nothing leaves the computer. */
export function saveFile(name: string, content: Blob | string, type = 'text/plain;charset=utf-8'): void {
  const blob = typeof content === 'string' ? new Blob([content], { type }) : content;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 10_000);
}

export async function copyText(text: string): Promise<void> {
  try {
    await navigator.clipboard.writeText(text);
  } catch {
    // no clipboard permission (e.g. plain http): use the old way
    const focused = document.activeElement as HTMLElement | null;
    const t = document.createElement('textarea');
    t.value = text;
    t.style.position = 'fixed';
    t.style.opacity = '0';
    (document.querySelector('dialog[open]') ?? document.body).append(t);
    t.select();
    document.execCommand('copy');
    t.remove();
    focused?.focus();
  }
}

/** Short-lived confirmation, e.g. a check mark after copying. */
export function useFlash(ms = 1600): [boolean, () => void] {
  const [on, setOn] = useState(false);
  const timer = useRef<ReturnType<typeof setTimeout>>(undefined);
  useEffect(() => () => clearTimeout(timer.current), []);
  const flash = useCallback(() => {
    setOn(true);
    clearTimeout(timer.current);
    timer.current = setTimeout(() => setOn(false), ms);
  }, [ms]);
  return [on, flash];
}

export const baseName = (file: string) => file.replace(/\.[^.]+$/, '');
