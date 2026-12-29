import { useEffect, useRef, useState } from 'react';
import { useDbState } from '../lib/db';
import { href, type Page } from '../lib/router';
import { setTheme, useThemeChoice, type ThemeChoice } from '../lib/theme';
import { Icon, Logo, type IconName } from './Icon';
import { cx, IconButton } from './ui';

const NAV: { page: Page; label: string; icon: IconName }[] = [
  { page: 'database', label: 'Database', icon: 'database' },
  { page: 'spectrum', label: 'Spectrum Search', icon: 'spectrum' },
  { page: 'screen', label: 'Table Screening', icon: 'table' },
  { page: 'download', label: 'Downloads', icon: 'download' },
];

const THEMES: { value: ThemeChoice; label: string; icon: IconName }[] = [
  { value: 'light', label: 'Light', icon: 'sun' },
  { value: 'system', label: 'System', icon: 'screen' },
  { value: 'dark', label: 'Dark', icon: 'moon' },
];

const KEY = 'lipidcat-rail';
const readRail = () => {
  try {
    return localStorage.getItem(KEY) === '1';
  } catch {
    return false;
  }
};

export function Sidebar({ page }: { page: Page }) {
  const { manifest } = useDbState();
  const theme = useThemeChoice();
  const [rail, setRail] = useState(readRail);
  const [open, setOpen] = useState(false);

  useEffect(() => setOpen(false), [page]);
  const topbar = useRef<HTMLDivElement>(null);
  const sidebar = useRef<HTMLElement>(null);
  useEffect(() => {
    if (!open) return;
    const close = () => setOpen(false);
    const esc = (e: KeyboardEvent) => e.key === 'Escape' && close();
    // on a wide window the menu is always there
    const wide = window.matchMedia('(min-width: 960px)');
    window.addEventListener('keydown', esc);
    wide.addEventListener('change', close);
    // the page behind the menu cannot be reached
    const behind = document.querySelectorAll<HTMLElement>('#main, .skip');
    behind.forEach((e) => (e.inert = true));
    sidebar.current?.querySelector<HTMLButtonElement>('.drawer-only')?.focus();
    return () => {
      window.removeEventListener('keydown', esc);
      wide.removeEventListener('change', close);
      behind.forEach((e) => (e.inert = false));
      if (sidebar.current?.contains(document.activeElement) || document.activeElement === document.body) topbar.current?.querySelector('button')?.focus();
    };
  }, [open]);

  const toggleRail = () => {
    setRail(!rail);
    try {
      localStorage.setItem(KEY, rail ? '0' : '1');
    } catch {
      /* storage blocked */
    }
  };

  const brand = (
    <a className="brand" href={href('database')} onClick={() => setOpen(false)}>
      <Logo />
      <span className="brand-text">
        <strong>Lipid CAT</strong>
        <small>{manifest ? `Beta · DB ${manifest.version}` : 'Beta'}</small>
      </span>
    </a>
  );

  return (
    <>
      <div className="topbar" ref={topbar} inert={open}>
        <IconButton label="Open menu" icon="menu" size={22} aria-expanded={open} onClick={() => setOpen(true)} />
        {brand}
      </div>
      {open && <div className="scrim" onClick={() => setOpen(false)} />}
      <aside ref={sidebar} className={cx('sidebar', rail && 'is-rail', open && 'is-open')}>
        <div className="sidebar-head">
          {brand}
          <IconButton className="drawer-only" label="Close menu" icon="close" onClick={() => setOpen(false)} />
        </div>
        <nav aria-label="Main">
          {NAV.map((n) => (
            <a
              key={n.page}
              href={href(n.page)}
              className={cx('nav-link', n.page === page && 'is-active')}
              aria-current={n.page === page ? 'page' : undefined}
              title={rail ? n.label : undefined}
              onClick={() => setOpen(false)}
            >
              <Icon name={n.icon} size={19} />
              <span>{n.label}</span>
            </a>
          ))}
        </nav>
        <div className="sidebar-foot">
          <div className="themes" role="group" aria-label="Theme">
            {THEMES.map((t) => (
              <button
                key={t.value}
                type="button"
                aria-pressed={theme === t.value}
                aria-label={t.label}
                title={t.label}
                onClick={() => setTheme(t.value)}
              >
                <Icon name={t.icon} size={16} />
              </button>
            ))}
          </div>
          <button type="button" className="rail-toggle" aria-label={rail ? 'Expand menu' : 'Collapse menu'} title={rail ? 'Expand menu' : 'Collapse menu'} onClick={toggleRail}>
            <Icon name="rail" size={18} />
          </button>
        </div>
      </aside>
    </>
  );
}
