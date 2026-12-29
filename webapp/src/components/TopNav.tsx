import { useDbState } from '../lib/db';
import { href, type Page } from '../lib/router';
import { setTheme, useThemeChoice, type ThemeChoice } from '../lib/theme';
import { Icon, Logo, type IconName } from './Icon';
import { cx } from './ui';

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

export function TopNav({ page }: { page: Page }) {
  const { manifest } = useDbState();
  const theme = useThemeChoice();

  return (
    <header className="topbar">
      <div className="topbar-inner">
        <a className="brand" href={href('database')}>
          <Logo size={34} />
          <span className="brand-text">
            <strong>
              Lipid <span className="brand-cat">CAT</span>
            </strong>
            <small>{manifest ? `Beta · DB ${manifest.version}` : 'Beta'}</small>
          </span>
        </a>

        <nav className="top-tabs" aria-label="Main">
          {NAV.map((n) => (
            <a
              key={n.page}
              href={href(n.page)}
              className={cx('nav-link', n.page === page && 'is-active')}
              aria-current={n.page === page ? 'page' : undefined}
            >
              <Icon name={n.icon} size={17} />
              <span>{n.label}</span>
            </a>
          ))}
        </nav>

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
      </div>
    </header>
  );
}
