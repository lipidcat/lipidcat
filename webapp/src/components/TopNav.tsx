import { useDbState } from '../lib/db';
import { href, type Page } from '../lib/router';
import { setTheme, useDark } from '../lib/theme';
import { Icon, Logo, type IconName } from './Icon';
import { cx } from './ui';

const NAV: { page: Page; label: string; icon: IconName }[] = [
  { page: 'database', label: 'Database', icon: 'database' },
  { page: 'spectrum', label: 'Spectrum Search', icon: 'spectrum' },
  { page: 'screen', label: 'Table Screening', icon: 'table' },
  { page: 'download', label: 'Downloads', icon: 'download' },
];

export function TopNav({ page }: { page: Page }) {
  const { manifest } = useDbState();
  const dark = useDark();

  return (
    <header className="topbar">
      <div className="topbar-inner">
        <a className="brand" href={href('database')}>
          <Logo size={32} variant={dark ? 'dark' : 'light'} />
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
              <Icon name={n.icon} size={16} />
              <span>{n.label}</span>
            </a>
          ))}
        </nav>

        <button
          type="button"
          className="theme-toggle"
          aria-label={dark ? 'Switch to light theme' : 'Switch to dark theme'}
          title={dark ? 'Dark mode · switch to light' : 'Light mode · switch to dark'}
          onClick={() => setTheme(dark ? 'light' : 'dark')}
        >
          <Icon name={dark ? 'moon' : 'sun'} size={18} />
        </button>
      </div>
    </header>
  );
}
