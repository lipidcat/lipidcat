/** Stroke icons on a 24 × 24 grid. */
const PATHS = {
  database: 'M4 6c0-1.7 3.6-3 8-3s8 1.3 8 3-3.6 3-8 3-8-1.3-8-3ZM4 6v12c0 1.7 3.6 3 8 3s8-1.3 8-3V6M4 12c0 1.7 3.6 3 8 3s8-1.3 8-3',
  spectrum: 'M3 20h18M6 20v-6M10 20V5M14 20v-9M18 20V9',
  table: 'M4 4h16v16H4zM4 9.5h16M4 15h16M10 9.5V20',
  download: 'M12 4v11m0 0 4.5-4.5M12 15l-4.5-4.5M4 20h16',
  search: 'M10.5 17a6.5 6.5 0 1 0 0-13 6.5 6.5 0 0 0 0 13ZM20 20l-4.8-4.8',
  close: 'M6 6l12 12M18 6 6 18',
  menu: 'M4 7h16M4 12h16M4 17h16',
  left: 'M14.5 6l-6 6 6 6',
  right: 'M9.5 6l6 6-6 6',
  down: 'M6 9.5l6 6 6-6',
  up: 'M6 14.5l6-6 6 6',
  rail: 'M4 5h16v14H4zM9.5 5v14',
  sun: 'M12 16.5a4.5 4.5 0 1 0 0-9 4.5 4.5 0 0 0 0 9ZM12 2.5v2M12 19.5v2M2.5 12h2M19.5 12h2M5.3 5.3l1.4 1.4M17.3 17.3l1.4 1.4M5.3 18.7l1.4-1.4M17.3 6.7l1.4-1.4',
  moon: 'M20 14.5A8 8 0 0 1 9.5 4a8 8 0 1 0 10.5 10.5Z',
  screen: 'M3.5 5h17v11h-17zM9 20h6M12 16v4',
  copy: 'M9 9h11v11H9zM5.5 15H4V4h11v1.5',
  check: 'M5 12.5l4.5 4.5L19 7.5',
  remove: 'M12 21a9 9 0 1 0 0-18 9 9 0 0 0 0 18ZM8 12h8',
  flag: 'M6 21V4M6 4.5h11.5l-2.5 4 2.5 4H6',
  eye: 'M2.5 12S6 5.5 12 5.5 21.5 12 21.5 12 18 18.5 12 18.5 2.5 12 2.5 12ZM12 14.7a2.7 2.7 0 1 0 0-5.4 2.7 2.7 0 0 0 0 5.4Z',
  info: 'M12 21a9 9 0 1 0 0-18 9 9 0 0 0 0 18ZM12 11v5.5M12 7.6v.1',
  warn: 'M12 4 2.8 19.5h18.4ZM12 10v4.5M12 16.9v.1',
  file: 'M6 3h8l4.5 4.5V21H6zM14 3v4.5h4.5',
  upload: 'M12 16V5m0 0L7.5 9.5M12 5l4.5 4.5M4 20h16',
  sliders: 'M4 7h9M17 7h3M4 17h3M11 17h9M15 9.2a2.2 2.2 0 1 0 0-4.4 2.2 2.2 0 0 0 0 4.4ZM9 19.2a2.2 2.2 0 1 0 0-4.4 2.2 2.2 0 0 0 0 4.4Z',
  reset: 'M4.5 5v5h5M5 10a7.5 7.5 0 1 1-.6 4',
  sort: 'M8 10l4-4 4 4M8 14l4 4 4-4',
  play: 'M8 5.5v13l10.5-6.5Z',
} as const;

export type IconName = keyof typeof PATHS;

export function Icon({ name, size = 18, className }: { name: IconName; size?: number; className?: string }) {
  return (
    <svg
      className={className}
      width={size}
      height={size}
      viewBox="0 0 24 24"
      fill="none"
      stroke="currentColor"
      strokeWidth={size <= 16 ? 1.9 : 1.7}
      strokeLinecap="round"
      strokeLinejoin="round"
      aria-hidden="true"
    >
      <path d={PATHS[name]} />
    </svg>
  );
}

/** Lipid CAT vial-and-cat brand mark (Option A1). Master SVGs live in public/brand/. */
export function Logo({ size = 34, variant = 'dark' }: { size?: number; variant?: 'dark' | 'light' }) {
  const dark = variant === 'dark';
  const outline = dark ? '#FFFFFF' : '#172842';
  const vialFill = dark ? 'none' : '#FFFFFF';
  const capFill = dark ? '#82E1D6' : '#32A39B';
  const catFill = dark ? '#72C4F6' : '#2E84D6';
  const eyeStroke = dark ? '#172842' : '#FFFFFF';
  return (
    <svg width={size} height={size} viewBox="0 0 64 64" aria-hidden="true">
      <path
        fill={vialFill}
        stroke={outline}
        strokeWidth="3.1"
        strokeLinejoin="round"
        d="M21 13V17.6C21 23 12 23.6 12 29.6V52.5A7 7 0 0 0 19 59.5H45A7 7 0 0 0 52 52.5V29.6C52 23.6 43 23 43 17.6V13Z"
      />
      <rect
        x="17.5"
        y="4.5"
        width="29"
        height="8.5"
        rx="2.75"
        fill={capFill}
        stroke={outline}
        strokeWidth="3.1"
        strokeLinejoin="round"
      />
      <path
        fill={catFill}
        d="M15.4 39.4H17.3L19.7 32.1Q21 29.9 22.9 31.2L27.5 35.2Q32 34.3 36.5 35.2L41.1 31.2Q43 29.9 44.3 32.1L46.7 39.4H48.6V52.6A3.4 3.4 0 0 1 45.2 56H18.8A3.4 3.4 0 0 1 15.4 52.6Z"
      />
      <path
        fill="none"
        stroke={eyeStroke}
        strokeWidth="2.6"
        strokeLinecap="round"
        d="M21.6 47A3.4 2.85 0 0 1 28.4 47M35.6 47A3.4 2.85 0 0 1 42.4 47"
      />
    </svg>
  );
}
