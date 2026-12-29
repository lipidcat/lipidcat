import { Activity, useEffect, useRef, useState, type ComponentType } from 'react';
import { FeatureDrawer } from './components/FeatureDrawer';
import { Loading } from './components/Loading';
import { Sidebar } from './components/Sidebar';
import { useDbState } from './lib/db';
import { useRoute, type Page } from './lib/router';
import { DatabasePage } from './pages/DatabasePage';
import { DownloadPage } from './pages/DownloadPage';
import { ScreenPage } from './pages/ScreenPage';
import { SpectrumPage } from './pages/SpectrumPage';

const TITLES: Record<Page, string> = {
  database: 'Database',
  spectrum: 'Spectrum Search',
  screen: 'Table Screening',
  download: 'Downloads',
};

const PAGES: Record<Page, ComponentType> = {
  database: DatabasePage,
  spectrum: SpectrumPage,
  screen: ScreenPage,
  download: DownloadPage,
};

export function App() {
  const { page } = useRoute();
  const { db } = useDbState();
  const main = useRef<HTMLElement>(null);
  // visited pages stay in memory, so inputs and results survive a page change
  const [visited, setVisited] = useState<Page[]>([page]);
  if (!visited.includes(page)) setVisited([...visited, page]);

  const first = useRef(true);
  useEffect(() => {
    document.title = `${TITLES[page]} · Lipid CAT`;
    if (first.current) {
      first.current = false;
      return;
    }
    window.scrollTo(0, 0);
    main.current?.focus({ preventScroll: true });
  }, [page]);

  return (
    <>
      <a className="skip" href="#main" onClick={(e) => { e.preventDefault(); main.current?.focus(); }}>
        Skip to content
      </a>
      <div className="app">
        <Sidebar page={page} />
        <main ref={main} id="main" tabIndex={-1}>
          {db ? (
            visited.map((p) => {
              const View = PAGES[p];
              return (
                <Activity key={p} mode={p === page ? 'visible' : 'hidden'}>
                  <div className="page">
                    <View />
                  </div>
                </Activity>
              );
            })
          ) : (
            <div className="page">
              <Loading />
            </div>
          )}
        </main>
      </div>
      {db && <FeatureDrawer />}
    </>
  );
}
