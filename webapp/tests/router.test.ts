import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';

/** A browser history in memory. Like the real one, go() works later and then sends popstate and hashchange. */
class FakeHistory {
  stack: { state: { steps: number } | null; hash: string }[] = [{ state: null, hash: '#/database' }];
  at = 0;
  get state() {
    return this.stack[this.at].state;
  }
  pushState(state: { steps: number }, _: string, hash: string) {
    this.stack = [...this.stack.slice(0, this.at + 1), { state, hash }];
    this.at++;
  }
  replaceState(state: { steps: number }, _: string, hash: string) {
    this.stack[this.at] = { state, hash };
  }
  go(n: number) {
    setTimeout(() => {
      if (!this.stack[this.at + n]) return;
      this.at += n;
      page.dispatchEvent(new Event('popstate'));
      page.dispatchEvent(new Event('hashchange'));
    });
  }
}

const page = new EventTarget();
const browser = new FakeHistory();
const later = (ms = 5) => new Promise((r) => setTimeout(r, ms));
let router: typeof import('../src/lib/router');

beforeAll(async () => {
  vi.stubGlobal('window', page);
  vi.stubGlobal('history', browser);
  vi.stubGlobal('location', { get hash() { return browser.stack[browser.at].hash; } });
  vi.resetModules();
  router = await import('../src/lib/router');
});
afterAll(() => vi.unstubAllGlobals());

const address = () => browser.stack[browser.at].hash;

describe('address and Back button', () => {
  it('closing an entry removes its steps', async () => {
    for (const id of ['A', 'B', 'C']) {
      router.setParam('feature', id);
      expect(address()).toBe(`#/database?feature=${id}`);
      router.closeParam('feature');
      await later();
      expect([address(), browser.at]).toEqual(['#/database', 0]);
    }
  });

  it('Back returns to the entry before, and closing leaves all of them', async () => {
    router.setParam('feature', 'A');
    router.setParam('feature', 'B');
    router.setParam('feature', 'C', true); // previous / next adds no step
    expect(browser.at).toBe(2);
    browser.go(-1);
    await later();
    expect(address()).toBe('#/database?feature=A');
    router.setParam('feature', 'D');
    router.closeParam('feature');
    router.closeParam('feature'); // a double click must not go back twice
    await later();
    expect([address(), browser.at]).toEqual(['#/database', 0]);
  });

  it('a link to an entry closes in place', () => {
    browser.stack = [{ state: null, hash: '#/database?q=x&feature=A' }];
    page.dispatchEvent(new Event('hashchange'));
    router.closeParam('feature');
    expect([address(), browser.stack.length]).toEqual(['#/database?q=x', 1]);
  });

  it('closes after a link to an entry and related entries', async () => {
    for (const related of [['B'], ['B', 'C'], ['B', 'A']]) {
      browser.stack = [{ state: null, hash: '#/database?q=x&feature=A' }];
      browser.at = 0;
      page.dispatchEvent(new Event('hashchange'));
      for (const id of related) router.setParam('feature', id);
      router.closeParam('feature');
      await later();
      expect([address(), browser.at], related.join()).toEqual(['#/database?q=x', 0]);
      // Back and Forward still open entries
      browser.go(1);
      await later();
      expect(address()).toBe('#/database?q=x&feature=B');
    }
  });

  it('closes although the browser has dropped the old steps', async () => {
    browser.stack = [{ state: { steps: 3 }, hash: '#/database?feature=A' }];
    browser.at = 0;
    page.dispatchEvent(new Event('hashchange'));
    router.closeParam('feature');
    await later(600);
    expect(address()).toBe('#/database');
  });

  it('goes on if the browser refuses to change the address', () => {
    const replace = vi.spyOn(browser, 'replaceState').mockImplementation(() => {
      throw new Error('SecurityError');
    });
    expect(() => router.setParam('q', 'abc', true)).not.toThrow();
    replace.mockRestore();
  });
});
