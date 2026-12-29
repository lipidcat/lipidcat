/** Scroll gently, or at once if the system asks for less motion. */
export function glideTo(el: Element | null | undefined, block: ScrollLogicalPosition = 'start'): void {
  const still = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  el?.scrollIntoView({ block, behavior: still ? 'auto' : 'smooth' });
}
