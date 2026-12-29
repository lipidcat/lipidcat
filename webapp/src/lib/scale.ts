/** Round axis values inside [min, max], about `count` steps apart. */
export function ticks(min: number, max: number, count: number): { values: number[]; digits: number } {
  const span = max - min;
  if (!(span > 0)) return { values: [min], digits: 0 };
  const raw = span / Math.max(1, count);
  const power = 10 ** Math.floor(Math.log10(raw));
  // the round step closest to the wanted one
  const far = (s: number) => Math.abs(Math.log(s / raw));
  const step = [1, 2, 5, 10].map((m) => m * power).reduce((a, b) => (far(b) < far(a) ? b : a));
  const digits = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  const values: number[] = [];
  for (let k = Math.ceil(min / step - 1e-9); k * step <= max + step * 1e-9; k++) values.push(Number((k * step).toFixed(digits)));
  return { values, digits };
}
