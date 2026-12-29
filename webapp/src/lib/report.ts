import { counts, evidenceText } from '../engine/screen';
import { VERDICTS, type Db, type ScreenOptions, type ScreenResult, type Verdict } from '../engine/types';
import { cosineText, fixed, formulaOf, int, nameOf, percent, plural, signed } from './format';
import { CONTAINERS, LEVELS, REASON_TEXT, TYPES, VERDICT } from './labels';

const esc = (s: string | number) =>
  String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');

const CSS = `
body{font:13px/1.5 "IBM Plex Sans",system-ui,"Segoe UI",sans-serif;color:#131a26;margin:0 auto;padding:40px 32px;max-width:1240px}
h1{font-size:24px;margin:0 0 20px;color:#122b55}
h2{font-size:16px;margin:32px 0 2px}
p{margin:0 0 10px;color:#5f6b7e}
dl{display:grid;grid-template-columns:repeat(auto-fill,minmax(230px,1fr));gap:10px 24px;margin:0 0 24px}
dt{color:#5f6b7e;font-size:12px}
dd{margin:0;overflow-wrap:anywhere}
.k{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin-bottom:14px}
.k div{border:1px solid #e4e9f1;border-radius:10px;padding:12px 16px}
.k b{display:block;font-size:22px}
.k span{color:#5f6b7e}
table{border-collapse:collapse;width:100%;font-size:12px}
th{text-align:left;color:#5f6b7e;font-weight:500;background:#f4f7fb}
th,td{padding:5px 8px;border-bottom:1px solid #e4e9f1;vertical-align:top}
.n{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
.m{font-family:ui-monospace,Consolas,monospace;font-size:11px;white-space:nowrap}
@media print{body{padding:0;font-size:10px}table{font-size:9px}tr{break-inside:avoid}thead{display:table-header-group}}
`;

const HEAD: [string, 'n' | ''][] = [
  ['ID', ''], ['m/z', 'n'], ['RT', 'n'], ['Match', ''], ['Formula', ''], ['Type', ''], ['Level', ''], ['Evidence', ''],
  ['Δ ppm', 'n'], ['Δ RT', 'n'], ['Cosine', 'n'], ['Reason', ''], ['Entry', ''],
];

/** Local date, not UTC */
const day = (d: Date) => [d.getFullYear(), d.getMonth() + 1, d.getDate()].map((x) => String(x).padStart(2, '0')).join('-');

/** One self-contained HTML page: open, print or archive it. No scripts, no external files. */
export function screeningReport(db: Db, file: string, o: ScreenOptions, r: ScreenResult, date: Date): string {
  const c = counts(r);
  const containers = db.vocab.containers.filter((_, k) => !o.containers || o.containers & (1 << k)).map((x) => CONTAINERS[x].label);
  const rt = {
    ignore: 'Not used',
    same: `± ${o.rtTol} min, reference LC method`,
    calibrate: `± ${o.rtTol} min, calibrated with ${o.anchors.length} standards`,
  }[o.rtMode];
  const settings: [string, string][] = [
    ['File', file],
    ['Date', day(date)],
    ['Database', `LipidCAT ${db.version}`],
    ['Polarity', o.pol ? 'Negative' : 'Positive'],
    ['m/z tolerance', `± ${o.ppm} ppm`],
    ['RT', rt],
    ['Containers', containers.join(', ')],
    ['Remove needs MS/MS', o.strict ? 'Yes' : 'No'],
    ['Rows with usable MS/MS', int(r.withMs2)],
  ];
  if (r.otherPol) settings.push(['Not screened', plural(r.otherPol, o.pol ? 'positive row' : 'negative row')]);

  const section = (verdict: Verdict) => {
    const code = VERDICTS.indexOf(verdict);
    const rows: string[] = [];
    for (let i = 0; i < r.rows; i++) {
      const f = r.feat[i];
      if (r.verdict[i] !== code || f < 0) continue;
      const cells: [string, string][] = [
        [esc(r.label[i]), ''],
        [fixed(r.mz[i], 4), 'n'],
        [fixed(r.rt[i], 2), 'n'],
        [esc(nameOf(db, f) || 'Unknown'), ''],
        [esc(formulaOf(db, f)), ''],
        [TYPES[db.feat.action[f]].label, ''],
        [LEVELS[db.feat.level[f]].label, ''],
        [evidenceText(r, i), ''],
        [signed(r.ppm[i], 1), 'n'],
        [signed(r.dRt[i], 2), 'n'],
        [cosineText(r.cosine[i]), 'n'],
        [REASON_TEXT[r.reason[i]], ''],
        [db.feat.id[f], 'm'],
      ];
      rows.push(`<tr>${cells.map(([v, k]) => `<td class="${k}">${v}</td>`).join('')}</tr>`);
    }
    if (!rows.length) return '';
    const head = HEAD.map(([t, k]) => `<th class="${k}">${t}</th>`).join('');
    return `<h2>${esc(VERDICT[verdict].label)} (${int(rows.length)})</h2><p>${VERDICT[verdict].help}</p>
<table><thead><tr>${head}</tr></thead><tbody>${rows.join('\n')}</tbody></table>`;
  };

  const kpi = (verdict: Verdict) =>
    `<div><b>${int(c[verdict])}</b><span>${esc(VERDICT[verdict].label)} · ${esc(percent(c[verdict], r.rows))}</span></div>`;
  const chance = r.unproven
    ? `<p>${o.rtMode === 'ignore' ? 'm/z' : 'm/z + RT'} matches without MS/MS proof: ${int(r.unproven)}. About ${int(Math.round(r.chance))} of them may be chance.</p>`
    : '';

  return `<!doctype html>
<html lang="en">
<head><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Lipid CAT report · ${esc(file)}</title><style>${CSS}</style></head>
<body>
<h1>Lipid CAT · Screening report</h1>
<dl>${settings.map(([k, v]) => `<div><dt>${k}</dt><dd>${esc(v)}</dd></div>`).join('')}</dl>
<div class="k">${kpi('remove')}${kpi('flag')}${kpi('review')}${kpi('keep')}</div>
${chance}
${section('remove')}
${section('flag')}
${section('review')}
</body>
</html>`;
}
