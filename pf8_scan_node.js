// Step 12: run the step-7 Pf8 site-level extractor (pf8_zarr_extract.js) under Node 18+ on any region set.
// Usage: node pf8_scan_node.js <pf8_zarr_extract.js> <reg_js.json> <outdir> [PAD]
// Resumable: chunk ci is written to <outdir>/chunk_<ci>.tsv (idx, pos, pass, AN, REF, ALT, AC); finished chunks are skipped.
const fs = require('fs'), path = require('path');
const [src, regf, out, padArg] = process.argv.slice(2);
const PAD = +(padArg || 60);
const BASE = 'https://pf8-release.cog.sanger.ac.uk';
const realFetch = global.fetch;
global.fetch = async (u, o) => {
  for (let t = 0; t < 6; t++) {
    try { const r = await realFetch(u.startsWith('/') ? BASE + u : u, o); if (r.ok || r.status === 206) return r; }
    catch (e) { }
    await new Promise(r => setTimeout(r, 2000 * (t + 1)));
  }
  throw new Error('fetch failed ' + u);
};
let code = fs.readFileSync(src, 'utf8').replace(/async function runScan[\s\S]*$/, '');
eval(code + '\nglobal.zipIndex=zipIndex; global.zread=zread; global.blosc=blosc; global.vlen=vlen;');
const REG = JSON.parse(fs.readFileSync(regf, 'utf8'));
fs.mkdirSync(out, {recursive: true});
(async () => {
  const idxf = path.join(out, 'zip_index.json');
  let E;
  if (fs.existsSync(idxf)) E = new Map(JSON.parse(fs.readFileSync(idxf, 'utf8')));
  else {
    const all = await zipIndex();
    E = new Map([...all].filter(([k]) => k.startsWith('variants/') && /^(variants\/(POS|CHROM|FILTER_PASS|AN|REF)\/\d+|variants\/(AC|ALT)\/\d+\.0)$/.test(k)));
    fs.writeFileSync(idxf + '.tmp', JSON.stringify([...E])); fs.renameSync(idxf + '.tmp', idxf);
    console.log('index entries kept', E.size, 'of', all.size);
  }
  const T0 = Date.now(), LIMIT = +(process.env.LIMIT_S || 160) * 1000;
  const nChunks = Math.ceil(12493205 / 131072);
  for (let ci = 0; ci < nChunks; ci++) {
    const f = path.join(out, `chunk_${ci}.tsv`);
    if (fs.existsSync(f)) continue;
    if (Date.now() - T0 > LIMIT) { console.log('time limit; resume later'); return; }
    const pos = new Int32Array(blosc(await zread(E, 'variants/POS/' + ci)).buffer.slice(0));
    const chr = vlen(blosc(await zread(E, 'variants/CHROM/' + ci)));
    const hits = [];
    for (let i = 0; i < pos.length;) {
      const c = chr[i]; let k = i; while (k < pos.length && chr[k] === c) k++;
      const regs = REG[c];
      if (regs) { let r = 0; for (let v = i; v < k; v++) { const p = pos[v];
        while (r < regs.length && regs[r][1] < p) r++;
        for (let q = r; q < regs.length && regs[q][0] - PAD <= p; q++) if (p <= regs[q][1]) hits.push([v, regs[q][2]]); } }
      i = k;
    }
    const lines = [];
    if (hits.length) {
      const [fpb, anb, acb, refb, altb] = await Promise.all(['FILTER_PASS/' + ci, 'AN/' + ci, 'AC/' + ci + '.0', 'REF/' + ci, 'ALT/' + ci + '.0'].map(x => zread(E, 'variants/' + x)));
      const fp = blosc(fpb), an = new Int32Array(blosc(anb).buffer.slice(0)), ac = new Int32Array(blosc(acb).buffer.slice(0));
      const ref = vlen(blosc(refb)), alt = vlen(blosc(altb));
      for (const [v, ti] of hits) { const a = [], cnt = [];
        for (let x = 0; x < 6; x++) { const s = alt[v * 6 + x]; if (s) { a.push(s); cnt.push(ac[v * 6 + x]); } }
        lines.push([ti, pos[v], fp[v], an[v], ref[v], a.join(','), cnt.join(',')].join('\t')); }
    }
    fs.writeFileSync(f + '.tmp', lines.join('\n') + (lines.length ? '\n' : ''));
    fs.renameSync(f + '.tmp', f);
    console.log(new Date().toISOString(), 'chunk', ci, 'hits', hits.length);
  }
  console.log('DONE');
})().catch(e => { console.error('ERR', e); process.exit(1); });
