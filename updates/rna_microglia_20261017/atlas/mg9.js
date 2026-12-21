'use strict';
(() => {
  const $ = (s) => document.querySelector(s),
    add = (root, tag, txt, cls) => {
      const a = document.createElement(tag);
      if (txt != null) a.textContent = txt;
      if (cls) a.className = cls;
      root.append(a);
      return a;
    },
    num = d3.format(',d'),
    val = (n) => (n == null ? '—' : typeof n === 'number' ? d3.format(',.4~g')(n) : String(n)),
    pct = (a, b) => (b ? ((100 * a) / b).toFixed(1) + '%' : '—'),
    seq = (n) => ('0' + n).slice(-2),
    cache = {},
    groups = ['WT_3mo', 'WT_21mo', '5xFAD_3mo'],
    labels = ['WT 3 mo', 'WT 21 mo', '5xFAD'],
    ink = '#1c3443';
  const pages = [
    null,
    [
      'Shared TE RNA changes',
      'Which TE copies change in both comparisons?',
      'Compare the original WT 3 mo–detected RNA screen across 575,889 copies. Each circle compares a target with WT 3 mo.',
      'The snapshot includes every eligible hit up to raw P = 0.10 in either comparison. Different directions can occur in the intersection.',
    ],
    [
      'ATAC at shared RNA hits',
      'Accessibility at the same TE copies',
      'Start with the 753 shared nominal RNA hits. The default selects the 572 with lower RNA in both targets.',
      'ATAC is mean coverage over the annotated TE body. A difference in coverage does not establish differential accessibility.',
    ],
    [
      'Detection rules',
      'How the detection rule changes the screen',
      'Compare the WT 3 mo detection requirement with detection in either group. Counts use the original raw P < 0.05 screens.',
      'The either-group analyses covered 764,284 ageing and 705,800 5xFAD copies. The ATAC sensitivity series starts from the original shared RNA decreases.',
    ],
    [
      'MER90 and MTD',
      'RNA and ATAC at individual repeats',
      'Inspect each mouse and the surrounding ATAC coverage. The shaded interval marks the repeat body.',
      'RNA is IRescue allocation per million gene UMIs. ATAC is normalized bigWig signal. The two assays use separate nuclei.',
    ],
    [
      'MG-9 by mouse',
      'How common is MG-9 in each mouse?',
      'Follow the nuclei from the full RNA sample through barcode matching to the published MG-9 label.',
      'Percentages use labelled, matched nuclei from that mouse. Unmatched nuclei are excluded from both state groups.',
    ],
    [
      'Persistence outside MG-9',
      'How much of the TE RNA change persists outside MG-9?',
      'Compare the same 11 mice and 25,930 TE copies before and after removing 287 MG-9 nuclei from 7,654 matched microglia. Each point is one TE copy.',
      'Persistence requires a hit in both fits with the same sign. The denominator is the number of hits before removal. Display filters and zoom do not change this denominator. The two refits share mice and controls. At 5% BH FDR neither contrast has significant hits in either fit.',
    ],
    [
      'Shared decreases after removal',
      'Do shared RNA decreases persist?',
      'Follow the same original decreases through barcode matching and MG-9 exclusion. Compare direction with statistical support.',
      '571 of 572 shared decreases are on autosomes or X. Only 149 met the matched refit criteria. A count of lower means uses no P-value threshold.',
    ],
    [
      'MG-9 vs other microglia',
      'Which TE copies differ within mice?',
      'The paired model compares MG-9 with the other labelled microglia in the same mouse. Positive values indicate more RNA in MG-9.',
      'Lx7 is the only copy below 5% BH FDR in this paired screen. It has low allocation counts. The example stays fixed when filters change.',
    ],
    [
      'Subfamily composition',
      'Do TE subfamily proportions shift in MG-9?',
      'Compare paired differences in the percentage of TE RNA and the overall distance under random state labels.',
      'The null distribution uses 1,999 draws. The permutation test covers the full set of subfamilies even when the displayed subfamilies are filtered.',
    ],
    [
      'State by condition',
      'Does the MG-9 difference vary by condition?',
      'Compare the paired state effects in WT 21 mo and 5xFAD at individual TE copies. The per-mouse panel shows overall TE RNA.',
      'The interaction is the WT 21 mo state contrast minus the 5xFAD state contrast. No interaction passes 5% BH FDR.',
    ],
    [
      'Removal control',
      'MG-9 removal and random removal',
      'Within each mouse compare the two states, then inspect the change after removing MG-9 relative to equally sized random removals.',
      'Intervals are the matched random-removal reference ranges. The shared sets were selected on the original RNA screen.',
    ],
    [
      'RNA sets by state',
      'How do the original RNA sets behave by state?',
      'Choose an RNA set to compare MG-9 and other nuclei within each mouse. The summary shows the original paired tests across the six sets.',
      'Shares use the total TE allocations within each state. The sets overlap and were selected using the same study. The paired tests are exploratory.',
    ],
    [
      'Charlie1 coverage',
      'A01 · Charlie1 and its two ATAC peaks',
      'Explore chr10 in mm10. The shaded TE spans 58,323,970–58,324,816. Peak 2 overlaps 366 bp of the TE and was called in one ATAC mouse.',
      'H3K27ac is a shared WT female microglia reference from GSE231402 in RPGC units. ATAC tracks show depth per million alignments in 20 bp bins.',
    ],
    [
      'Charlie1 and Lims1',
      'Which promoter is linked to Charlie1?',
      'Explore scores for the two complete ATAC intervals, then compare Lims1 RNA across mice. Each promoter is identified by its transcription start site.',
      'ABC is a prediction for each full peak and promoter. The shared H3K27ac reference is GSE231402. GSE292803 provides mouse contact maps. 5xFAD uses the young WT contact proxy.',
    ],
    [
      'GENOVA archive',
      'GENOVA compartment saddles',
      'Human cortex reference only. Select the chromosome and samples to compare observed / expected contacts across compartment quantiles.',
      'These are the original human cis matrices. They do not measure mouse microglia. The archive download separates the saddle from the loop and TAD figures.',
    ],
    [
      'Peak overlap vs coverage',
      'Does higher coverage mean a called peak?',
      'Compare direct ATAC peak overlap with coverage in both targets among the shared RNA hits. The two criteria answer different questions.',
      'Coverage changes are descriptive. A single TE can overlap several peaks but contributes only once to each set.',
    ],
  ];
  let f,
    s,
    T,
    raw,
    section,
    token = 0,
    timer,
    uid = 0;
  async function data(k) {
    if (!cache[k])
      cache[k] = (async () => {
        const r = await fetch('downloads/MG9_' + k + (k === 'figures' ? '.json.gz' : '.tsv.gz'));
        if (!r.ok) throw Error('Missing ' + k + ' data (' + r.status + ')');
        const b = new Uint8Array(await r.arrayBuffer()),
          txt =
            b[0] === 31 && b[1] === 139
              ? await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).text()
              : new TextDecoder().decode(b);
        if (k !== 'figures') return d3.tsvParse(txt, d3.autoType);
        return Object.fromEntries(
          Object.entries(JSON.parse(txt)).map(([k, t]) => [
            k,
            t.data.map((a) => Object.fromEntries(t.columns.map((c, i) => [c, a[i]]))),
          ]),
        );
      })().catch((err) => {
        delete cache[k];
        throw err;
      });
    return cache[k];
  }
  function group(text, open = false) {
    section = add($('#options'), 'details');
    section.open = open;
    add(section, 'summary', text);
  }
  function input(key, label, v, type, opts = {}) {
    s[key] = v;
    let box = add(section, 'label', null, type === 'select' || type === 'text' ? 'stack' : '');
    add(box, 'span', label);
    let e = add(box, type === 'select' ? 'select' : 'input');
    e.id = 'i-' + key;
    if (type === 'select') {
      for (let [x, y] of Object.entries(opts)) e.add(new Option(y, x));
    } else {
      e.type = type;
      Object.assign(e, opts);
    }
    if (type === 'checkbox') e.checked = v;
    else e.value = v;
    let out = type === 'range' ? add(box, 'output', v) : null;
    e.oninput = () => {
      if (!e.validity.valid) return;
      let a =
        type === 'checkbox'
          ? e.checked
          : type === 'number' || type === 'range'
            ? e.value === ''
              ? null
              : +e.value
            : e.value;
      if (a === null && v !== null) return;
      s[key] = a;
      if (out) out.value = a;
      clearTimeout(timer);
      timer = setTimeout(draw, type === 'text' ? 220 : 65);
    };
    e.onchange = () => {
      if (!e.validity.valid || (v !== null && type === 'number' && !e.value)) e.value = s[key];
    };
    return e;
  }
  const choose = (k, l, o, v = Object.keys(o)[0]) => input(k, l, v, 'select', o),
    check = (k, l, v = true) => input(k, l, v, 'checkbox'),
    field = (k, l, v = null, min = -1e12, max = 1e12) =>
      input(k, l, v, 'number', { step: 'any', placeholder: 'Auto', min, max }),
    slider = (k, l, v, min, max, step = 1) => input(k, l, v, 'range', { min, max, step }),
    search = (k, l) => input(k, l, '', 'text', { placeholder: 'All' }),
    choices = (a) => Object.fromEntries(a.map((x) => [x, x])),
    unique = (a) => Array.from(new Set(a.filter((x) => x != null && x !== ''))).sort(d3.ascending);
  const axisFields = {
      before: 'Matched log₂ FC',
      after: 'Outside MG-9 log₂ FC',
      change: 'Change in log₂ FC',
      beforeP: 'Matched −log₁₀ P',
      afterP: 'Outside −log₁₀ P',
      beforeBH: 'Matched −log₁₀ BH',
      afterBH: 'Outside −log₁₀ BH',
      beforeCPM: 'Matched log CPM',
      afterCPM: 'Outside log CPM',
    },
    stateFields = {
      effect: 'Log₂ fold change',
      p: '−log₁₀ P',
      q: '−log₁₀ BH',
      cpm: 'Mean log CPM',
      mg: 'Mice with MG-9 signal',
      other: 'Mice with other signal',
    };
  function settings() {
    $('#options').replaceChildren();
    s = {};
    group('Selection', true);
    if (f === 6) {
      choose('contrast', 'Target vs WT 3 mo', { both: 'Both targets', WT21: 'WT 21 mo', FAD: '5xFAD' });
      choose('mode', 'Display', {
        scatter: 'Before vs outside MG-9',
        venn: 'Venn diagram',
        both: 'Scatter and Venn',
      });
      choose('status', 'Points and table', {
        all: 'All tested copies',
        retained: 'Retained · same sign',
        before: 'Before only',
        after: 'Outside only',
        reversed: 'Reversed hits',
        neither: 'Neither fit',
        initial: 'All initial hits',
        outside: 'All outside hits',
      });
      choose('dir', 'Direction of initial effect', { both: 'Both', up: 'Up', down: 'Down' });
    }
    if (f === 1) {
      choose('dir', 'RNA direction', { both: 'Any direction', down: 'Lower', up: 'Higher' });
      choose('region', 'Table region', {
        union: 'Full union',
        a: 'WT 21 mo only',
        b: '5xFAD only',
        ab: 'Shared',
        same: 'Same sign in both',
        opposite: 'Opposite signs',
      });
    }
    if ([2, 16].includes(f)) {
      choose('dir', 'Shared RNA direction', {
        down: 'Lower in both',
        up: 'Higher in both',
        both: 'Any direction',
        opposite: 'Opposite signs',
      });
      choose('rule', 'ATAC criterion', { high: 'Higher', low: 'Lower', non: 'Nondecreasing with signal' });
      field('gain', 'Minimum change (%)', 0, 0, 10000);
      check('base', 'Require positive WT 3 mo', false);
      field('peaks', 'Min. overlapping peaks', 1, 1);
    }
    if ([1, 2, 6, 7, 8, 10, 16].includes(f)) {
      choose('test', 'Significance measure', { P: 'Raw P', BH: 'BH FDR' }, f === 8 ? 'BH' : 'P');
      let mx = [2, 16].includes(f) ? 0.05 : f === 1 ? 0.1 : 1;
      field('p', 'Cutoff (<)', 0.05, 0, mx);
      field('fc', 'Min. |log₂ FC|', 0, 0);
      add(
        section,
        'small',
        mx < 1
          ? 'Maximum cutoff ' + mx + ' for this archived screen.'
          : 'BH values are from the complete fitted model. Filters do not refit tests.',
      );
      if ([8, 10].includes(f))
        choose('which', 'Points and table', {
          all: 'All copies',
          hit: 'Passing cutoff',
          up: 'Positive hits',
          down: 'Negative hits',
          ns: 'Below criteria',
        });
      if (f !== 7) {
        group('TE copies', false);
        search('find', 'Locus, subfamily or family');
        choose('class', 'TE class', { all: 'All classes', ...choices(unique(raw.map((x) => x.TE_class))) });
        choose('chr', 'Chromosome', {
          all: 'All chromosomes',
          ...choices(unique(raw.map((x) => x.chr)).sort((a, b) => a.localeCompare(b, 'en', { numeric: true }))),
        });
        choose('cluster', 'Figure C assignment', {
          all: 'All copies',
          ...choices(['C1', 'C2', 'C3', 'C4', 'C5']),
          none: 'Unassigned',
        });
        if ([6, 8, 10].includes(f)) {
          field('minMG', 'Min. mice in MG-9', 0, 0, 11);
          field('minOther', 'Min. other mice', 0, 0, 11);
        }
      }
    }
    if (f === 3)
      choose('bar', 'Screen counts', {
        nominal: 'Raw P < 0.05',
        up: 'Higher',
        down: 'Lower',
        BH05: 'BH < 0.05',
      });
    if (f === 4)
      choose('example', 'Example', {
        1: T.example_1_tracks[0].TE_locus.split(':').pop(),
        2: T.example_2_tracks[0].TE_locus.split(':').pop(),
      });
    if ([4, 5, 11, 12, 13, 14].includes(f)) {
      choose('cond', 'Condition', {
        all: 'All conditions',
        ...Object.fromEntries(groups.map((g, i) => [g, labels[i]])),
      });
      if (![13].includes(f)) choose('sex', 'Mouse sex', { all: 'Both', female: 'Female', male: 'Male' });
    }
    if (f === 5)
      choose('measure', 'Per mouse', {
        fraction_MG9: 'MG-9 (%)',
        MG9_n: 'MG-9 nuclei',
        matched_n: 'Matched nuclei',
        other_n: 'Other nuclei',
        all_n: 'All nuclei',
        paired_log2: 'Log₂ MG-9 / other',
        delta_on_removal_pct: 'Change on removal (%)',
      });
    if (f === 9) {
      search('sub', 'Subfamily');
      field('top', 'Rows', 10, 1, 50);
      choose('order', 'Sort by', {
        other_pct: 'Share in other nuclei',
        MG9_pct: 'Share in MG-9',
        delta_pp: 'Absolute difference',
        P: 'Smallest P',
      });
      slider('bins', 'Histogram bins', 28, 8, 80);
    }
    if (f === 11)
      choose('set', 'Removal set', {
        all_TE: 'All TEs',
        shared_down: 'Shared decreases',
        shared_up: 'Shared increases',
      });
    if (f === 12) choose('set', 'RNA set', choices(T.DE_sets.map((x) => x.set)));
    if (f === 13) {
      check('mouse', 'Show WT 21 mo F2');
      check('h3', 'Show H3K27ac');
      check('peak', 'Show both peak spans');
      check('summit', 'Mark peak 2 summit');
      field('hmax', 'H3K27ac max', null, 0.001);
    }
    if (f === 4 || f === 13) {
      check('shade', 'Shade TE body');
      check('area', 'Filled coverage');
      slider('stroke', 'Line width', 1.4, 0.4, 4, 0.2);
    }
    if (f === 14) {
      choose('prom', 'Promoters', {
        main: 'Lims1 and Ranbp2 · selected',
        all: 'All promoters',
        ...choices(unique(T.A01_ABC_all.map((r) => r.gene))),
      });
      choose('score', 'Peak metric', {
        ABC: 'ABC score',
        ATAC_only: 'ATAC-only score',
        ATAC_RPM: 'ATAC RPM',
        H3_mean: 'Mean H3K27ac',
        activity: 'Activity',
        C: 'Contact',
        product: 'Activity × contact',
      });
      field('cut', 'Outline at or above', 0.02, 0);
    }
    if (f === 15) {
      choose('chrom', 'Human chromosome', choices(['chr1', 'chr10', 'chr11']), 'chr10');
      choose('first', 'Reference', choices(['young', 'aged', 'ad']), 'aged');
      choose('second', 'Comparison', choices(['young', 'aged', 'ad']), 'ad');
      check('diff', 'Show difference');
      field('dmax', 'Difference limit', 0.25, 0.001);
    }
    if ([1, 2, 6, 16].includes(f)) {
      group('Venn diagram', f === 1);
      choose('counts', 'Region labels', {
        n: 'Counts',
        pct: 'Percent of union',
        both: 'Counts and percentages',
      });
      slider('gap', 'Separation', 1, 0.65, 1.35, 0.05);
      slider('radius', 'Circle size', 1, 0.7, 1.08, 0.02);
      slider('fill', 'Fill opacity', 0.25, 0.05, 0.9, 0.05);
      check('edges', 'Outlines');
      add(
        section,
        'small',
        'Circles are schematic. Changing their size or spacing leaves membership unchanged.',
      );
    }
    if ([2, 8, 14, 15].includes(f)) {
      group('Heatmap');
      field('lo', 'Color minimum', f === 15 ? 0.35 : 0);
      field('hi', 'Color maximum', f === 15 ? 2.25 : null);
      check('values', 'Cell values', f !== 15);
      check('flip', 'Transpose axes', false);
    }
    if (![1, 2, 15].includes(f)) {
      group('Axes and values');
      if (f === 6 || f === 8 || f === 10) {
        let obj = f === 6 ? axisFields : stateFields;
        choose('x', 'X variable', obj, f === 6 ? 'before' : 'effect');
        choose('y', 'Y variable', obj, f === 6 ? 'after' : f === 8 ? 'q' : 'p');
        check('swap', 'Swap X and Y', false);
        check('guides', 'Reference lines');
      }
      for (let a of [3, 5, 7, 11, 12].includes(f) ? ['x'] : f === 14 ? ['y'] : ['x', 'y']) {
        for (let side of ['min', 'max'])
          field(
            a + side,
            a.toUpperCase() + ' ' + side,
            f === 13 && a === 'x' ? (side === 'min' ? 58322300 : 58325400) : null,
          );
        input(a + 'title', a.toUpperCase() + ' label', '', 'text', { placeholder: 'Automatic' });
      }
      slider('ticks', 'Tick density', 5, 2, 10);
      check('grid', 'Grid lines', false);
      check('numbers', 'Value labels', [3, 7].includes(f));
      slider('precision', 'Decimals', f === 14 ? 4 : 2, 0, 6);
      add(
        section,
        'small',
        'Ranges apply to continuous axes. In multi-panel views with different units, they apply to the primary chart. Clear limits for automatic scales.',
      );
    }
    group('Colors', false);
    let colors = {
      blue: ['WT 3 mo', '#3277ad'],
      age: ['WT 21 mo', '#008579'],
      fad: ['5xFAD', '#d95f2a'],
      muted: ['Other / background', '#acbeca'],
      gold: ['Before only', '#c58721'],
      purple: ['Outside only', '#7357ac'],
      red: ['Reversal / positive', '#cb3959'],
      low: ['Heatmap low', '#eef5f5'],
      high: ['Heatmap high', '#006f71'],
      paper: ['Background', '#ffffff'],
      text: ['Labels and axes', ink],
    };
    if (f === 1 || f === 2 || f === 16) {
      colors.age[0] = f === 16 ? 'Peak overlap' : 'WT 21 mo';
      colors.fad[0] = f === 16 ? 'Both targets' : '5xFAD';
    }
    if (f === 6) {
      colors.age[0] = 'Retained · WT 21';
      colors.fad[0] = 'Retained · 5xFAD';
      colors.blue[0] = 'Venn · before';
    }
    if (f === 15) {
      colors.low[1] = '#58b9f1';
      colors.high[1] = '#be2925';
      colors.age = ['Lower difference', '#69b16f'];
      colors.purple = ['Higher difference', '#b53baa'];
    }
    if ([8, 10].includes(f)) {
      colors.blue[0] = 'Negative hits';
      colors.red[0] = 'Positive hits';
    }
    if ([8, 11, 12].includes(f)) {
      colors.purple[0] = 'MG-9';
      colors.muted[0] = 'Other nuclei / NS';
    }
    if (f === 13) {
      colors.purple[0] = 'H3K27ac';
      colors.gold[0] = 'WT 21 mo F2';
    }
    const palettes = [
      '',
      'age fad',
      'age fad low high',
      'age fad',
      'blue age fad red',
      'blue age fad',
      'age fad muted gold purple red blue',
      'blue age fad',
      'red blue muted low high',
      'blue age fad muted red',
      'blue age fad muted red',
      'blue age fad muted purple',
      'blue age fad muted purple',
      'blue age fad purple gold red',
      'blue age fad low high',
      'low high age purple',
      'age fad red muted',
    ];
    if (f === 9) colors.red[0] = 'Observed distance';
    if (f === 16) colors.red[0] = 'Both criteria';
    if (f === 4 || f === 13) colors.red[0] = 'TE body';
    if (f === 8) colors.muted[0] = 'Below criteria';
    for (let [k, [l, v]] of Object.entries(colors)) {
      s[k] = v;
      if ([...palettes[f].split(' '), 'paper', 'text'].includes(k)) input(k, l, v, 'color');
    }

    if ([2, 15].includes(f)) slider('precision', 'Decimals', f === 2 ? 0 : 2, 0, 4);
    let hasDots = [4, 6, 8, 9, 10, 11, 12, 14, 16].includes(f);
    group(hasDots ? 'Size and dots' : 'Size');
    slider('width', 'Width (%)', 100, 65, 155, 5);
    slider('height', 'Height (%)', 100, 75, 155, 5);
    slider('font', 'Font size', 12, 9, 16);
    if (hasDots) {
      slider('dot', 'Dot radius', [6, 8, 10].includes(f) ? 1.6 : 4, 0.4, 8, 0.2);
      slider('opacity', 'Dot opacity', 0.72, 0.1, 1, 0.02);
      choose('shape', 'Point symbol', {
        circle: 'Circle',
        square: 'Square',
        diamond: 'Diamond',
        triangle: 'Triangle',
      });
      check('hollow', 'Open symbols', false);
    }
  }
  function save(blob, name) {
    const a = add(document.body, 'a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    setTimeout(() => {
      URL.revokeObjectURL(a.href);
      a.remove();
    }, 3000);
  }
  const slug = (a) => 'MG9_' + seq(f) + '_' + a.replace(/[^a-zA-Z0-9]+/g, '_').slice(0, 60);
  function button(el, label, callback) {
    const b = add(el, 'button', label);
    b.onclick = callback;
    return b;
  }
  function download(el, label, rows, name) {
    let b = button(el, label, () =>
      save(new Blob([d3.tsvFormat(rows) + '\n'], { type: 'text/tab-separated-values' }), slug(name) + '.tsv'),
    );
    b.disabled = !rows.length;
    return b;
  }
  function table(rows, title = 'Selected data') {
    let det = add($('#charts'), 'details', null, 'table');
    add(det, 'summary', title + ' · ' + num(rows.length) + ' rows');
    if (!rows.length) return det;
    let bar = add(det, 'div', null, 'buttons');
    download(bar, 'Download TSV', rows, title);
    add(bar, 'small', 'Preview of the first 25 rows. The download includes every selected row.');
    let t = add(add(det, 'div', null, 'scroll'), 'table'),
      head = add(t, 'tr'),
      ks = Object.keys(rows[0]);
    for (let k of ks) add(head, 'th', k);
    for (let row of rows.slice(0, 25)) {
      let tr = add(t, 'tr');
      for (let k of ks) add(tr, 'td', val(row[k]));
    }
    return det;
  }
  function metric(a, b, c, color) {
    let el = add($('#result'), 'div', null, 'metric');
    el.style.setProperty('--accent', color);
    add(el, 'b', a);
    add(el, 'strong', b);
    add(el, 'span', c);
  }
  function legend(pairs) {
    let row = add($('#charts'), 'div', null, 'legend');
    for (const [a, b] of pairs) {
      let sp = add(row, 'span');
      add(sp, 'i').style.background = b;
      sp.append(a);
    }
  }
  function empty() {
    add($('#charts'), 'div', 'No rows match these filters. Broaden the selection or reset the figure.', 'none');
  }
  function tip(event, text) {
    const t = $('#tip');
    t.hidden = !text;
    if (!text) return;
    t.textContent = text;
    t.style.left = Math.max(4, Math.min(innerWidth - t.offsetWidth - 8, event.clientX + 12)) + 'px';
    t.style.top = Math.max(4, Math.min(innerHeight - t.offsetHeight - 8, event.clientY + 12)) + 'px';
  }
  function hover(a, text) {
    return a.on('pointermove', (ev) => tip(ev, text)).on('pointerleave', () => tip(null));
  }
  function label(g, x, y, text, anchor = 'middle', size = s.font, c = s.text, bold = false) {
    return g
      .append('text')
      .attr('x', x)
      .attr('y', y)
      .attr('text-anchor', anchor)
      .attr('font-size', size)
      .attr('font-weight', bold ? 650 : 400)
      .attr('fill', c)
      .text(text);
  }
  function line(g, x, y, X, Y, color = '#d1dce0', dash = '', w = 1) {
    return g
      .append('line')
      .attr('x1', x)
      .attr('x2', X)
      .attr('y1', y)
      .attr('y2', Y)
      .attr('stroke', color)
      .attr('stroke-width', w)
      .attr('stroke-dasharray', dash);
  }
  function rect(g, x, y, w, h, c) {
    return g
      .append('rect')
      .attr('x', x)
      .attr('y', y)
      .attr('width', Math.max(0, w))
      .attr('height', Math.max(0, h))
      .attr('fill', c);
  }
  async function exportImage(chart, ext, b) {
    b.disabled = true;
    try {
      const { svg, W, H, name, vector } = chart,
        n = svg.node().cloneNode(true);
      n.removeAttribute('style');
      n.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
      n.querySelector('.svg-title')?.removeAttribute('class');
      const newWidth = W * chart.scale;
      n.setAttribute('width', newWidth);
      n.setAttribute('height', H * chart.scale);

      if (ext === 'svg' && vector) vector(n);
      const blob = new Blob([new XMLSerializer().serializeToString(n)], { type: 'image/svg+xml;charset=utf-8' });
      if (ext === 'svg') return save(blob, slug(name) + '.svg');
      const src = URL.createObjectURL(blob),
        im = new Image();
      im.src = src;
      await im.decode();
      const cn = document.createElement('canvas'),
        ratio = Math.min(4, 7500 / Math.max(W, H));
      cn.width = W * ratio * chart.scale;
      cn.height = H * ratio * chart.scale;
      cn.getContext('2d').drawImage(im, 0, 0, cn.width, cn.height);
      URL.revokeObjectURL(src);
      if (ext === 'png') save(await new Promise((ok) => cn.toBlob(ok)), slug(name) + '.png');
      else {
        const pdf = new jspdf.jsPDF({
          unit: 'pt',
          orientation: W > H ? 'l' : 'p',
          format: [W * chart.scale, H * chart.scale],
          compress: true,
        });
        pdf.addImage(
          cn.toDataURL('image/png'),
          'PNG',
          0,
          0,
          W * chart.scale,
          H * chart.scale,
          undefined,
          'FAST',
        );
        pdf.save(slug(name) + '.pdf');
      }
    } catch (e) {
      $('#notice').textContent = 'Export failed. ' + e.message;
    } finally {
      b.disabled = false;
    }
  }
  function panel(name, caption = '', rows = [], base = 530, height = 400, full = false) {
    const el = add($('#charts'), 'section', null, 'panel' + (full ? ' full' : '')),
      bar = add(el, 'div', null, 'top');
    add(bar, 'h2', name);
    const tools = add(bar, 'div', null, 'actions'),
      box = add(el, 'div', null, 'graphic'),
      W = base,
      H = Math.round((height * s.height) / 100) + 32;
    const svg = d3
      .select(box)
      .append('svg')
      .attr('viewBox', '0 0 ' + W + ' ' + H)
      .attr('width', W)
      .attr('height', H)
      .attr('role', 'img')
      .attr('aria-label', name)
      .attr('font-family', 'Arial, sans-serif')
      .attr('color', s.text);
    svg.node().style.width = s.width + '%';
    svg.node().style.maxWidth = s.width + '%';
    svg.node().style.height = 'auto';
    rect(svg, 0, 0, W, H, s.paper);
    label(svg, 14, 20, name, 'start', s.font + 2, s.text, true).attr('class', 'svg-title');
    let obj = { el, svg, W, H, name, box, scale: s.width / 100 };
    for (const ext of ['svg', 'pdf', 'png'])
      button(tools, ext.toUpperCase(), (e) => exportImage(obj, ext, e.currentTarget));
    if (rows.length) download(tools, 'TSV', rows, name);
    if (caption) add(el, 'div', caption, 'caption');
    return obj;
  }
  function fmt(v) {
    return d3.format(',.' + (s.precision ?? 2) + '~f')(v);
  }
  function extent(a, vals, primary = true, zero = true, def = null) {
    let [l, h] = def || d3.extent(vals.filter(Number.isFinite));
    if (!isFinite(l)) {
      l = -1;
      h = 1;
    }
    if (zero) {
      l = Math.min(0, l);
      h = Math.max(0, h);
    }
    if (h === l) h = l + 1;
    let pad = (h - l) * 0.07;
    if (!def) {
      if (!zero || l < 0) l -= pad;
      if (!zero || h > 0) h += pad;
    }
    if (primary) {
      l = s[a + 'min'] ?? l;
      h = s[a + 'max'] ?? h;
    }
    if (l >= h) throw Error('Set the ' + a.toUpperCase() + ' maximum above its minimum.');
    return [l, h];
  }
  function axes(ch, dx, dy, xname, yname, opt = {}) {
    const { svg: g, W, H } = ch,
      L = opt.L || 70,
      R = W - 20,
      U = opt.U || 42,
      B = H - (opt.B || 63),
      x = d3.scaleLinear(dx, [L, R]),
      y = d3.scaleLinear(dy, [B, U]),
      id = 'clip' + uid++;
    if (s.grid) {
      for (const i of x.ticks(s.ticks)) line(g, x(i), U, x(i), B, '#e6edef');
      for (const i of y.ticks(s.ticks)) line(g, L, y(i), R, y(i), '#e6edef');
    }
    const bottom = d3.axisBottom(x).ticks(s.ticks).tickSizeOuter(0);
    if (opt.tick) bottom.tickFormat(opt.tick);
    if (opt.values) bottom.tickValues(opt.values);
    let a = g
        .append('g')
        .attr('transform', 'translate(0,' + B + ')')
        .call(bottom),
      b = g
        .append('g')
        .attr('transform', 'translate(' + L + ',0)')
        .call(d3.axisLeft(y).ticks(s.ticks).tickSizeOuter(0));
    for (const k of [a, b])
      k.attr('font-family', 'Arial,sans-serif')
        .attr('font-size', s.font - 1)
        .attr('color', s.text);
    if (opt.angle)
      a.selectAll('text')
        .attr('text-anchor', 'end')
        .attr('transform', 'rotate(-35)')
        .attr('dx', -5)
        .attr('dy', 5);
    label(g, (L + R) / 2, H - 10, (opt.primary !== false && s.xtitle) || xname);
    label(g, 0, 0, (opt.primary !== false && s.ytitle) || yname).attr(
      'transform',
      'translate(16,' + (B + U) / 2 + ') rotate(-90)',
    );
    rect(g.append('defs').append('clipPath').attr('id', id), L, U, R - L, B - U, 'white');
    const layer = g.append('g').attr('clip-path', 'url(#' + id + ')');
    return { x, y, L, R, U, B, layer };
  }
  function pathDot(x, y, r, shape) {
    let p = 'M' + x.toFixed(2) + ' ' + y.toFixed(2);
    return (
      p +
      (shape === 'circle'
        ? 'm-' + r + ' 0a' + r + ' ' + r + ' 0 1 0 ' + 2 * r + ' 0a' + r + ' ' + r + ' 0 1 0 -' + 2 * r + ' 0'
        : shape === 'square'
          ? 'm-' + r + ' -' + r + 'h' + 2 * r + 'v' + 2 * r + 'h-' + 2 * r + 'z'
          : shape === 'diamond'
            ? 'm0 -' + r + 'l' + r + ' ' + r + ' -' + r + ' ' + r + ' -' + r + ' -' + r + 'z'
            : 'm0 -' + r + 'l' + r + ' ' + 2 * r + 'h-' + 2 * r + 'z')
    );
  }
  function dot(layer, x, y, color, text) {
    const a = layer
      .append('path')
      .attr('d', pathDot(x, y, s.dot, s.shape))
      .attr('fill', s.hollow ? 'none' : color)
      .attr('stroke', color)
      .attr('stroke-width', s.hollow ? 1.1 : 0.25)
      .attr('opacity', s.opacity);
    hover(a, text);
    return a;
  }
  function cloud(ch, a, points) {
    const { x, y, L, R, B, U, layer } = a,
      r = s.dot,
      shape = s.shape,
      hollow = s.hollow;
    let pts = points
      .map((p) => ({ ...p, px: x(p.x), py: y(p.y) }))
      .filter((p) => p.px >= L && p.px <= R && p.py >= U && p.py <= B);
    const cn = document.createElement('canvas');
    cn.width = ch.W * 3;
    cn.height = ch.H * 3;
    const ctx = cn.getContext('2d');
    ctx.scale(3, 3);
    const shapePath = new Path2D(pathDot(0, 0, r, shape));
    for (let p of pts) {
      ctx.setTransform(3, 0, 0, 3, 3 * p.px, 3 * p.py);
      ctx.fillStyle = ctx.strokeStyle = p.c;
      ctx.globalAlpha = p.alpha;
      hollow ? ctx.stroke(shapePath) : ctx.fill(shapePath);
    }
    layer
      .append('image')
      .attr('class', 'points')
      .attr('width', ch.W)
      .attr('height', ch.H)
      .attr('href', cn.toDataURL());
    ch.vector = (node) => {
      let img = node.querySelector('image.points'),
        gr = d3.select(img.parentNode).insert('g', 'image.points');
      img.remove();
      for (let [c, ps] of d3.group(pts, (p) => p.c + ':' + p.alpha)) {
        for (let i = 0; i < ps.length; i += 400)
          gr.append('path')
            .attr(
              'd',
              ps
                .slice(i, i + 400)
                .map((p) => pathDot(p.px, p.py, r, shape))
                .join(''),
            )
            .attr('opacity', ps[0].alpha)
            .attr('fill', hollow ? 'none' : ps[0].c)
            .attr('stroke', hollow ? ps[0].c : 'none');
      }
    };
    if (s.numbers)
      for (let p of pts
        .filter((p) => p.c !== s.muted)
        .sort((a, b) => Math.abs(b.y) - Math.abs(a.y))
        .slice(0, 6))
        label(layer, Math.min(R - 26, Math.max(L + 26, p.px)), p.py - 5, fmt(p.y), 'middle', s.font - 2);
    const tree = d3.quadtree(
      pts,
      (p) => p.px,
      (p) => p.py,
    );
    rect(layer, L, U, R - L, B - U, 'transparent')
      .on('pointermove', (ev) => {
        let [u, v] = d3.pointer(ev, ch.svg.node()),
          p = tree.find(u, v, 11);
        tip(ev, p ? p.label + '\nX  ' + val(p.x) + '   ·   Y  ' + val(p.y) : '');
      })
      .on('pointerleave', () => tip(null));
    if (pts.length < points.length)
      add(ch.el, 'small', num(points.length - pts.length) + ' points outside the current axes.');
  }
  function scatter(title, rows, points, xlab, ylab, caption, identity = false, domain = null, cut = null) {
    const ch = panel(title, caption, rows, 530, 465),
      dx = extent(
        'x',
        points.map((p) => p.x),
        true,
        true,
        domain,
      ),
      dy = extent(
        'y',
        points.map((p) => p.y),
        true,
        true,
        domain,
      ),
      a = axes(ch, dx, dy, xlab, ylab, { U: 60 }),
      { layer: g, L, R, U, B, x, y } = a;
    if (s.guides !== false) {
      line(g, x(0), U, x(0), B);
      line(g, L, y(0), R, y(0));
      if (identity) line(g, L, y(dx[0]), R, y(dx[1]), s.text, '4 4', 1.2);
      if (cut != null) line(g, L, y(cut), R, y(cut), s.text, '4 3');
    }
    cloud(ch, a, points);
    if (f === 6 || f === 8 || f === 10 || f === 16) {
      const col = title.startsWith('WT') ? s.age : s.fad;
      let legendData =
        f === 16
          ? [
              [s.red, 'Both'],
              [s.age, 'Peak only'],
              [s.fad, 'Coverage only'],
              [s.muted, 'Neither'],
            ]
          : f === 6
            ? [
                [col, 'Retained'],
                [s.gold, 'Before only'],
                [s.purple, 'Outside only'],
                [s.red, 'Reversed'],
                [s.muted, 'Neither'],
              ]
            : [
                [s.red, 'Positive'],
                [s.blue, 'Negative'],
                [s.muted, 'Below criteria'],
              ];
      for (let i = 0; i < legendData.length; i++) {
        let X = 17 + i * 96;
        rect(ch.svg, X, 35, 8, 8, legendData[i][0]);
        label(ch.svg, X + 11, 43, legendData[i][1], 'start', Math.min(11, s.font));
      }
    }
    label(
      ch.svg,
      510,
      20,
      (f === 16 ? '' : threshold() + '   ·   ') + num(points.length) + ' copies',
      'end',
      Math.min(s.font - 1, 11),
    );
  }
  function venn(name, rows, la, lb, ca, cb, caption) {
    let member = (r) => (r.left_hit ? (r.right_hit ? 'ab' : 'a') : r.right_hit ? 'b' : 'none'),
      counts = ['a', 'ab', 'b', 'none'].map((k) => rows.filter((r) => member(r) === k)),
      [a, ab, b, out] = counts.map((x) => x.length),
      total = a + ab + b;
    const ch = panel(name, caption, rows, 530, 310),
      g = ch.svg,
      y = (ch.H + 24) / 2,
      r = Math.min(117, (ch.H - 101) / 2) * s.radius,
      z = 265,
      d = r * 0.6 * s.gap;
    for (let [u, c, l, n] of [
      [z - d, ca, la, a + ab],
      [z + d, cb, lb, b + ab],
    ]) {
      g.append('circle')
        .attr('cx', u)
        .attr('cy', y)
        .attr('r', r)
        .attr('fill', c)
        .attr('fill-opacity', s.fill)
        .attr('stroke', s.edges ? c : 'none')
        .attr('stroke-width', 1.7);
      label(g, u < z ? 132 : 398, 46, l + '  ·  ' + num(n), 'middle', s.font + 1, c, true);
    }
    for (let [j, n] of [a, ab, b].entries()) {
      let x = z + (j - 1) * r;
      label(g, x, y + 5, s.counts === 'pct' ? pct(n, total) : num(n), 'middle', s.font + 5, s.text, true);
      if (s.counts === 'both') label(g, x, y + 25, pct(n, total));
    }
    label(
      g,
      z,
      ch.H - 9,
      'Union  ' + num(total) + (out ? '     ·     Neither  ' + num(out) : ''),
      'middle',
      s.font - 1,
    );
    if (f === 1) {
      ch.el.classList.add('full');
      ch.box.style.maxWidth = '740px';
      ch.box.style.margin = '0 auto';
    }
    let bar = add(ch.el, 'div', null, 'buttons');
    for (let j of [0, 1, 2, 3]) {
      if (j === 3 && !out) continue;
      let title = [la + ' only', 'Shared', lb + ' only', 'Neither'][j];
      download(bar, title + ' · ' + num(counts[j].length), counts[j], name + ' ' + title);
    }
  }
  function heat(title, rows, xs, ys, fn, caption, opt = {}) {
    let X = s.flip ? ys : xs,
      Y = s.flip ? xs : ys,
      w = opt.w || (s.flip && f === 8 ? 965 : 535),
      h = Math.max(255, Y.length * (opt.step || 35) + 115),
      ch = panel(title, caption, rows, w, h, opt.full),
      g = ch.svg,
      l = opt.left || 108,
      t = opt.top || 80,
      cw = (w - l - 15) / X.length,
      rh = (ch.H - t - 60) / Y.length,
      values = ys.flatMap((a) => xs.map((b) => fn(b, a))),
      lo = opt.lo ?? s.lo ?? 0,
      hi = opt.hi ?? s.hi ?? (d3.max(values) || 1);
    if (hi <= lo) throw Error('Set the heatmap maximum above the minimum.');
    let col =
      opt.mid !== undefined
        ? d3.scaleLinear([lo, opt.mid, hi], [opt.low || s.low, '#ffffff', opt.high || s.high]).clamp(true)
        : d3.scaleLinear([lo, hi], [s.low, s.high]).clamp(true);
    X.forEach((v, i) => {
      let e = label(g, l + (i + 0.5) * cw, t - 9, opt.slim && i % 5 !== 0 ? '' : v, 'middle', s.font - 1);
      if (String(v).length > cw / 6 && !opt.slim)
        e.attr('transform', 'rotate(-32 ' + (l + (i + 0.5) * cw) + ' ' + (t - 9) + ')').attr(
          'text-anchor',
          'start',
        );
    });
    Y.forEach((u, j) => {
      label(g, l - 7, t + (j + 0.5) * rh + 4, opt.slim && j % 5 !== 0 ? '' : u, 'end', s.font - 1);
      X.forEach((v, i) => {
        let a = s.flip ? fn(u, v) : fn(v, u),
          c = a == null ? '#e1e4e6' : col(a),
          x = l + cw * i,
          y = t + rh * j;
        let wrap = g.append('g');
        rect(wrap, x, y, cw, rh, c)
          .attr('stroke', opt.outline != null && a >= opt.outline ? s.text : opt.slim ? 'none' : s.paper)
          .attr('stroke-width', 1.5);
        if (s.values)
          label(
            wrap,
            x + cw / 2,
            y + rh / 2 + 4,
            a == null ? '—' : fmt(a),
            'middle',
            opt.slim ? Math.min(7, cw / (String(fmt(a)).length * 0.59)) : Math.min(s.font, cw / 5.5),
            d3.lab(c).l < 52 ? '#fff' : ink,
          );
        hover(wrap, u + '  ·  ' + v + '\n' + val(a));
      });
    });
    for (let i = 0; i < 128; i++)
      rect(
        g,
        l + (i * (w - l - 16)) / 128,
        ch.H - 37,
        (w - l - 16) / 128 + 0.3,
        9,
        col(lo + (i * (hi - lo)) / 127),
      );
    for (let d of [0, 0.5, 1])
      label(
        g,
        l + d * (w - l - 16),
        ch.H - 12,
        fmt(lo + (hi - lo) * d),
        d === 0 ? 'start' : d === 1 ? 'end' : 'middle',
        s.font - 1,
      );
  }
  const pass = (p, x) => Number.isFinite(p) && p < s.p && Math.abs(x) >= s.fc,
    neg = (p) => -Math.log10(Math.max(1e-300, p)),
    threshold = () => s.test + ' < ' + s.p + (s.fc ? ' · |log₂ FC| ≥ ' + s.fc : ''),
    cc = () => [s.blue, s.age, s.fad],
    index = (m) => groups.findIndex((k) => m.startsWith(k)),
    color = (m) => cc()[index(m)] || s.muted,
    short = (m) =>
      m
        .replace('WT_3mo_', 'WT3 ')
        .replace('WT_21mo_', 'WT21 ')
        .replace('5xFAD_3mo_', 'FAD ')
        .replace('female_', 'F')
        .replace('male_', 'M')
        .replace('R', ''),
    accept = (m) =>
      (!s.sex || s.sex === 'all' || m.includes('_' + s.sex + '_')) &&
      (!s.cond || s.cond === 'all' || m.startsWith(s.cond));
  function selectRows() {
    const q = s.find.trim().toLowerCase();
    return raw.filter(
      (r) =>
        (s.class === 'all' || r.TE_class === s.class) &&
        (s.chr === 'all' || r.chr === s.chr) &&
        (s.cluster === 'all' || (r.cluster || r.Figure_C_cluster || 'none') === s.cluster) &&
        (!s.minMG || r.MG9_n_mice >= s.minMG) &&
        (!s.minOther || r.other_n_mice >= s.minOther) &&
        (!q || [r.TE_locus, r.TE_family, r.TE_subfamily].join(' ').toLowerCase().includes(q)),
    );
  }
  // Average ranks across tied observations before calculating Pearson correlation.
  function spearman(rows, key1, key2) {
    if (rows.length < 2) return '—';
    function ranks(k) {
      const order = rows.map((r, i) => i).sort((a, b) => rows[a][k] - rows[b][k]);
      const scores = new Float64Array(rows.length);
      for (let i = 0, j; i < order.length; i = j) {
        j = i + 1;
        while (j < order.length && rows[order[j]][k] === rows[order[i]][k]) j++;
        for (let b = i; b < j; b++) scores[order[b]] = (i + j - rows.length) / 2;
      }
      return scores;
    }
    const a = ranks(key1),
      b = ranks(key2);
    let xx = 0,
      yy = 0,
      xy = 0;
    for (let j = 0; j < a.length; j++) {
      xx += a[j] ** 2;
      yy += b[j] ** 2;
      xy += a[j] * b[j];
    }
    return xx && yy ? (xy / Math.sqrt(xx * yy)).toFixed(3) : '—';
  }
  function persistence() {
    const data = selectRows(),
      map = {
        retained: 'Retained',
        before: 'Before only',
        after: 'Outside only',
        reversed: 'Reversed',
        neither: 'Neither',
      };
    let dirs = { up: 'Up', down: 'Down', both: 'All directions' };
    let all = data.filter(
      (r) =>
        s.dir === 'both' ||
        ['WT21', 'FAD'].some((k) => r['before_' + k + '_logFC'] * (s.dir === 'up' ? 1 : -1) > 0),
    );
    const which = s.contrast === 'both' ? ['WT21', 'FAD'] : [s.contrast],
      results = [];
    for (const k of which) {
      let col = k === 'WT21' ? s.age : s.fad,
        lab = k === 'WT21' ? 'WT 21 mo' : '5xFAD',
        ka = 'before_' + k + '_',
        kb = 'after_' + k + '_',
        field = s.test === 'P' ? 'PValue' : 'BH';
      let before = 0,
        after = 0,
        ret = 0,
        rev = 0,
        sameDir = 0,
        rows = [],
        sel = [],
        points = [],
        colors = { retained: col, before: s.gold, after: s.purple, reversed: s.red, neither: s.muted };
      for (const r of all) {
        const x = r[ka + 'logFC'],
          y = r[kb + 'logFC'];
        if (s.dir !== 'both' && x * (s.dir === 'up' ? 1 : -1) <= 0) continue;
        const left = pass(r[ka + field], x),
          right = pass(r[kb + field], y),
          cat =
            left && right
              ? x * y > 0
                ? 'retained'
                : 'reversed'
              : left
                ? 'before'
                : right
                  ? 'after'
                  : 'neither';
        sameDir += +(left && x * y > 0);
        before += +left;
        after += +right;
        ret += +(cat === 'retained');
        rev += +(cat === 'reversed');
        const u = {
          TE_locus: r.TE_locus,
          contrast: k,
          status: cat,
          left_hit: left,
          right_hit: right,
          logFC_change: y - x,
          threshold: threshold(),
          ...r,
        };
        rows.push(u);
        if (
          !(
            s.status === 'all' ||
            s.status === cat ||
            (s.status === 'initial' && left) ||
            (s.status === 'outside' && right)
          )
        )
          continue;
        sel.push(u);
        if (s.mode !== 'venn') {
          const vars = {
            before: x,
            after: y,
            change: y - x,
            beforeP: neg(r[ka + 'PValue']),
            afterP: neg(r[kb + 'PValue']),
            beforeBH: neg(r[ka + 'BH']),
            afterBH: neg(r[kb + 'BH']),
            beforeCPM: r[ka + 'logCPM'],
            afterCPM: r[kb + 'logCPM'],
          };
          let px = vars[s.x],
            py = vars[s.y];
          points.push({
            x: s.swap ? py : px,
            y: s.swap ? px : py,
            c: colors[cat],
            alpha: s.opacity * (cat === 'neither' ? 0.29 : 1),
            rank: cat === 'neither' ? 0 : cat === 'retained' ? 2 : 1,
            label:
              r.TE_locus +
              '\n' +
              map[cat] +
              '  ·  ' +
              lab +
              '\nBefore  ' +
              val(x) +
              '   ' +
              s.test +
              ' ' +
              val(r[ka + field]) +
              '\nOutside  ' +
              val(y) +
              '   ' +
              s.test +
              ' ' +
              val(r[kb + field]),
          });
        }
      }
      metric(
        pct(ret, before),
        lab + ' vs WT 3 mo',
        num(ret) + ' of ' + num(before) + ' initial hits retained · ' + num(after) + ' outside hits',
        col,
      );
      let shifts = rows.filter((v) => v.left_hit).map((v) => Math.abs(v.logFC_change));
      let card = $('#result').lastElementChild;
      add(
        card,
        'small',
        before
          ? num(sameDir) + ' kept their sign · median |Δ log₂ FC| ' + d3.median(shifts).toFixed(3)
          : 'No initial hits at this cutoff.',
      );

      let rho = spearman(rows, ka + 'logFC', kb + 'logFC');
      let title = lab + ' vs WT 3 mo',
        cap =
          threshold() +
          ' · ' +
          dirs[s.dir] +
          ' · ' +
          num(rows.length) +
          ' eligible copies. Spearman ρ = ' +
          rho +
          ' for the two log₂ FCs across eligible copies. ' +
          num(rev) +
          ' reversed hits.';
      if (s.mode !== 'venn') {
        points.sort((a, b) => a.rank - b.rank);
        const same = [s.x, s.y].every((x) => ['before', 'after'].includes(x));
        const lim = same
          ? Math.max(5.35, d3.max(points, (d) => Math.max(Math.abs(d.x), Math.abs(d.y))) || 0)
          : null;
        scatter(
          title,
          sel,
          points,
          axisFields[s.swap ? s.y : s.x],
          axisFields[s.swap ? s.x : s.y],
          cap,
          same,
          same ? [-lim, lim] : null,
        );
        if (
          s.status === 'all' &&
          s.x === 'before' &&
          s.y === 'after' &&
          !s.swap &&
          ['xmin', 'xmax', 'ymin', 'ymax'].every((k) => s[k] === null)
        ) {
          let root = d3.select($('#charts').lastElementChild.querySelector('svg'));
          label(root, 80, 81, 'ρ = ' + rho, 'start', s.font, s.text, true);
          label(root, 80, 99, num(ret) + ' / ' + num(before) + ' retained', 'start', s.font - 1);
        }
      }
      results.push({ rows, sel, title, cap, col });
    }
    if (s.mode !== 'scatter')
      for (let obj of results)
        venn(
          obj.title + ' · hits',
          obj.rows,
          'Before',
          'Outside MG-9',
          s.blue,
          obj.col,
          obj.cap + ' Shared includes reversed hits.',
        );
    for (let obj of results) {
      let entry = table(obj.sel, obj.title + ' · selected copies');
      let retained = obj.rows.filter((r) => r.status === 'retained');
      let actions = add(entry, 'div', null, 'buttons');
      download(actions, 'Retained · ' + num(retained.length), retained, obj.title + ' retained');
      for (let sign of [1, -1]) {
        let part = retained.filter((r) => sign * r['before_' + r.contrast + '_logFC'] > 0),
          k = sign === 1 ? 'up' : 'down';
        download(actions, 'Retained ' + k + ' · ' + num(part.length), part, obj.title + ' retained ' + k);
      }
      entry.querySelector('.scroll')?.before(actions);
    }
  }
  function original() {
    let data = selectRows(),
      dir = (x) => s.dir === 'both' || (s.dir === 'up' ? x > 0 : x < 0),
      rows = [];
    for (let r of data) {
      let a = pass(r['age' + s.test], r.ageFC) && dir(r.ageFC),
        b = pass(r['fad' + s.test], r.fadFC) && dir(r.fadFC);
      if (a || b)
        rows.push({
          ...r,
          left_hit: a,
          right_hit: b,
          threshold: threshold(),
          region: a && b ? 'ab' : a ? 'a' : 'b',
        });
    }
    let ab = rows.filter((r) => r.region === 'ab'),
      down = ab.filter((r) => r.ageFC < 0 && r.fadFC < 0).length,
      up = ab.filter((r) => r.ageFC > 0 && r.fadFC > 0).length;
    metric(
      num(ab.length),
      'Shared RNA hits',
      num(down) + ' lower · ' + num(up) + ' higher · ' + num(ab.length - down - up) + ' opposite',
      s.age,
    );
    venn(
      'RNA hits vs WT 3 mo',
      rows,
      'WT 21 mo',
      '5xFAD',
      s.age,
      s.fad,
      threshold() + ' · ' + num(rows.length) + ' distinct copies. Percentages use the union.',
    );
    let pick = rows.filter(
      (r) =>
        s.region === 'union' ||
        s.region === r.region ||
        (r.region === 'ab' &&
          ((s.region === 'opposite' && r.ageFC * r.fadFC < 0) ||
            (s.region === 'same' && r.ageFC * r.fadFC > 0))),
    );
    table(pick, 'RNA region ' + s.region);
  }
  const coverage = (r) => groups.map((g) => r[g + '_ATAC_relative_coverage']);
  function overlap() {
    let rows = selectRows()
      .filter((r) =>
        ['WT21', '5xFAD'].every((k) => {
          let a = r[k + '_RNA_logFC'];
          return (
            pass(r[k + '_RNA_' + (s.test === 'P' ? 'PValue' : 'padj')], a) &&
            (s.dir === 'both' ||
              (s.dir === 'opposite' && r.WT21_RNA_logFC * r['5xFAD_RNA_logFC'] < 0) ||
              (s.dir === 'down' && a < 0) ||
              (s.dir === 'up' && a > 0))
          );
        }),
      )
      .map((r) => {
        let [w, x, y] = coverage(r),
          higher = (v) =>
            s.rule === 'low'
              ? v < w * (1 - s.gain / 100)
              : s.rule === 'non'
                ? v >= w * (1 + s.gain / 100) && (x > 0 || y > 0)
                : v > w * (1 + s.gain / 100),
          a = higher(x),
          b = higher(y),
          p = r.n_peaks >= s.peaks;
        return {
          ...r,
          left_hit: f === 2 ? a : p,
          right_hit: f === 2 ? b : a && b,
          baseline_positive: w > 0,
          WT21_delta: Math.log2(1 + x) - Math.log2(1 + w),
          FAD_delta: Math.log2(1 + y) - Math.log2(1 + w),
          atac_rule: s.rule,
          percent_min: s.gain,
          min_peaks: s.peaks,
          threshold: threshold(),
        };
      })
      .filter((r) => !s.base || r.baseline_positive);
    let hits = rows.filter((r) => r.left_hit && r.right_hit),
      rule = { high: 'Higher', low: 'Lower', non: 'Nondecreasing' }[s.rule];
    metric(
      num(hits.length) + ' / ' + num(rows.length),
      f === 2 ? rule + ' ATAC in both targets' : 'Both criteria',
      threshold() + ' for RNA · ' + s.gain + '% ATAC threshold',
      s.age,
    );
    if (f === 2) {
      venn(
        rule + ' ATAC vs WT 3 mo',
        rows,
        'WT 21 mo',
        '5xFAD',
        s.age,
        s.fad,
        'A TE counts once per target. ' +
          num(hits.filter((d) => d.n_peaks >= s.peaks).length) +
          ' shared copies meet the peak criterion.',
      );
      const cat = ['lower', 'tied', 'higher'],
        matrix = cat.flatMap((a) =>
          cat.map((b) => ({
            WT21: a,
            FAD: b,
            n: rows.filter((r) => r.WT21_ATAC_vs_WT3 === a && r['5xFAD_ATAC_vs_WT3'] === b).length,
          })),
        );
      heat(
        'All coverage directions',
        matrix,
        cat,
        cat,
        (x, y) => matrix.find((r) => r.WT21 === y && r.FAD === x).n,
        (s.flip ? 'Rows show 5xFAD and columns WT 21 mo.' : 'Rows show WT 21 mo and columns 5xFAD.') +
          ' All selected copies use strict sign, independent of the Venn threshold.',
      );
    } else {
      venn(
        'Peak overlap and ATAC',
        rows,
        'Peak overlap',
        'Both targets',
        s.age,
        s.fad,
        rule + ' coverage in both targets and ≥' + s.peaks + ' overlapping peak(s).',
      );
      scatter(
        'Coverage changes',
        rows,
        rows.map((r) => ({
          x: r.WT21_delta,
          y: r.FAD_delta,
          c: r.left_hit && r.right_hit ? s.red : r.right_hit ? s.fad : r.left_hit ? s.age : s.muted,
          alpha: s.opacity,
          label: r.TE_locus + '\nPeaks  ' + r.n_peaks,
        })),
        'WT 21 mo vs WT 3 mo',
        '5xFAD vs WT 3 mo',
        'Each axis shows log₂(1 + target) − log₂(1 + WT 3 mo).',
      );
    }
    table(rows, 'Shared RNA hits and TE coverage');
  }
  function bars(title, rows, axis, cap, primary = true) {
    const ch = panel(title, cap, rows, 540, Math.max(318, rows.length * 32 + 95)),
      {
        x,
        y,
        layer: g,
        L,
        R,
        U,
        B,
      } = axes(
        ch,
        extent(
          'x',
          rows.map((r) => r.v),
          primary,
        ),
        [-0.5, rows.length - 0.5],
        axis,
        '',
        { L: 145, primary },
      );
    ch.svg
      .selectAll('g')
      .filter(function () {
        return this.getAttribute('transform') === 'translate(' + L + ',0)';
      })
      .remove();
    rows.forEach((r, j) => {
      let v = y(rows.length - 1 - j),
        h = ((B - U) / rows.length) * 0.57;
      label(ch.svg, L - 9, v + 4, r.k, 'end', s.font - 1);
      hover(rect(g, Math.min(x(0), x(r.v)), v - h / 2, Math.abs(x(r.v) - x(0)), h, r.c), r.k + '\n' + val(r.v));
      if (s.numbers)
        label(ch.svg, Math.max(L + 10, Math.min(x(r.v) + 5, R - 19)), v + 4, fmt(r.v), 'start', s.font - 2);
    });
  }
  function screens() {
    let t = T.screens.map((r) => ({
      ...r,
      v: r[s.bar],
      k: (r.screen.startsWith('WT3') ? 'WT3' : 'Either') + ' · ' + labels[index(r.target)],
      c: color(r.target),
    }));
    bars(
      'RNA detection rule',
      t,
      'TE copies',
      'Each target was compared with WT 3 mo at the original threshold.',
    );
    let a = T.original_cluster_audit
      .filter((r) => r.WT21_RNA_logFC < 0 && r['5xFAD_RNA_logFC'] < 0)
      .filter((r) => {
        let [w, x, y] = coverage(r);
        return x > w && y > w;
      });
    let n = [
      a.length,
      ...[1, 1.1, 1.2].map(
        (z) =>
          a.filter((r) => {
            let [w, x, y] = coverage(r);
            return w > 0 && x > z * w && y > z * w;
          }).length,
      ),
      a.filter((r) => r.n_peaks > 0).length,
    ];
    bars(
      'ATAC sensitivity',
      n.map((v, i) => ({
        k: ['Any gain', 'WT 3 mo > 0', '>10% gain', '>20% gain', 'Any gain + peak'][i],
        v,
        c: i === 4 ? s.fad : s.age,
      })),
      'Copies higher in both',
      'Middle three rows require positive WT 3 mo coverage. The peak check uses all gains.',
      false,
    );
    table(T.screens, 'Original screens');
  }
  function decreases() {
    let a = T.shared_autosomes_X.filter((r) => r.WT21_RNA_logFC < 0 && r['5xFAD_RNA_logFC'] < 0),
      b = T.refit_149_original_down,
      stages = ['Full RNA', 'Matched', 'Outside MG-9'];
    bars(
      'Lower means in both',
      ['all', 'matched', 'other'].map((k, i) => ({
        k: stages[i],
        v: a.filter((r) => r[k + '_lower_both'] === true).length,
        c: cc()[i],
      })),
      'Copies with lower means',
      num(a.length) + ' original decreases on autosomes and X.',
    );
    let tests = ['original', 'matched', 'outside'],
      res = b.map((r) => ({
        ...r,
        ...Object.fromEntries(
          tests.map((k) => [
            k + '_hit',
            ['WT21', 'FAD'].every((j) => {
              let z = k + '_' + j + '_';
              return r[z + 'logFC'] < 0 && pass(r[z + (s.test === 'P' ? 'PValue' : 'BH')], r[z + 'logFC']);
            }),
          ]),
        ),
      }));
    bars(
      'Lower hits in both',
      tests.map((k, i) => ({ k: stages[i], v: res.filter((r) => r[k + '_hit']).length, c: cc()[i] })),
      'Copies passing in both',
      threshold() + ' · ' + num(b.length) + ' eligible copies in each fit.',
      false,
    );
    table(res, 'Matched refit results');
    table(a, 'Direction of means');
  }
  function state() {
    let c = f === 10 ? '_interaction' : '',
      label0 = c ? 'WT 21 mo − 5xFAD' : 'MG-9 vs other',
      rows = [],
      points = [],
      pos = 0,
      minus = 0;
    for (let r of selectRows()) {
      let effect = r['logFC' + c],
        p = r['PValue' + c],
        q = r['BH' + c];
      if (![effect, p, q].every(Number.isFinite)) continue;
      let yes = pass(s.test === 'P' ? p : q, effect),
        kind = yes ? (effect > 0 ? 'up' : 'down') : 'ns';
      if (yes) {
        if (effect > 0) pos++;
        else minus++;
      }
      if (s.which !== 'all' && s.which !== kind && !(s.which === 'hit' && yes)) continue;
      rows.push({ ...r, selected_status: kind, threshold: threshold() });
      let vars = { effect, p: neg(p), q: neg(q), cpm: r.logCPM, mg: r.MG9_n_mice, other: r.other_n_mice };
      points.push({
        x: vars[s.swap ? s.y : s.x],
        y: vars[s.swap ? s.x : s.y],
        c: yes ? (effect > 0 ? s.red : s.blue) : s.muted,
        alpha: s.opacity * (yes ? 1 : 0.4),
        label: r.TE_locus + '\nlog₂ FC  ' + val(effect) + '   P  ' + val(p) + '   BH  ' + val(q),
        yes,
      });
    }
    metric(
      num(pos + minus),
      label0 + ' hits',
      num(pos) + ' positive · ' + num(minus) + ' negative · ' + threshold(),
      s.age,
    );
    scatter(
      label0,
      rows,
      points.sort((a, b) => a.yes - b.yes),
      stateFields[s.swap ? s.y : s.x],
      stateFields[s.swap ? s.x : s.y],
      threshold() + ' · Mouse-level estimates.',
      false,
      null,
      (s.swap ? s.x : s.y) === (s.test === 'P' ? 'p' : 'q') && s.p > 0 ? neg(s.p) : null,
    );
    if (f === 8) {
      let mice = T.mouse_summary.map((m) => m.mouse),
        t = T.lx7[0];
      heat(
        'Lx7 · paired allocations',
        T.lx7,
        ['Other', 'MG-9'],
        mice.map(short),
        (x, y) => t[(x === 'Other' ? 'other__' : 'MG9__') + mice.find((m) => short(m) === y)],
        t.TE_locus + ' · Original allocations by mouse.',
        { step: 27, full: s.flip },
      );
    } else
      dots(
        'Paired TE RNA by condition',
        T.mouse_summary.map((m) => ({ mouse: m.mouse, value: m.paired_log2 })),
        'Log₂ MG-9 / other',
        'One paired log₂ ratio per mouse.',
        false,
      );
    table(rows, label0 + ' results');
  }
  function dots(title, rows, yname, caption, primary = true) {
    rows = rows.filter((r) => accept(r.mouse) && Number.isFinite(r.value));
    if (!rows.length) return empty();
    const ch = panel(title, caption, rows),
      arr = groups.filter((g) => rows.some((r) => r.mouse.startsWith(g))),
      a = axes(
        ch,
        [-0.5, arr.length - 0.5],
        extent(
          'y',
          rows.map((r) => r.value),
          primary,
        ),
        'Condition',
        yname,
        { values: arr.map((_, i) => i), tick: (i) => labels[index(arr[i])], primary },
      );
    const { x, y, layer: g, L, R } = a;
    line(g, L, y(0), R, y(0), '#99acb3', '4 3');
    arr.forEach((g0, i) => {
      let matches = rows.filter((r) => r.mouse.startsWith(g0)),
        v = y(d3.mean(matches, (r) => r.value));
      line(g, x(i - 0.29), v, x(i + 0.29), v, s.text, '', 2);
      matches.forEach((r, j) => {
        let X = x(i + (j - (matches.length - 1) / 2) * 0.11),
          Y = y(r.value);
        dot(g, X, Y, color(r.mouse), r.mouse + '\n' + val(r.value));
        if (s.numbers) label(g, X, Y - 9, fmt(r.value), 'middle', s.font - 2);
      });
    });
  }
  function rowDots(name, rows, axis, caption, primary = true) {
    if (!rows.length) return empty();
    const ch = panel(
        name,
        caption,
        rows.map(({ series, ...r }) => r),
        565,
        Math.max(300, rows.length * 32 + 62),
      ),
      H = ch.H,
      W = ch.W,
      L = 117,
      R = W - 20,
      U = 42,
      B = H - 62;
    let g = ch.svg,
      dx = extent(
        'x',
        rows.flatMap((r) => r.series.map((q) => q.v)),
        primary,
      ),
      x = d3.scaleLinear(dx, [L, R]),
      y = d3
        .scalePoint(
          rows.map((r) => r.k),
          [U, B],
        )
        .padding(0.55);
    g.append('g')
      .attr('transform', 'translate(0,' + B + ')')
      .call(d3.axisBottom(x).ticks(s.ticks))
      .attr('font-size', s.font - 1)
      .attr('font-family', 'Arial, sans-serif');
    label(g, (L + R) / 2, H - 12, (primary && s.xtitle) || axis);
    if (x(0) >= L && x(0) <= R) line(g, x(0), U, x(0), B, s.muted, '4 4');
    for (const r of rows) {
      let Y = y(r.k),
        q = r.series.map((p) => x(p.v)),
        sel = (v) => v >= L && v <= R;
      label(g, L - 8, Y + 4, r.k, 'end', s.font - 1);
      if (s.grid) line(g, L, Y, R, Y, '#e7ecee');
      if (d3.max(q) >= L && d3.min(q) <= R)
        line(g, Math.max(L, d3.min(q)), Y, Math.min(R, d3.max(q)), Y, s.muted, '', 2);
      r.series.forEach((p, i) => {
        if (!sel(q[i])) return;
        let text = p.label + '  ·  ' + val(p.v);
        if (p.mark) hover(rect(g, q[i] - 2, Y - 4, 4, 8, s.text), text);
        else dot(g, q[i], Y, p.c, text);
        if (s.numbers && (p.mark || r.series.length === 2 || p.main))
          label(g, q[i], Y - 7, fmt(p.v), 'middle', s.font - 3);
      });
    }
  }
  function mouse() {
    let rows = T.mouse_summary.filter((m) => accept(m.mouse)),
      a = d3.sum(rows, (r) => r.MG9_n),
      b = d3.sum(rows, (r) => r.matched_n);
    metric(
      pct(a, b),
      'MG-9 among matched nuclei',
      num(a) + ' MG-9 · ' + num(b - a) + ' other · ' + num(d3.sum(rows, (r) => r.all_n)) + ' before matching',
      s.age,
    );
    bars(
      'By mouse',
      rows.map((r) => ({ ...r, k: short(r.mouse), v: r[s.measure], c: color(r.mouse) })),
      $('#i-measure').selectedOptions[0].text,
      'M and F indicate sex. Individual mouse IDs are in the table.',
    );
    let g = groups
      .map((k, i) => {
        let q = rows.filter((r) => r.condition === k),
          mg = d3.sum(q, (r) => r.MG9_n),
          match = d3.sum(q, (r) => r.matched_n);
        return { k: labels[i], mg, match, v: (100 * mg) / match, c: cc()[i] };
      })
      .filter((r) => r.match);
    bars(
      'MG-9 fraction by condition',
      g,
      'MG-9 (%)',
      g.map((r) => r.k + '  ' + num(r.mg) + ' / ' + num(r.match)).join('  ·  '),
      false,
    );
    table(rows, 'Mouse summary');
  }
  function paired() {
    let rows = (f === 12 ? T.DE_sets_by_mouse.filter((r) => r.set === s.set) : T.mouse_summary).filter((r) =>
      accept(r.mouse),
    );
    let rate = (k) => (r) => (f === 12 ? r[k + '_ppm'] : r[k + '_rate'] / 1000);
    legend([
      ['Other microglia', s.muted],
      ['MG-9', s.purple],
    ]);
    rowDots(
      f === 12 ? s.set + ' · within mice' : 'TE RNA by mouse',
      rows.map((r) => ({
        ...r,
        k: short(r.mouse),
        series: ['other', 'MG9'].map((k, i) => ({ v: rate(k)(r), label: k, c: i ? s.purple : s.muted })),
      })),
      f === 12 ? 'Set allocations per million TE allocations' : 'TE allocations per 1,000 gene UMIs',
      'Lines connect values from the same mouse.',
    );
    if (f === 11) {
      let q = T.removal_random_control.filter((r) => r.set === s.set && accept(r.mouse));
      rowDots(
        'After removal · ' + s.set.replaceAll('_', ' '),
        q.map((r) => ({
          ...r,
          k: short(r.mouse),
          series: [
            { v: r.low, label: 'Random lower', c: s.muted },
            { v: r.high, label: 'Random upper', c: s.muted },
            { v: r.change_percent, c: color(r.mouse), label: 'Observed', main: true },
          ],
        })),
        'Change on removal (%)',
        'Grey endpoints show the 2.5th and 97.5th percentiles for random removal. Colored points show observed changes.',
        false,
      );
      table(q, 'Removal controls');
    } else {
      let q = T.DE_sets.find((r) => r.set === s.set);
      metric(
        num(q.copies),
        'Copies · ' + q.set,
        'All 11 mice · paired P ' + val(q.P) + ' · BH ' + val(q.BH),
        s.age,
      );
      rowDots(
        'All six sets · paired differences',
        T.DE_sets.map((r) => ({
          ...r,
          k: r.set,
          series: T.DE_sets_by_mouse.filter((t) => r.set === t.set && accept(t.mouse)).map((t) => ({
            v: t.delta,
            label: t.mouse,
            c: color(t.mouse),
          })),
        })),
        'MG-9 − other per million TE allocations',
        'Each point is a mouse. The paired test summary uses the complete cohort.',
        false,
      );
      table(T.DE_sets, 'Original tests for all mice');
    }
    legend(labels.map((l, i) => [l, cc()[i]]));
    table(rows, 'Selected mice');
  }
  function composition() {
    let rows = T.paired_subfamily_with_null
      .filter((r) => r.subfamily.toLowerCase().includes(s.sub.toLowerCase()))
      .sort((a, b) => (s.order === 'P' ? a.P - b.P : Math.abs(b[s.order]) - Math.abs(a[s.order])))
      .slice(0, s.top);
    legend(labels.map((l, i) => [l, cc()[i]]));
    rowDots(
      'Paired subfamily differences',
      rows.map((r) => ({
        ...r,
        k: r.subfamily,
        series: [
          ...T.mouse_summary.map((m) => ({
            v: r['paired_delta_pp__' + m.mouse],
            c: color(m.mouse),
            label: m.mouse,
          })),
          { v: r.delta_pp, label: 'Mean', mark: true },
        ],
      })),
      'MG-9 − other (percentage points)',
      'Dots show individual mice. The dark mark shows the mean paired difference.',
    );
    let t = T.random_state_null,
      obs = t[0].percentage_points,
      v = t.slice(1).map((r) => r.percentage_points),
      hist = d3.bin().thresholds(s.bins)(v);
    let ch = panel(
      'Random state labels',
      'Observed distance ' +
        val(obs) +
        ' · random-label P = ' +
        val((1 + v.filter((x) => x >= obs - 1e-10).length) / t.length) +
        ' · 1,999 draws.',
      t,
    );
    let {
      x,
      y,
      B,
      layer: g,
      U,
    } = axes(
      ch,
      [hist[0].x0, hist.at(-1).x1],
      extent(
        'y',
        hist.map((b) => b.length),
        true,
      ),
      'Distance between subfamily profiles',
      'Random draws',
      { primary: false },
    );
    for (let b of hist)
      hover(
        rect(g, x(b.x0), y(b.length), x(b.x1) - x(b.x0) - 0.5, y(0) - y(b.length), s.muted),
        val(b.x0) + ' – ' + val(b.x1) + '\n' + b.length + ' draws',
      );
    line(g, x(obs), U, x(obs), B, s.red, '', 2.5);
    table(rows, 'Subfamily results');
  }
  function tracks() {
    let charlie = f === 13,
      src = charlie ? T.A01_tracks : T['example_' + s.example + '_tracks'],
      id = charlie ? 'chr10:58323970-58324816:-:Charlie1' : src[0].TE_locus,
      [chr, body, strand, family] = id.split(':'),
      [left, right] = body.split('-').map(Number);
    let data = src.map((r) => ({
      position: charlie ? (r.start + r.end) / 2 : r.position,
      ...Object.fromEntries(
        groups.map((g, i) => [
          g,
          charlie
            ? r[['WT3', 'WT21', 'FAD'][i]]
            : d3.mean(
                Object.keys(r).filter((k) => k.startsWith(g) && accept(k)),
                (k) => r[k],
              ),
        ]),
      ),
      ...(charlie ? { F2: r.Microglia_WT_21mo_female_R2, H3K27ac: r.H3K27ac } : {}),
    }));
    const fields = groups
      .map((k, i) => [k, labels[i], cc()[i]])
      .filter(([k]) => s.cond === 'all' || s.cond === k);
    if (s.mouse && ['all', 'WT_21mo'].includes(s.cond)) fields.push(['F2', 'WT 21 mo F2', s.gold]);
    if (s.h3) fields.push(['H3K27ac', 'H3K27ac', s.purple]);
    const dx = extent(
        'x',
        data.map((r) => r.position),
        true,
        false,
        d3.extent(data, (r) => r.position),
      ),
      visible = data.filter((r) => r.position >= dx[0] && r.position <= dx[1]);
    if (!visible.length) return empty();
    const plotted = visible.map((r) =>
      Object.fromEntries(['position', ...fields.map((a) => a[0])].map((k) => [k, r[k]])),
    );
    let ch = panel(
        family + ' · ' + chr + '  (' + strand + ')',
        charlie
          ? 'ATAC in 20 bp bins. The final histone track, when shown, uses its own RPGC scale.'
          : 'Mean ATAC signal across the selected mice. The shaded region is the annotated TE.',
        plotted,
        920,
        fields.length * 94 + 114,
        true,
      ),
      g = ch.svg,
      L = 141,
      R = 891,
      B = ch.H - 57,
      U = charlie ? 85 : 55,
      x = d3.scaleLinear(dx, [L, R]);
    let clip = 'track' + uid++;
    rect(g.append('defs').append('clipPath').attr('id', clip), L, 26, R - L, B - 26, s.paper);
    let layer = g.append('g').attr('clip-path', 'url(#' + clip + ')');
    if (s.shade) rect(layer, x(left), U - 9, x(right) - x(left), B - U + 9, s.red).attr('opacity', 0.09);
    rect(layer, x(left), 32, x(right) - x(left), 8, s.red);
    label(g, L - 10, 40, 'TE body', 'end', s.font, s.red, true);
    if (s.peak) {
      label(g, L - 10, 61, 'ATAC peaks', 'end', s.font);
      for (let r of T.A01_elements) {
        hover(
          rect(layer, x(r.start), 49, x(r.end) - x(r.start), 14, s.age),
          r.element + '  ' + r.start + '–' + r.end,
        );
        label(layer, x((r.start + r.end) / 2), 60, r.element.slice(-1), 'middle', 10, 'white');
      }
    }
    if (s.summit) line(layer, x(58324600), 65, x(58324600), B, s.gold, '4 3', 1.5);
    let base = extent(
      'y',
      plotted.flatMap((r) => fields.filter((a) => a[0] !== 'H3K27ac').map((a) => r[a[0]])),
    );
    fields.forEach(([k, l, c], i) => {
      let step = (B - U) / fields.length,
        b = U + (i + 1) * step - 7,
        t = U + i * step,
        dom = k === 'H3K27ac' ? [0, s.hmax || d3.max(visible, (r) => r[k]) || 1] : base,
        y = d3.scaleLinear(dom, [b, t]).clamp(true);
      line(g, L, b, R, b);
      label(g, L - 10, t + step * 0.42, l, 'end', s.font, c, true);
      label(g, L - 10, t + step * 0.42 + 17, fmt(dom[0]) + ' – ' + fmt(dom[1]), 'end', s.font - 2);
      let generator = (
        s.area
          ? d3
              .area()
              .y0(b)
              .y1((r) => y(r[k]))
          : d3.line().y((r) => y(r[k]))
      )
        .defined((r) => Number.isFinite(r[k]))
        .x((r) => x(r.position));
      layer
        .append('path')
        .attr('d', generator(data))
        .attr('stroke', c)
        .attr('stroke-width', s.stroke)
        .attr('fill', s.area ? c : 'none')
        .attr('fill-opacity', 0.65);
      rect(layer, L, t, R - L, b - t, 'transparent')
        .on('pointermove', (ev) => {
          let v = x.invert(d3.pointer(ev, g.node())[0]),
            r = visible[d3.bisector((r) => r.position).center(visible, v)];
          tip(ev, l + '  ·  ' + chr + ':' + num(r.position) + '\n' + val(r[k]));
        })
        .on('pointerleave', () => tip(null));
    });
    g.append('g')
      .attr('transform', 'translate(0,' + B + ')')
      .call(
        d3
          .axisBottom(x)
          .tickValues(d3.ticks(dx[0], dx[1], Math.min(7, s.ticks)).filter((z) => x(z) < R - 20))
          .tickFormat(num),
      )
      .attr('font-size', s.font - 1)
      .attr('font-family', 'Arial,sans-serif');
    label(g, (L + R) / 2, ch.H - 9, s.xtitle || chr + ' position (bp, mm10)');
    if (s.ytitle) label(g, 0, 0, s.ytitle).attr('transform', 'translate(17,' + (B + U) / 2 + ') rotate(-90)');
    if (!charlie) {
      let r = T.original_cluster_audit.find((r) => r.TE_locus === id);
      for (let kind of ['RNA', 'ATAC']) {
        let t = Object.keys(r)
          .filter((k) => k.startsWith(kind + '_'))
          .map((k) => ({ TE_locus: id, mouse: k.slice(kind.length + 1), value: r[k] }));
        dots(
          family + ' · ' + kind,
          t,
          kind === 'RNA' ? 'TE allocations per million gene UMIs' : 'Relative coverage',
          'Horizontal lines show the group means.',
          false,
        );
      }
    } else table(T.A01_elements, 'A01 peak boundaries');
    table(plotted, 'Displayed coverage');
  }
  function abc() {
    let rows = T.A01_ABC_all.filter(
      (r) =>
        (s.prom === 'all' || (s.prom === 'main' && [58323546, 58446851].includes(r.TSS)) || s.prom === r.gene) &&
        (s.cond === 'all' || r.condition === ['WT3', 'WT21', 'FAD'][groups.indexOf(s.cond)]),
    ).map((r) => ({ ...r, feature: r.gene + ' · ' + r.TSS + ' · P' + r.element.slice(-1) }));
    let cols = ['WT3', 'WT21', 'FAD'].filter((k) => rows.some((r) => r.condition === k)),
      keys = unique(rows.map((r) => r.feature));
    heat(
      $('#i-score').selectedOptions[0].text,
      rows,
      cols,
      keys,
      (x, y) => rows.find((r) => r.feature === y && r.condition === x)?.[s.score],
      'P1 and P2 identify the full peaks. Outlines mark values ≥ ' + s.cut + '.',
      {
        left: s.flip ? 70 : 177,
        outline: s.cut,
        step: 37,
        top: s.flip ? 163 : 69,
        w: s.flip ? Math.max(550, keys.length * 86 + 100) : 590,
        full: s.flip,
      },
    );
    dots(
      'Lims1 RNA',
      T.A01_Lims1_RNA.map((r) => ({ ...r, value: r.CPM })),
      'Gene CPM',
      'Each point represents one mouse. Sex selection applies to RNA only.',
    );
    table(rows, 'ABC inputs and scores');
  }
  function saddle() {
    if (!(s.lo < 1 && s.hi > 1)) throw Error('Set the O/E scale to include 1 between the minimum and maximum.');
    if (s.first === s.second) throw Error('Choose two different samples to compare.');
    let m = [s.first, s.second].map(
        (k) =>
          new Map(
            T.saddle.filter((r) => r.exp === k && r.chr === s.chrom).map((r) => [r.q1 + '_' + r.q2, r.mean]),
          ),
      ),
      z = d3.range(1, 31),
      get = (j, x, y) => m[j].get(x + '_' + y) ?? m[j].get(y + '_' + x),
      t = z.flatMap((x) =>
        z.map((y) => ({
          chrom: s.chrom,
          x,
          y,
          reference: s.first,
          target: s.second,
          ref: get(0, x, y),
          target_OE: get(1, x, y),
          difference: get(1, x, y) - get(0, x, y),
        })),
      );
    let opts = { slim: true, top: 60, left: 43, step: 15, mid: 1 };
    for (let [j, k] of [s.first, s.second].entries())
      heat(
        k + ' · human ' + s.chrom,
        t,
        z,
        z.slice().reverse(),
        (x, y) => get(j, x, y),
        'Observed / expected contacts. Quantiles run from B (1) to A (30).',
        opts,
      );
    if (s.diff)
      heat(
        s.second + ' − ' + s.first,
        t,
        z,
        z.slice().reverse(),
        (x, y) => get(1, x, y) - get(0, x, y),
        'Difference in observed / expected contacts.',
        { ...opts, mid: 0, lo: -s.dmax, hi: s.dmax, low: s.age, high: s.purple },
      );
    table(t, 'Saddle quantiles');
  }
  function clear() {
    for (let k of ['#result', '#charts', '#notice']) $(k).replaceChildren();
    tip(null);
  }
  function draw() {
    clear();
    try {
      [
        null,
        original,
        overlap,
        screens,
        tracks,
        mouse,
        persistence,
        decreases,
        state,
        composition,
        state,
        paired,
        paired,
        tracks,
        abc,
        saddle,
        overlap,
      ][f]();
    } catch (err) {
      if (!(err instanceof Error) || !err.message.match(/^Set the|^Choose two/)) console.error(err);
      $('#notice').textContent = err.message;
    }
  }
  async function load() {
    let id = ++token;
    clearTimeout(timer);
    clear();
    let n = Number(location.hash.slice(1));
    f = pages[n] ? n : 6;
    $('#views').value = f;
    $('#options').replaceChildren();
    $('#reset').disabled = true;
    $('#tag').textContent =
      'Figure ' + seq(f) + ' / 16   ·   ' + (f === 15 ? 'Human reference' : 'Mouse microglia');
    $('#title').textContent = pages[f][1];
    $('#subtitle').textContent = pages[f][2];
    $('#notes').textContent = pages[f][3];
    $('#notice').textContent = 'Loading figure data…';
    $('#page').href = 'downloads/Microglia_MG9_report.pdf#page=' + (f + 1);
    $('#readme').textContent =
      f === 15
        ? 'These are archived GENOVA results for the chromosomes shown. A chromosome is not an independent biological replicate.'
        : 'EasySci mouse microglia (GSE212606). RNA uses four WT 3 mo, three WT 21 mo and four 5xFAD mice. WT 21 mo female 1 is excluded from RNA. ATAC uses four mice per group and male mice for chrY. Barcode matching excludes MG-4. The published MG-9 label is a cell state. Other matched microglia may contain additional activated states. The matched edgeR quasi-likelihood refits use sex, condition and gene-depth offsets, exclude chrY and require at least 10 allocations and detection in at least four mice. Nominal P values are exploratory. Use the original report for methods and source notes.';
    $('#filters').scrollTop = 0;
    $('#audit').open = false;
    document.title = pages[f][0] + ' · Glial aging atlas';
    try {
      let [a, b] = await Promise.all([
        data('figures'),
        f === 6 ? data('persistence') : f === 1 ? data('venn') : [8, 10].includes(f) ? data('states') : null,
      ]);
      if (id !== token) return;
      T = a;
      raw = b || T.original_cluster_audit;
      settings();
      $('#reset').disabled = false;
      draw();
    } catch (err) {
      console.error(err);
      $('#notice').textContent =
        'Unable to load figure. ' + err.message + ' Reload the page or download the report.';
    }
  }
  pages.slice(1).forEach(([name], i) => $('#views').add(new Option(seq(i + 1) + '   ·   ' + name, i + 1)));
  $('#views').onchange = (e) => (location.hash = seq(+e.target.value));
  $('#prev').onclick = () => (location.hash = seq(f === 1 ? 16 : f - 1));
  $('#next').onclick = () => (location.hash = seq(f === 16 ? 1 : f + 1));
  $('#reset').onclick = load;
  window.addEventListener('hashchange', load);
  document.addEventListener('click', (ev) => {
    if (!ev.target.closest('.files')) $('.files').open = false;
  });
  load();
})();
