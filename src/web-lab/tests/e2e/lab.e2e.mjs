async (page) => {
  const BASE_URL = 'http://127.0.0.1:4173/';
  const consoleErrors = [];
  const pageErrors = [];
  const failedRequests = [];

  page.on('console', (msg) => {
    if (msg.type() === 'error') {
      consoleErrors.push(msg.text());
    }
  });
  page.on('pageerror', (err) => {
    pageErrors.push(String(err));
  });
  page.on('requestfailed', (req) => {
    failedRequests.push(`${req.url()} (${req.failure()?.errorText ?? 'failed'})`);
  });

  await page.setViewportSize({ width: 1440, height: 920 });
  await page.goto(BASE_URL, { waitUntil: 'networkidle' });

  const results = {};

  // 0. Verify WASM backend is selected by default
  const wasmBtnClass = await page.getByTestId('engine-toggle-wasm').getAttribute('class');
  if (!wasmBtnClass || !wasmBtnClass.includes('bg-emerald-600')) {
    throw new Error(`Expected WASM engine to be default active; got class="${wasmBtnClass}"`);
  }
  results.defaultBackend = 'wasm';

  // 1. Model Builder -> Load IC-G preset -> Run in Laboratory -> Step 50 -> Live Play
  await page.getByRole('button', { name: /IC-G/i }).first().click();
  await page.getByTestId('run-in-laboratory-btn').click();

  // Wait for WASM worker READY + initial step 0 frame
  await page.waitForFunction(() => {
    const text = document.body.innerText;
    return text.includes('Step 0') && text.includes('WASM') && !text.includes('— ms');
  }, { timeout: 15000 });

  // Advance 50 steps (+10 x 5)
  const step10Btn = page.getByRole('button', { name: '+10', exact: true });
  for (let i = 0; i < 5; i++) {
    await step10Btn.click();
    const expectedStep = (i + 1) * 10;
    await page.waitForFunction(
      (s) => document.body.innerText.includes(`Step ${s}`),
      expectedStep,
      { timeout: 10000 },
    );
  }

  const icgCheck = await page.evaluate(() => {
    const text = document.body.innerText;
    const canvases = Array.from(document.querySelectorAll('canvas')).map((c) => {
      const r = c.getBoundingClientRect();
      return { w: Math.round(r.width), h: Math.round(r.height), pw: c.width, ph: c.height };
    });
    const largeCanvases = canvases.filter((c) => c.w >= 180 && c.h >= 120);
    return {
      hasStep50: text.includes('Step 50'),
      hasUnstable: text.includes('UNSTABLE'),
      hasWasmBadge: text.includes('WASM'),
      totalCanvases: canvases.length,
      largeCanvases,
    };
  });
  if (!icgCheck.hasStep50 || icgCheck.hasUnstable || icgCheck.largeCanvases.length < 3) {
    throw new Error(`IC-G Live Lab verification failed: ${JSON.stringify(icgCheck)}`);
  }

  // Brief live Play run to verify continuous streaming & FPS
  await page.getByRole('button', { name: /^Play$/ }).click();
  await page.waitForTimeout(1000);
  await page.getByRole('button', { name: /^Pause$/ }).click();
  const icgPostPlay = await page.evaluate(() => {
    const text = document.body.innerText;
    const stepMatch = text.match(/Step\s+(\d+)/);
    const fpsMatch = text.match(/(\d+|—)\s+FPS/);
    const msMatch = text.match(/([\d.]+)\s+ms/);
    return {
      step: stepMatch ? Number(stepMatch[1]) : 0,
      fps: fpsMatch ? fpsMatch[1] : 'none',
      stepMs: msMatch ? Number(msMatch[1]) : -1,
    };
  });
  if (icgPostPlay.step <= 50) {
    throw new Error(`Expected live Play to advance past step 50; got ${JSON.stringify(icgPostPlay)}`);
  }
  results.icg = { ...icgCheck, postPlay: icgPostPlay };

  // 2. Coastal Sloping Beach (Wetting & Drying) -> 50 steps -> verify dry/wet mask changes & 0 NaNs
  await page.getByTestId('nav-tab-builder').click();
  await page.getByRole('button', { name: /RUNUP/i }).first().click();
  await page.getByTestId('run-in-laboratory-btn').click();

  await page.waitForFunction(() => {
    const text = document.body.innerText;
    return text.includes('Step 0') && /Wet\s+\d+\.\d+%/.test(text);
  }, { timeout: 15000 });

  const initialWetText = await page.evaluate(() => {
    const m = document.body.innerText.match(/Wet\s+([\d.]+)%/);
    return m ? Number(m[1]) : null;
  });

  const beachStep10Btn = page.getByRole('button', { name: '+10', exact: true });
  for (let i = 0; i < 5; i++) {
    await beachStep10Btn.click();
    const expectedStep = (i + 1) * 10;
    await page.waitForFunction(
      (s) => document.body.innerText.includes(`Step ${s}`),
      expectedStep,
      { timeout: 10000 },
    );
  }

  const beachAfter50 = await page.evaluate(() => {
    const text = document.body.innerText;
    const m = text.match(/Wet\s+([\d.]+)%/);
    return {
      wetPct: m ? Number(m[1]) : null,
      hasStep50: text.includes('Step 50'),
      hasUnstable: text.includes('UNSTABLE'),
    };
  });
  if (
    initialWetText === null ||
    beachAfter50.wetPct === null ||
    beachAfter50.wetPct === initialWetText ||
    beachAfter50.hasUnstable
  ) {
    throw new Error(
      `Coastal Sloping Beach wet-dry verification failed: initial=${initialWetText}%, after50=${JSON.stringify(beachAfter50)}`,
    );
  }
  results.coastalWetDry = { initialWetPct: initialWetText, after50WetPct: beachAfter50.wetPct };

  // 3. Arakawa C-Grid Stencil Lab: Inner, Closed (NW corner no-slip vs free-slip), Open (Flather E+S), Dry/Wet
  await page.getByTestId('nav-tab-stencil').click();
  const inspectStencilState = async (label) => {
    const info = await page.evaluate(() => ({
      svgCount: document.querySelectorAll('svg').length,
      katexCount: document.querySelectorAll('.katex').length,
      circleCount: document.querySelectorAll('svg circle').length,
    }));
    if (info.svgCount < 1 || info.katexCount < 1 || info.circleCount < 1) {
      throw new Error(`Stencil Lab (${label}) missing SVG/KaTeX elements: ${JSON.stringify(info)}`);
    }
    return info;
  };

  const stencilInner = await inspectStencilState('inner');

  // Closed NW corner: no-slip vs free-slip
  await page.getByRole('button', { name: /Closed \(1–15\)/i }).click();
  await page.getByRole('button', { name: /NW Corner/i }).click().catch(async () => {
    // Fallback: toggle individual N and W compass buttons if preset button label differs
    await page.getByRole('button', { name: /^N$/ }).click();
    await page.getByRole('button', { name: /^W$/ }).click();
  });
  await page.getByRole('button', { name: /No-Slip Wall/i }).click();
  const stencilClosedNoSlip = await inspectStencilState('closed-nw-noslip');
  await page.getByRole('button', { name: /Free-Slip Wall/i }).click();
  const stencilClosedFreeSlip = await inspectStencilState('closed-nw-freeslip');

  // Open Flather E+S corner
  await page.getByRole('button', { name: /Open \(1–15\)/i }).click();
  await page.getByRole('button', { name: /^Flather$/i }).click();
  await page.getByRole('button', { name: /SE Corner/i }).click().catch(async () => {
    await page.getByRole('button', { name: /^E$/ }).click();
    await page.getByRole('button', { name: /^S$/ }).click();
  });
  const stencilOpenFlather = await inspectStencilState('open-flather-es');

  // Dry/Wet topology
  await page.getByRole('button', { name: /Dry \/ Wet \(1–15\)/i }).click();
  const stencilDryWet = await inspectStencilState('dry-wet');

  // Apply Method to Scenario & Run -> jumps to Live Lab
  await page.getByRole('button', { name: /Apply Method to Scenario & Run/i }).click();
  await page.waitForFunction(() => document.body.innerText.includes('Step 0'), { timeout: 10000 });

  results.stencilLab = {
    inner: stencilInner,
    closedNoSlip: stencilClosedNoSlip,
    closedFreeSlip: stencilClosedFreeSlip,
    openFlather: stencilOpenFlather,
    dryWet: stencilDryWet,
    appliedAndRan: true,
  };

  // 4. Contextual '?' Lexicon Drawer + Full Lexicon search & Stencil cross-link + URL Hash Sharing
  await page.getByTestId('global-lexicon-help-btn').click();
  const drawerVisible = await page.getByRole('dialog').isVisible();
  const drawerKatex = await page.locator('[role="dialog"] .katex').count();
  if (!drawerVisible || drawerKatex < 1) {
    throw new Error(`Lexicon drawer check failed: visible=${drawerVisible}, katex=${drawerKatex}`);
  }
  await page.getByRole('button', { name: /Close lexicon drawer/i }).click();

  await page.getByTestId('nav-tab-lexicon').click();
  const searchInput = page.getByRole('textbox', { name: /Search lexicon entries/i });
  await searchInput.fill('Flather');
  await page.waitForTimeout(150);
  const lexiconCheck = await page.evaluate(() => ({
    hasFlatherText: document.body.innerText.includes('Flather'),
    katexCount: document.querySelectorAll('.katex').length,
  }));
  if (!lexiconCheck.hasFlatherText || lexiconCheck.katexCount < 1) {
    throw new Error(`Lexicon search check failed: ${JSON.stringify(lexiconCheck)}`);
  }

  // Test Open/Inspect in Stencil Lab cross-link from Lexicon
  const inspectBtn = page.getByRole('button', { name: /Open in Stencil Lab|Inspect in Stencil Lab/i }).first();
  let jumpedFromLexicon = false;
  if (await inspectBtn.isVisible()) {
    await inspectBtn.click();
    await page.waitForFunction(
      () => document.body.innerText.includes('2D Arakawa C-Grid Stencil Lab'),
      { timeout: 5000 },
    );
    jumpedFromLexicon = true;
  }

  // Test Share URL Hash round-trip
  await page.getByTestId('share-scenario-btn').click();
  await page.waitForTimeout(150);
  const sharedHash = await page.evaluate(() => window.location.hash);
  if (!sharedHash.startsWith('#scenario=')) {
    throw new Error(`Expected #scenario=... hash after Share click; got "${sharedHash}"`);
  }
  await page.reload({ waitUntil: 'networkidle' });
  const hashAfterReload = await page.evaluate(() => window.location.hash);

  // Test WASM <-> Mock toggle cleanly
  await page.getByTestId('engine-toggle-mock').click();
  await page.getByTestId('engine-toggle-wasm').click();

  results.lexiconAndShare = {
    drawerVisible,
    drawerKatex,
    ...lexiconCheck,
    jumpedFromLexicon,
    sharedHashLength: sharedHash.length,
    hashPreservedOnReload: hashAfterReload === sharedHash,
  };

  results.errors = { consoleErrors, pageErrors, failedRequests };

  if (consoleErrors.length > 0 || pageErrors.length > 0 || failedRequests.length > 0) {
    throw new Error(`Browser errors detected: ${JSON.stringify(results.errors)}`);
  }

  return results;
}
