// Windows regression: node tests/browser_v140.cjs
// Optional overrides: RSCRIPT_BIN, R_TEST_LIBRARY, PLAYWRIGHT_MODULE.
const fs = require('node:fs');
const path = require('node:path');
const os = require('node:os');
const { spawn, spawnSync } = require('node:child_process');
let playwright;
try { playwright = require(process.env.PLAYWRIGHT_MODULE || 'playwright'); }
catch {
  playwright = require(path.join(os.homedir(), '.cache', 'codex-runtimes',
    'codex-primary-runtime', 'dependencies', 'node', 'node_modules', 'playwright'));
}
const root = path.resolve(__dirname, '..');
const out = path.join(root, 'validation', 'v1.4.0');
fs.mkdirSync(out, { recursive: true });
const report = { version: '1.4.0', entryPoints: [], checks: [], downloads: [], errors: [] };
const rscript = process.env.RSCRIPT_BIN || (process.platform === 'win32'
  ? 'C:/Program Files/R/R-4.4.2/bin/Rscript.exe' : 'Rscript');
const rLibrary = process.env.R_TEST_LIBRARY || 'E:/Rdata/library';
const rString = value => JSON.stringify(value.replaceAll('\\', '/'));
function check(condition, message) {
  if (!condition) throw new Error(message);
  report.checks.push(message);
}
async function download(page, selector, filename) {
  const [file] = await Promise.all([
    page.waitForEvent('download'), page.locator(selector).click(),
  ]);
  const destination = path.join(out, filename);
  await file.saveAs(destination);
  check(fs.statSync(destination).size > 0, `download ${filename} is nonempty`);
  report.downloads.push({ filename, suggested: file.suggestedFilename(), size: fs.statSync(destination).size });
  return destination;
}
async function uploadAutoImport(page, filename, expectValid = true) {
  await page.locator('a[data-value="data_import"]').click();
  await page.setInputFiles('#count_file', path.join(out, filename));
  if (expectValid) {
    await page.waitForFunction(name =>
      $('#navbar_status').text().includes(name) && $('#import_status_banner').text().includes(name), filename);
  }
}
async function selectGroups(page, ck, treatment) {
  await page.locator('a[data-value="sample_grouping"]').click();
  await page.waitForFunction(({ ck, treatment }) => {
    const ckSel = $('#ck_samples')[0]?.selectize;
    const tSel = $('#t_samples')[0]?.selectize;
    return ckSel && tSel && ck.every(s => ckSel.options[s]) && treatment.every(s => tSel.options[s]);
  }, { ck, treatment });
  await page.evaluate(({ ck, treatment }) => {
    $('#ck_samples')[0].selectize.setValue(ck);
    $('#t_samples')[0].selectize.setValue(treatment);
  }, { ck, treatment });
  await page.locator('#confirm_groups').click();
  await page.waitForFunction((firstCk) => $('#group_preview').is(':visible') && $('#group_preview').text().includes(firstCk), ck[0]);
}
async function waitNoOldResults(page) {
  await page.locator('a[data-value="deseq_analysis"]').click();
  await page.waitForFunction(() => $('#deseq_summary').text().includes('请先完成差异分析'));
  check(!await page.locator('#download_results').isVisible(), 'old result download is hidden');
}
async function checkAspectRatio(page, selector, label) {
  const ratio = await page.evaluate(sel => {
    const img = document.querySelector(sel);
    if (!img) return null;
    const rect = img.getBoundingClientRect();
    if (!rect.width || !rect.height || !img.naturalWidth || !img.naturalHeight) return null;
    const rendered = rect.width / rect.height;
    const natural = img.naturalWidth / img.naturalHeight;
    return { rendered, natural, diff: Math.abs(rendered - natural), width: rect.width, height: rect.height, nw: img.naturalWidth, nh: img.naturalHeight };
  }, selector);
  check(ratio && ratio.diff < 0.02, `${label} preserves aspect ratio (rendered ${ratio?.width}x${ratio?.height} vs natural ${ratio?.nw}x${ratio?.nh})`);
}
async function launch(entry, port, browser, full = false) {
  const logPath = path.join(out, `shiny_${port}.log`);
  const log = fs.createWriteStream(logPath);
  const expression = `if (dir.exists(${rString(rLibrary)})) .libPaths(c(${rString(rLibrary)}, .libPaths())); ` +
    `setwd(${rString(root)}); options(mc.cores=2); shiny::runApp(${rString(entry)}, host='127.0.0.1', port=${port}, launch.browser=FALSE)`;
  const child = spawn(rscript, ['--vanilla', '-e', expression], {
    cwd: root, env: { ...process.env, OMP_NUM_THREADS: '2', OPENBLAS_NUM_THREADS: '2', SHINY_NO_BROWSER: '1' },
    stdio: ['ignore', 'pipe', 'pipe'], windowsHide: true,
  });
  child.stdout.pipe(log); child.stderr.pipe(log);
  const page = await browser.newPage({ viewport: { width: 1600, height: 1050 }, acceptDownloads: true });
  page.on('pageerror', error => report.errors.push(error.message));
  page.on('console', msg => {
    if (msg.type() === 'error' && !`${msg.text()} ${msg.location().url}`.includes('favicon')) {
      report.errors.push(`${msg.text()} ${msg.location().url}`);
    }
  });
  try {
    let ready = false;
    for (let attempt = 0; attempt < 120; attempt++) {
      if (child.exitCode !== null) throw new Error(`Shiny exited ${child.exitCode}: ${fs.readFileSync(logPath, 'utf8')}`);
      try {
        const response = await fetch(`http://127.0.0.1:${port}`);
        if (response.ok) { ready = true; break; }
      } catch {}
      await new Promise(resolve => setTimeout(resolve, 1000));
    }
    check(ready, `${entry} starts`);
    await page.goto(`http://127.0.0.1:${port}`, { waitUntil: 'networkidle', timeout: 60000 });
    await page.waitForFunction(() => window.Shiny?.shinyapp?.$socket?.readyState === 1);
    await page.waitForFunction(() => $('.slim-footer .app-version-badge').text().includes('App v1.4.0') && $('.slim-footer .app-version-badge').text().includes('DESeq2 v'));
    const brandText = await page.locator('.navbar-brand').innerText();
    check(brandText.includes('DESeq2差异分析') && brandText.includes('Differential Expression') && !brandText.includes('v1.4.0') && !brandText.includes('科研宽屏工作台'), 'navbar title shows DESeq2差异分析 + English subtitle without version or slogan');
    check(!await page.locator('.brand-badge').count(), 'D2 logo badge is removed');
    const footerPos = await page.evaluate(() => {
      const s = getComputedStyle(document.querySelector('.slim-footer'));
      return { position: s.position, bottom: s.bottom };
    });
    check(footerPos.position === 'fixed' && footerPos.bottom === '0px', `footer is fixed to viewport bottom (${footerPos.position}, ${footerPos.bottom})`);
    const activeNavBg = await page.evaluate(() => getComputedStyle(document.querySelector('.navbar-nav .nav-link.active')).backgroundColor);
    check(activeNavBg === 'rgb(86, 140, 135)', `active nav pill uses Firefly green #568C87 (${activeNavBg})`);
    const bodyBg = await page.evaluate(() => getComputedStyle(document.body).backgroundColor);
    check(bodyBg === 'rgb(245, 242, 235)', `body uses warm eye-friendly parchment background (${bodyBg})`);
    check(!await page.locator('a[data-value="other_plots"]').count(), 'placeholder other_plots tab is removed');
    check(!await page.locator('#confirm_data').count(), 'redundant confirm_data button is removed');
    report.entryPoints.push({ entry, port, version: '1.4.0' });
    if (!full) return;

    const importText = await page.locator('body').innerText();
    check(importText.includes('看清楚了是Counts！不是TPM或FPKM！'), 'P1 preserves colloquial count warning');
    check(importText.includes('salmon_count_matrix.csv') && importText.includes('estCounts.csv'), 'P1 preserves Salmon/Kallisto file hints');
    await uploadAutoImport(page, 'six_samples.csv');
    await page.waitForFunction(() => $('#file_preview table tbody tr').length > 0);
    await page.screenshot({ path: path.join(out, 'browser_import.png'), fullPage: true });

    await page.locator('a[data-value="data_preview"]').click();
    await page.waitForFunction(() => $('#data_summary').text().includes('six_samples.csv'));
    await page.waitForFunction(() => $('#count_table table tbody tr').length > 0);
    check(await page.locator('#count_table').isVisible(), 'P2 shows Count matrix table first by default');
    const thWrap = await page.evaluate(() => getComputedStyle(document.querySelector('#count_table thead th')).whiteSpace);
    check(thWrap === 'nowrap', `P2 table headers use single-line nowrap (${thWrap})`);
    await page.screenshot({ path: path.join(out, 'browser_preview_table.png'), fullPage: true });

    await page.locator('a[data-value="preview_pca"]').click();
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0);
    const plotStageBg = await page.evaluate(() => getComputedStyle(document.querySelector('.plot-stage')).backgroundColor);
    check(plotStageBg === 'rgb(255, 255, 255)', `plot stage keeps pure white background (${plotStageBg})`);
    await checkAspectRatio(page, '#pca_plot img', 'PCA initial 800x800');
    await page.evaluate(() => $('#pca_colors')[0].selectize.setValue('Dark2'));
    await page.waitForFunction(() => Shiny.shinyapp.$inputValues['pca_colors'] === 'Dark2');
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0);
    await checkAspectRatio(page, '#pca_plot img', 'PCA after selecting Dark2 palette');
    await page.evaluate(() => $('#pca_colors')[0].selectize.setValue('viridis'));
    await page.waitForFunction(() => Shiny.shinyapp.$inputValues['pca_colors'] === 'viridis');
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0);
    await checkAspectRatio(page, '#pca_plot img', 'PCA after selecting viridis palette');
    await page.evaluate(() => $('#pca_top_genes')[0].selectize.setValue('500'));
    await page.waitForFunction(() => Shiny.shinyapp.$inputValues['pca_top_genes'] === '500');
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0);
    await page.evaluate(() => $('#pca_top_genes')[0].selectize.setValue('2000'));
    await page.waitForFunction(() => Shiny.shinyapp.$inputValues['pca_top_genes'] === '2000');
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0);
    await page.screenshot({ path: path.join(out, 'browser_pca.png'), fullPage: true });

    await page.locator('a[data-value="sample_grouping"]').click();
    const groupingText = await page.locator('body').innerText();
    check(groupingText.includes('至少 3 个生物学重复'), 'P3 suggests at least 3 biological replicates per group');
    await selectGroups(page, ['CK1', 'CK2', 'CK3'], ['T1', 'T2', 'T3']);
    await page.screenshot({ path: path.join(out, 'browser_grouping.png'), fullPage: true });

    await page.locator('a[data-value="deseq_analysis"]').click();
    const deseqText = await page.locator('body').innerText();
    check(deseqText.includes('P值或Q值阈值'), 'P4 displays P值或Q值阈值 label');
    check(deseqText.includes('样本重复性较好'), 'P4 displays FC threshold explanation');
    check(await page.locator('#help_accordion table').isVisible(), 'P4 column meaning guide is expanded by default');
    await page.locator('#run_deseq').click();
    await page.waitForFunction(() => $('#deseq_summary').text().includes('参与分析的基因数: 300'), null, { timeout: 120000 });
    check((await page.locator('#deseq_summary').innerText()).includes('CK3'), 'analysis summary uses actual six-sample grouping');
    check(await page.locator('#deseq_kpi_cards .kpi-card').count() === 4, 'P4 displays 4 KPI summary cards');
    await page.locator('#fc_threshold').fill('10');
    await page.evaluate(() => $('#pvalue_type')[0].selectize.setValue('pvalue'));
    await page.locator('#pval_threshold').fill('0.001');
    await page.locator('#pval_threshold').press('Tab');
    await page.waitForFunction(() => $('#deseq_summary').text().includes('FC ≥ 10') && $('#deseq_summary').text().includes('pvalue < 0.001'));
    await download(page, '#download_results', 'browser_results.csv');
    check(fs.readFileSync(path.join(out, 'browser_results.csv'), 'utf8') ===
      fs.readFileSync(path.join(out, 'threshold_updated_results.csv'), 'utf8'), 'browser CSV matches current service-side classification exactly');
    await page.screenshot({ path: path.join(out, 'browser_results.png'), fullPage: true });

    await page.locator('a[data-value="visualization"]').click();
    await page.waitForFunction(() => document.querySelector('#volcano_plot img')?.naturalWidth > 0);
    await checkAspectRatio(page, '#volcano_plot img', 'Volcano initial 1200x800');
    check(await page.locator('.bslib-full-screen-enter').count() >= 1, 'fullscreen expand control is available on cards');
    await page.locator('#volcano_title').fill('Volcano export v1.4.0');
    await page.locator('#volcano_width').fill('1000');
    await page.locator('#volcano_height').fill('700');
    await page.waitForFunction(() => {
      const image = document.querySelector('#volcano_plot img');
      return image?.naturalWidth === 1000 && image?.naturalHeight === 700;
    });
    await checkAspectRatio(page, '#volcano_plot img', 'Volcano resized 1000x700');
    for (const format of ['png', 'tiff', 'pdf']) await download(page, `#download_volcano_${format}`, `browser_volcano.${format}`);
    await page.screenshot({ path: path.join(out, 'browser_volcano_view.png'), fullPage: true });

    await page.locator('a[data-value="data_preview"]').click();
    await page.locator('a[data-value="preview_pca"]').click();
    await page.locator('#pca_width').fill('900');
    await page.locator('#pca_height').fill('600');
    await page.waitForFunction(() => {
      const image = document.querySelector('#pca_plot img');
      return image?.naturalWidth === 900 && image?.naturalHeight === 600;
    });
    await checkAspectRatio(page, '#pca_plot img', 'PCA resized 900x600');
    await page.locator('#pca_plot').click({ position: { x: 15, y: 15 } });
    await download(page, '#download_pca', 'browser_pca_download.png');
    await download(page, '#download_pca_pdf', 'browser_pca_download.pdf');

    await uploadAutoImport(page, 'invalid_negative.csv', false);
    await page.waitForFunction(() => $('.shiny-notification-error').text().includes('仍使用已确认数据'));
    await page.locator('a[data-value="deseq_analysis"]').click();
    check((await page.locator('#deseq_summary').innerText()).includes('six_samples.csv'), 'rejected import retains the confirmed analysis');
    await selectGroups(page, ['CK1', 'CK2'], ['T1', 'T2']);
    await waitNoOldResults(page);
    await page.locator('#run_deseq').click();
    await page.waitForFunction(() => $('#deseq_summary').text().includes('参与分析的基因数: 300'), null, { timeout: 120000 });

    await page.locator('a[data-value="data_preview"]').click();
    await page.locator('#enable_filtering').check();
    await page.locator('#filter_by_mean').check();
    await page.locator('#min_mean_expression').fill('1000000000');
    await page.locator('#min_mean_expression').press('Tab');
    await page.waitForFunction(() => Shiny.shinyapp.$inputValues['min_mean_expression:shiny.number'] === 1e9);
    await page.locator('#apply_filtering').click();
    await page.waitForFunction(() => $('#data_summary').text().includes('基因数量: 0'));
    check(!(await page.locator('#data_summary').innerText()).includes('NaN'), 'empty filter has a valid zero-gene summary');
    await waitNoOldResults(page);
    await page.locator('a[data-value="data_preview"]').click();
    await page.locator('#reset_filtering').click();
    await page.waitForFunction(() => $('#data_summary').text().includes('基因数量: 300'));

    await uploadAutoImport(page, 'three_samples.csv');
    await page.locator('a[data-value="data_preview"]').click();
    await page.locator('a[data-value="preview_pca"]').click();
    await page.waitForFunction(() => $('#data_summary').text().includes('three_samples.csv'));
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0 && !$('#pca_plot').hasClass('shiny-output-error'));
    check(true, 'three-sample PCA renders in the browser');
    await waitNoOldResults(page);
    await uploadAutoImport(page, 'fractional_counts.csv');
    await page.waitForFunction(() => $('.shiny-notification').text().includes('小数Counts'));
    await selectGroups(page, ['CK1', 'CK2', 'CK3'], ['T1', 'T2', 'T3']);
    await page.locator('a[data-value="deseq_analysis"]').click();
    await page.locator('#run_deseq').click();
    await page.waitForFunction(() => $('#deseq_summary').text().includes('分析输入取整单元格数: 1'), null, { timeout: 120000 });
    check(true, 'fractional-count DESeq2 analysis runs and records rounding');
    await page.locator('a[data-value="sample_grouping"]').click();
    await page.locator('#reset_groups').click();
    await waitNoOldResults(page);
    await selectGroups(page, ['CK1'], ['T1']);
    await page.locator('a[data-value="deseq_analysis"]').click();
    await page.locator('#run_deseq').click();
    await page.waitForFunction(() => $('.shiny-notification-error').text().includes('生物学重复'));
    await waitNoOldResults(page);
    check(true, 'failed analysis does not expose earlier results');
  } catch (error) {
    await page.screenshot({ path: path.join(out, `browser_failure_${port}.png`), fullPage: true }).catch(() => {});
    report.failureContext = await page.evaluate(() => ({
      inputValues: window.Shiny?.shinyapp?.$inputValues,
      outputErrors: Array.from(document.querySelectorAll('.shiny-output-error')).map(el => el.innerText),
    })).catch(() => null);
    throw error;
  } finally {
    await page.close();
    if (child.exitCode === null) {
      const exited = new Promise(resolve => child.once('exit', resolve));
      if (process.platform === 'win32') {
        spawnSync('taskkill.exe', ['/PID', String(child.pid), '/T', '/F'], { windowsHide: true });
      } else child.kill();
      await exited;
    }
    log.end();
  }
}
(async () => {
  let browser;
  try {
    browser = await playwright.chromium.launch({ channel: 'msedge', headless: true });
    await launch('.', 3863, browser, true);
    await launch('DESeq2_shinyApp_v1.4.0.r', 3864, browser);
    check(report.errors.length === 0, 'browser console and page errors are empty');
    report.passed = true;
  } catch (error) {
    report.passed = false;
    report.failure = error.stack;
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    fs.writeFileSync(path.join(out, 'browser_report.json'), JSON.stringify(report, null, 2));
    console.log(JSON.stringify(report, null, 2));
  }
})();
