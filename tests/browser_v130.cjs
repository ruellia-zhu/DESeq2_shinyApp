// Windows regression: node tests/browser_v130.cjs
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
const out = path.join(root, 'validation', 'v1.3.0');
fs.mkdirSync(out, { recursive: true });
const report = { version: '1.3.0', entryPoints: [], checks: [], downloads: [], errors: [] };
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
async function uploadAndConfirm(page, filename) {
  await page.locator('a[data-value="data_import"]').click();
  await page.setInputFiles('#count_file', path.join(out, filename));
  await page.waitForFunction(name => $('#uploaded_filename').text().includes(name), filename);
  await page.locator('#confirm_data').waitFor({ state: 'visible' });
  await page.locator('#confirm_data').click();
}
async function selectGroups(page, ck, treatment) {
  await page.locator('a[data-value="sample_grouping"]').click();
  await page.evaluate(({ ck, treatment }) => {
    $('#ck_samples')[0].selectize.setValue(ck);
    $('#t_samples')[0].selectize.setValue(treatment);
  }, { ck, treatment });
  await page.locator('#confirm_groups').click();
  await page.waitForFunction(() => $('#group_preview').text().includes('CK1'));
}
async function waitNoOldResults(page) {
  await page.locator('a[data-value="deseq_analysis"]').click();
  await page.waitForFunction(() => $('#deseq_summary').text().includes('请先完成差异分析'));
  check(!await page.locator('#download_results').isVisible(), 'old result download is hidden');
}
async function launch(entry, port, browser, full = false) {
  const logPath = path.join(out, `shiny_${port}.log`);
  const log = fs.createWriteStream(logPath);
  const expression = `if (dir.exists(${rString(rLibrary)})) .libPaths(c(${rString(rLibrary)}, .libPaths())); ` +
    `setwd(${rString(root)}); options(mc.cores=2); shiny::runApp(${rString(entry)}, host='127.0.0.1', port=${port}, launch.browser=FALSE)`;
  const child = spawn(rscript, ['--vanilla', '-e', expression], {
    cwd: root, env: { ...process.env, OMP_NUM_THREADS: '2', OPENBLAS_NUM_THREADS: '2' },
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
    await page.waitForFunction(() => $('.logo').text().includes('v1.3.0'));
    report.entryPoints.push({ entry, port, version: '1.3.0' });
    if (!full) return;

    await uploadAndConfirm(page, 'six_samples.csv');
    await page.locator('a[data-value="data_preview"]').click();
    await page.waitForFunction(() => $('#data_summary').text().includes('six_samples.csv'));
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0);
    await page.screenshot({ path: path.join(out, 'browser_pca.png'), fullPage: true });
    await selectGroups(page, ['CK1', 'CK2', 'CK3'], ['T1', 'T2', 'T3']);
    await page.locator('a[data-value="deseq_analysis"]').click();
    await page.locator('#run_deseq').click();
    await page.waitForFunction(() => $('#deseq_summary').text().includes('参与分析的基因数: 300'), null, { timeout: 120000 });
    check((await page.locator('#deseq_summary').innerText()).includes('CK3'), 'analysis summary uses actual six-sample grouping');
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
    await page.locator('#volcano_title').fill('Volcano export v1.3.0');
    await page.locator('#volcano_width').fill('1000');
    await page.locator('#volcano_height').fill('700');
    await page.waitForFunction(() => {
      const image = document.querySelector('#volcano_plot img');
      return image?.naturalWidth === 1000 && image?.naturalHeight === 700;
    });
    for (const format of ['png', 'tiff', 'pdf']) await download(page, `#download_volcano_${format}`, `browser_volcano.${format}`);
    await page.screenshot({ path: path.join(out, 'browser_volcano_view.png'), fullPage: true });
    await page.locator('a[data-value="data_preview"]').click();
    await page.locator('#pca_width').fill('900');
    await page.locator('#pca_height').fill('600');
    await page.waitForFunction(() => {
      const image = document.querySelector('#pca_plot img');
      return image?.naturalWidth === 900 && image?.naturalHeight === 600;
    });
    await page.locator('#pca_plot').click({ position: { x: 15, y: 15 } });
    await download(page, '#download_pca', 'browser_pca_download.png');

    await uploadAndConfirm(page, 'invalid_negative.csv');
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
    // Deliberately exercise an empty result beyond the numeric field's suggested range.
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

    await uploadAndConfirm(page, 'three_samples.csv');
    await page.locator('a[data-value="data_preview"]').click();
    await page.waitForFunction(() => $('#data_summary').text().includes('three_samples.csv'));
    await page.waitForFunction(() => document.querySelector('#pca_plot img')?.naturalWidth > 0 && !$('#pca_plot').hasClass('shiny-output-error'));
    check(true, 'three-sample PCA renders in the browser');
    await waitNoOldResults(page);
    await uploadAndConfirm(page, 'fractional_counts.csv');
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
    await launch('DESeq2_shinyApp_v1.3.0.r', 3864, browser);
    await launch('rnaseq-shiny-app', 3865, browser);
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
