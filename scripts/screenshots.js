// used by .github/workflows/screenshots.yml; expects the app on port 8787
const { chromium } = require('playwright');
(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1400, height: 1000 } });
  await page.goto('http://127.0.0.1:8787', { waitUntil: 'networkidle' });
  await page.waitForTimeout(4000);
  await page.screenshot({ path: 'screenshots/overview.png' });
  for (const [tab, file] of [['Adverse events', 'adverse_events'], ['Time to event', 'time_to_event'], ['Missing data', 'missing_data']]) {
    await page.getByText(tab, { exact: true }).first().click();
    await page.waitForTimeout(5000);
    await page.screenshot({ path: `screenshots/${file}.png` });
  }
  await browser.close();
})();
