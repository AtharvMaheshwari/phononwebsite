import puppeteer from 'puppeteer';

(async () => {
    const browser = await puppeteer.launch({ args: ['--no-sandbox'] });
    const page = await browser.newPage();
    // Load local file
    await page.goto('file://' + process.cwd() + '/build/index.html');
    
    // Wait for the app to initialize
    await page.waitForTimeout(2000);
    
    // Evaluate in page context to load NaCl
    await page.evaluate(() => {
        // Find the global phononweb instance
        window.phononweb.update("data/phonondb2017/mp-22862.json.gz");
    });
    
    // Wait for data fetching and rendering
    await page.waitForTimeout(5000);
    
    await page.screenshot({ path: 'screenshot.png', fullPage: true });
    await browser.close();
})();
