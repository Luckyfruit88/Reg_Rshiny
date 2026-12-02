// Run with Node and Playwright Chromium. Use a browser-owned temporary directory
// (real OPFS handles) in place of the OS directory chooser / user grant.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const http = require("node:http");
const path = require("node:path");
const { chromium } = require("playwright");

const bytes = Buffer.from([0, 255, 9, 13, 10, 65, 127, 233, 44]);
const script = path.join(__dirname, "../www/local_exports.js");
const names = {
  quoted: 'attachment; filename="comparison (v50).zip"',
  encoded: "attachment; filename=fallback.csv; filename*=UTF-8'zh'%E6%AF%94%E8%BE%83.csv",
  plain: "attachment; filename = output.tsv",
  traversal: "attachment; filename*=UTF-8''..%2Fbad.csv",
  broken: "attachment; filename=interrupted.tsv",
};
const html = `<!doctype html><meta charset="utf-8"><script src="/local_exports.js"></script>
  <input id="export-subfolder"><button id="export-pick">Choose</button>
  <button id="export-clear" hidden>Clear</button><p id="export-state"></p>
  ${Object.keys(names).map((id) => `<a class="shiny-download-link" id="${id}" href="/file/${id}">${id}</a>`).join(" ")}`;

async function main() {
  const code = await fs.readFile(script);
  const server = http.createServer((request, response) => {
    if (request.url === "/") return response.writeHead(200, {"Content-Type": "text/html"}).end(html);
    if (request.url === "/local_exports.js") return response.writeHead(200, {"Content-Type": "application/javascript"}).end(code);
    const id = request.url.slice("/file/".length);
    if (!names[id]) return response.writeHead(404).end();
    response.writeHead(200, {"Content-Disposition": names[id], "Content-Type": "application/octet-stream", "Content-Length": bytes.length});
    response.write(bytes.subarray(0, 3));
    setTimeout(() => id === "broken" ? response.destroy() : response.end(bytes.subarray(3)), 60);
  });
  await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
  let browser;
  try {
    browser = await chromium.launch({executablePath: process.env.CHROMIUM_EXECUTABLE});
    const url = `http://127.0.0.1:${server.address().port}/`;
    const page = await browser.newPage({acceptDownloads: true});
    await page.addInitScript(() => {
      window.showDirectoryPicker = async () => navigator.storage.getDirectory();
    });
    await page.goto(url);
    const browserDownload = async () => {
      const result = page.waitForEvent("download");
      await page.click("#quoted");
      const download = await result;
      assert.equal(download.suggestedFilename(), "comparison (v50).zip");
      assert.deepEqual(await fs.readFile(await download.path()), bytes);
    };
    await browserDownload();
    await page.fill("#export-subfolder", "analysis");
    await page.click("#export-pick");
    await page.waitForFunction(() => document.querySelector("#export-state").textContent.includes("in analysis"));
    await page.evaluate(async () => {
      const root = await navigator.storage.getDirectory();
      const dir = await root.getDirectoryHandle("analysis");
      const collision = "00000000-0000-4000-8000-000000000000";
      for (const name of ["比较.csv", "比较-" + collision + ".csv"]) {
        const file = await dir.getFileHandle(name, {create: true});
        const stream = await file.createWritable();
        await stream.write("original");
        await stream.close();
      }
      const random = crypto.randomUUID.bind(crypto);
      let once = true;
      Object.defineProperty(crypto, "randomUUID", {value() {
        if (once) { once = false; return collision; }
        return random();
      }});
    });
    await page.evaluate(() => {
      window.savedMessages = [];
      const state = document.querySelector("#export-state");
      new MutationObserver(() => {
        if (state.textContent.startsWith("Saved ")) window.savedMessages.push(state.textContent);
      }).observe(state, {childList: true});
    });
    for (const id of ["encoded", "encoded", "plain", "quoted"]) {
      await page.click(`#${id}`);
    }
    const listFiles = () => page.evaluate(async () => {
      const dir = await (await navigator.storage.getDirectory()).getDirectoryHandle("analysis");
      const files = {};
      for await (const [name, handle] of dir) files[name] = Array.from(new Uint8Array(await (await handle.getFile()).arrayBuffer()));
      return files;
    });
    await page.waitForFunction(() => window.savedMessages.length === 4);
    const files = await listFiles();
    const protectedNames = ["比较.csv", "比较-00000000-0000-4000-8000-000000000000.csv"];
    for (const name of protectedNames) assert.deepEqual(files[name], [...Buffer.from("original")]);
    assert.equal(Object.keys(files).filter((n) => !protectedNames.includes(n) && /^比较-[\da-f-]{36}\.csv$/.test(n)).length, 2);
    assert(Object.keys(files).some((n) => /^output-[\da-f-]{36}\.tsv$/.test(n)));
    assert(Object.keys(files).some((n) => /^comparison \(v50\)-[\da-f-]{36}\.zip$/.test(n)));
    for (const [name, data] of Object.entries(files)) if (!protectedNames.includes(name)) assert.deepEqual(data, [...bytes], name);
    for (const id of ["traversal", "broken"]) {
      const failed = new Promise((resolve) => page.once("dialog", async d => { await d.dismiss(); resolve(); }));
      await page.click("#" + id);
      await failed;
      assert(await page.isHidden("#export-clear"));
      assert((await page.textContent("#export-state")).includes("Click Download again"));
      assert.deepEqual(await listFiles(), files);
      await browserDownload();
      await page.click("#export-pick");
    }
    await page.click("#export-clear");
    await browserDownload();
    const unsupported = await browser.newPage();
    await unsupported.addInitScript(() => { window.showDirectoryPicker = undefined; });
    await unsupported.goto(url);
    assert(await unsupported.isDisabled("#export-pick"));
    assert((await unsupported.textContent("#export-state")).includes("Downloads location"));
    console.log("PASS Chromium native downloads, real directory streams, filenames, duplicates, error recovery and unsupported picker");
  } finally {
    if (browser) await browser.close();
    server.close();
  }
}
main().catch(error => { console.error(error); process.exitCode = 1; });
