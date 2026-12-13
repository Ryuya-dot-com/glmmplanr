// Run in an isolated directory after platforms.R prepare. Playwright routes
// the requests to local assets and captures the Ibex result submission.
const fs = require("node:fs");
const assert = require("node:assert/strict");
const { chromium } = require(require.resolve("playwright-core", { paths: [process.cwd()] }));
const read = path => fs.readFileSync(path, "utf8");
const ibex = "ibex/www/";
const controllers = fs.readdirSync("ibex/js_includes").filter(x => x.endsWith(".js"))
  .map(x => read("ibex/js_includes/" + x)).concat(read("pc/releases/2.0/PennController.js"))
  .join("\n;\n");
const html = '<html><head><script src="jspsych.js"></script><script src="plugin.js"></script>' +
  '<script src="timeline.js"></script></head><body><script>' +
  'const exp=initJsPsych({on_finish: () => window.saved=exp.data.get().values()});' +
  'loadTimeline(exp,"data.json").then(t=>exp.run(t));</script></body></html>';
const libraries = {
  "jspsych.js": read("node_modules/jspsych/dist/index.browser.js"),
  "plugin.js": read("node_modules/@jspsych/plugin-html-keyboard-response/dist/index.browser.js")
};

async function runSlot(browser, root, platform, trials) {
  const page = await browser.newPage();
  const js = platform === "jspsych";
  const slot = trials[0].subj_id;
  const folder = root + "/" + platform + "/";
  const errors = [];
  let submission;
  page.on("pageerror", e => errors.push(e.message));
  page.on("dialog", d => { errors.push(d.message()); d.dismiss(); });
  await page.route("**/*", route => {
    const req = route.request(), url = new URL(req.url()), file = url.pathname.slice(1);
    if (url.host !== "local.test") return route.abort();
    const reply = (body, mime = "text/javascript") =>
      route.fulfill({ body, contentType: mime + ";charset=utf-8" });
    if (!file) return reply(js ? html : read(ibex + "experiment.html"), "text/html");
    if (js) {
      if (file === "data.json") return reply(read(folder + "participant-" + slot + ".json"), "application/json");
      return reply(file === "timeline.js" ? read(folder + file) : libraries[file] || "");
    }
    if (file === "server.py") {
      if (req.method() === "POST") {
        submission = JSON.parse(req.postData());
        return reply("OK", "text/plain");
      }
      if (url.searchParams.has("allchunks"))
        return reply(JSON.stringify({"trials.csv": read(folder + "trials.csv")}), "text/plain");
      switch (url.searchParams.get("include")) {
        case "serverinfo_js": return reply('var __server_py_script_name__="server.py";');
        case "js": return reply(controllers);
        case "data": return reply(read(folder + "template.js"));
        case "main.js": return reply("var __counter_value_from_server__=" + trials[0].counter +
          ";\n" + read("ibex/other_includes/main.js"));
        case "css": return reply("", "text/css");
      }
    }
    return reply(/^[a-zA-Z0-9_.-]+\.js$/.test(file) ? read(ibex + file) : "");
  });
  try {
    await page.goto("http://local.test/");
    const selector = js ? "#jspsych-html-keyboard-response-stimulus" : ".PennController-Text";
    for (const trial of trials) {
      const el = page.locator(selector).filter({hasText:trial.stimulus}).first();
      await el.waitFor({state:"visible"});
      if (trial.trial_position === 1) {
        await page.keyboard.press("9");
        await page.waitForTimeout(60);
        assert(await el.isVisible());
      }
      await page.keyboard.press(trial.response);
    }
    if (js) await page.waitForFunction(() => !!window.saved);
    else await page.waitForFunction(() => document.body.textContent.includes("successfully sent"));
    assert.deepEqual(errors, []);
    const logs = js ? await page.evaluate(() => window.saved) :
      submission[3].map(row => Object.fromEntries(row.map(([k,v]) => [submission[2][k],v])))
        .filter(row => row.PennElementType === "Key" && row.PennElementName === "answer" &&
                       row.Parameter === "PressedKey");
    assert.equal(logs.length, trials.length);
    return logs.map((log,i) => {
      const record = {response: js ? log.response : log.Value};
      assert.equal(record.response, trials[i].response);
      for (const key of ["schedule_id","trial_id","subj_id","item_id","cell_id","trial_position","first_look"]) {
        assert.equal(String(log[key]), String(trials[i][key]), key);
        record[key] = log[key];
      }
      return record;
    });
  } finally {
    await page.close();
  }
}

(async () => {
  const browser = await chromium.launch({executablePath: process.env.CHROME, headless: true});
  try {
    for (const root of ["wave-1", "wave-2"]) {
      const trials = JSON.parse(read(root + "/driver.json"));
      for (const platform of ["jspsych","pcibex"]) {
        const records = [];
        for (const id of new Set(trials.map(t => t.subj_id)))
          records.push(...await runSlot(browser, root, platform, trials.filter(t => t.subj_id === id)));
        fs.writeFileSync(root + "/" + platform + "-records.json", JSON.stringify(records));
        console.log(root, platform, records.length);
      }
    }
  } finally {
    await browser.close();
  }
})().catch(e => { console.error(e); process.exitCode = 1; });
