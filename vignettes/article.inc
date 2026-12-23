<style type="text/css">
body {
  box-sizing: border-box;
  max-width: 820px;
  margin: 0 auto;
  padding: 0 24px 80px;
  font-family: system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
  font-size: 16px;
  line-height: 1.65;
  color: #1f2328;
  background: #ffffff;
}
p { margin: 0 0 14px; }
ul, ol { margin: 0 0 16px; padding-left: 22px; }
ul li { list-style: disc outside; margin-bottom: 4px; }
ol li { margin-bottom: 4px; }
a, a:visited, a[href^="http:"], a[href^="https:"] { color: #0969da; text-decoration: none; }
a:hover, a:visited:hover, a[href^="http:"]:hover, a[href^="https:"]:hover { color: #0969da; text-decoration: underline; }
.site-nav {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: baseline;
  gap: 10px 20px;
  padding: 14px 0;
  margin: 0 0 28px;
  border-bottom: 1px solid #d0d7de;
  font-size: 14.5px;
}
.site-nav .brand, .site-nav .brand:visited {
  font-weight: 650;
  font-size: 17px;
  color: #1f2328;
  text-decoration: none;
  font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
}
.site-nav .links { display: flex; flex-wrap: wrap; gap: 8px 18px; }
.site-nav .links a, .site-nav .links a:visited { color: #59636e; text-decoration: none; }
.site-nav .links a:hover, .site-nav .links a[aria-current="page"] { color: #1f2328; text-decoration: none; }
.site-nav .links a[aria-current="page"] { font-weight: 600; }
h1, h2, h3, h4, h5, h6 { color: #1f2328; font-weight: 650; line-height: 1.3; border-bottom: none; margin-left: 0; }
h1.title { font-size: 30px; margin: 0 0 18px; letter-spacing: -0.015em; }
h2 { font-size: 21px; margin: 40px 0 12px; padding-top: 18px; border-top: 1px solid #eaeef2; border-bottom: none; }
h3 { font-size: 16.5px; margin: 24px 0 8px; padding-top: 0; }
h4 { font-size: 15px; margin: 18px 0 6px; padding-top: 0; }
#TOC {
  width: 100%;
  float: none;
  clear: both;
  min-width: 0;
  max-width: 100%;
  box-sizing: border-box;
  margin: 16px 0 28px;
  padding: 12px 16px;
  background: #f6f8fa;
  border: 1px solid #eaeef2;
  border-radius: 4px;
  font-size: 14.5px;
  line-height: 1.55;
}
#TOC ul { width: auto; box-sizing: border-box; margin: 0; padding-left: 18px; }
#TOC ul ul { margin-left: 0; padding-left: 18px; }
#TOC li { line-height: 1.55; margin-bottom: 2px; }
pre, div.sourceCode { max-width: 100%; overflow-x: auto; box-sizing: border-box; }
div.sourceCode { margin: 12px 0 18px; background: #f6f8fa; border: 1px solid #eaeef2; border-radius: 4px; }
pre { background: #f6f8fa; border: 1px solid #eaeef2; border-radius: 4px; padding: 12px 15px; font-size: 13.5px; line-height: 1.5; }
div.sourceCode pre { border: none; margin: 0; background: transparent; }
pre.numberSource { margin-left: 0 !important; border-left: none !important; padding-left: 15px !important; }
pre.numberSource code > span { left: 0 !important; }
pre.numberSource code > span > a:first-child::before { content: none !important; display: none !important; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; font-size: 0.88em; background: #f6f8fa; padding: 0.15em 0.35em; border-radius: 3px; }
pre code { background: transparent; padding: 0; font-size: inherit; }
:not(pre) > code { white-space: normal; overflow-wrap: anywhere; }
blockquote { margin: 16px 0; padding: 10px 16px; background: #f6f8fa; border: 1px solid #eaeef2; border-left: none; border-radius: 4px; color: #1f2328; }
table { width: 100%; border-collapse: collapse; border-style: none; border-width: 0; border-top: 1.5px solid #1f2328; border-bottom: 1.5px solid #1f2328; margin: 16px 0 20px; font-size: 14px; font-variant-numeric: tabular-nums; }
table thead, table tr, table tr.even, table tr.odd { background-color: transparent !important; }
table th, table td, th, td { padding: 7px 10px; border: none; border-style: none; border-width: 0; line-height: 1.45; background: transparent !important; }
table thead th, thead th { border-bottom: 1px solid #1f2328; font-weight: 600; }
img { max-width: 100%; height: auto; border: none; padding: 0; margin: 12px 0; background: transparent; }
figure { margin: 24px 0; break-inside: avoid; color: #111; }
figure figcaption { text-align: left; line-height: 2; }
figure figcaption strong, figure figcaption em { display: block; }
figure .plot-window { overflow-x: auto; }
figure .plot-window p { margin: 0; }
figure .plot-window img { display: block; margin: 8px auto; }
figure > p { margin: 0; line-height: 1.5; }
@media screen {
  figure .plot-window img { max-width: none; }
}
@media (max-width: 560px) { table { display: block; max-width: 100%; overflow-x: auto; } }
summary { cursor: pointer; color: #0969da; font-size: 14.5px; }
details { margin: 14px 0; }
details + .section > h2 { margin-top: 24px; }
.copy {
  float: right;
  margin: 0 0 0 12px;
  border: 1px solid #d0d7de;
  border-radius: 4px;
  background: white;
  color: #1f2328;
  padding: 3px 9px;
  font: 500 13px system-ui, sans-serif;
  cursor: pointer;
}
.copy:hover { color: #0969da; border-color: currentColor; }
details div.sourceCode { clear: both; }
@media print {
  .copy, .site-nav { display: none; }
  figure .plot-window { overflow: visible; }
  figure .plot-window img { max-width: 100%; }
}
</style>
<script>
document.body.prepend(document.querySelector(".site-nav"));
// R's help server cannot serve gallery/ outside doc/. Local files can use it.
const galleryLink = document.querySelector(".site-nav .brand");
if (location.protocol === "file:" && galleryLink.protocol === "https:") {
  galleryLink.href = "../gallery/index.html";
}
const toc = document.getElementById("TOC");
if (toc && toc.querySelectorAll("a").length > 5) {
  const contents = document.createElement("details");
  contents.innerHTML = "<summary>On this page</summary>";
  toc.before(contents);
  contents.append(toc);
}
for (const code of document.querySelectorAll("pre.sourceCode.r > code")) {
  const block = code.closest("div.sourceCode");
  if (!block) continue;
  const details = document.createElement("details");
  details.open = true;
  const summary = document.createElement("summary");
  const button = document.createElement("button");
  button.className = "copy";
  button.textContent = "Copy R code";
  const lines = code.textContent.split("\n");
  const source = lines.filter(line => !line.startsWith("#>"));
  if (!source.join("").trim()) continue;
  summary.textContent = source.length === lines.length ? "R code" : "R code and output";
  button.addEventListener("click", async event => {
    event.preventDefault();
    try {
      await navigator.clipboard.writeText(source.join("\n"));
      button.textContent = "Copied";
    } catch {
      details.open = true;
      window.getSelection().selectAllChildren(code);
      button.textContent = "Copy manually";
    }
    setTimeout(() => { button.textContent = "Copy R code"; }, 2000);
  });
  block.before(details);
  summary.prepend(button);
  details.append(summary, block);
}
</script>
