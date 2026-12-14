// Render the math of every rustdoc page like the docs site does, with the KaTeX version, options
// and macros of katex.html, and report each page with a KaTeX error or with TeX that was left
// unrendered, e.g. because markdown read a `_` in a formula as emphasis.
//
// Usage: node tools/katex/check.js KATEX_HTML DOC_DIR (after `cargo doc`)

const fs = require("node:fs")
const path = require("node:path")
const {JSDOM} = require("jsdom")
const katex = require("katex")
const renderMathInElement = require("katex/contrib/auto-render")

const [header, docDir] = process.argv.slice(2)

function fail(message) {
  console.error(message)
  process.exit(1)
}

// katex.html must load KaTeX and auto-render, at the version that tools/katex/package.json pins.
const {window: site} = new JSDOM(fs.readFileSync(header, "utf8"))
const assets = [...site.document.querySelectorAll("[src*='katex@'], [href*='katex@']")].map(
  element => element.src || element.href
)
const scripts = [...site.document.querySelectorAll("script[src*='katex@']")].map(script =>
  script.src
)
for (const asset of ["katex.min.js", "contrib/auto-render.min.js"]) {
  if (!scripts.some(url => url.endsWith(`/${asset}`))) fail(`katex.html does not load ${asset}`)
}
for (const url of assets) {
  const version = url.match(/katex@([^/]+)\//)[1]
  if (version !== katex.version) {
    fail(`katex.html loads ${url}, but tools/katex/package.json has KaTeX ${katex.version}`)
  }
}
// Run the inline scripts of katex.html, recording the options they pass to the renderer.
const body = {}
const calls = []
const listeners = []
const stub = {
  body,
  addEventListener(event, listener) {
    if (event !== "DOMContentLoaded") fail(`katex.html listens for ${event}`)
    listeners.push(listener)
  },
}
function render(target, options) {
  if (target !== body) fail("katex.html renders something other than document.body")
  calls.push(options)
}
const inline = [...site.document.querySelectorAll("script:not([src])")]
for (const script of inline.filter(script => /^$|javascript$/i.test(script.type))) {
  new Function("document", "renderMathInElement", script.text)(stub, render)
}
for (const listener of listeners) listener()
if (calls.length !== 1) fail(`katex.html renders ${calls.length} times, expected once`)
const [options] = calls

function* pages(dir) {
  for (const entry of fs.readdirSync(dir, {withFileTypes: true})) {
    const file = path.join(dir, entry.name)
    if (entry.isDirectory()) yield* pages(file)
    else if (entry.name.endsWith(".html")) yield file
  }
}

// auto-render skips these elements, and so does the search for unrendered TeX
const ignored = "script, noscript, style, textarea, pre, code, option, .katex"
let checked = 0
let failed = 0
for (const file of pages(docDir)) {
  const {window} = new JSDOM(fs.readFileSync(file, "utf8"))
  Object.assign(globalThis, {window, document: window.document, Node: window.Node})
  checked++
  const problems = new Set()
  renderMathInElement(document.body, {
    ...options,
    macros: {...options.macros},
    throwOnError: true,
    errorCallback: (message, error) => problems.add(`${error}`),
  })
  const texts = document.createTreeWalker(document.body, window.NodeFilter.SHOW_TEXT)
  for (let text; (text = texts.nextNode());) {
    if (!text.parentElement.closest(ignored) && /\$|\\[([]/.test(text.nodeValue)) {
      problems.add(`unrendered: ${text.nodeValue.trim()}`)
    }
  }
  if (problems.size) {
    failed++
    console.log(path.relative(docDir, file))
    for (const problem of problems) console.log(`  ${problem}`)
  }
}
if (!checked) fail(`no pages in ${docDir}`)
console.log(`${checked} pages, ${failed} with broken math`)
process.exit(failed ? 1 : 0)
