// Render the math of every rustdoc page like the docs site does, with the KaTeX version, options
// and macros of katex.html, and report each page with a KaTeX error or with a `$` that was left
// unrendered, e.g. because markdown read a `_` in a formula as emphasis.
//
// Usage: node tools/katex/check.js KATEX_HTML DOC_DIR (after `cargo doc`)

const fs = require("node:fs")
const path = require("node:path")
const {JSDOM} = require("jsdom")
const katex = require("katex")
const renderMathInElement = require("katex/contrib/auto-render")

const [header, docDir] = process.argv.slice(2)
const html = fs.readFileSync(header, "utf8")

const version = html.match(/katex@([\d.]+)/)[1]
if (version !== katex.version) {
  console.error(
    `katex.html loads KaTeX ${version}, but tools/katex/package.json has ${katex.version}`,
  )
  process.exit(1)
}
// the options object that katex.html passes to `renderMathInElement`
const call = "renderMathInElement(document.body, "
const start = html.indexOf(call) + call.length
const options = eval(`(${html.slice(start, html.indexOf("\n  })", start) + 4)})`)

function* pages(dir) {
  for (const entry of fs.readdirSync(dir, {withFileTypes: true})) {
    const file = path.join(dir, entry.name)
    if (entry.isDirectory()) yield* pages(file)
    else if (entry.name.endsWith(".html")) yield file
  }
}

let checked = 0
let failed = 0
for (const file of pages(docDir)) {
  const {window} = new JSDOM(fs.readFileSync(file, "utf8"))
  Object.assign(globalThis, {window, document: window.document, Node: window.Node})
  const blocks = document.querySelectorAll(".docblock, .docblock-short, .item-table")
  if (!blocks.length) continue
  checked++
  const problems = new Set()
  for (const block of blocks) {
    renderMathInElement(block, {
      ...options,
      throwOnError: true,
      errorCallback: (message, error) => problems.add(`${error}`),
    })
    const texts = document.createTreeWalker(block, window.NodeFilter.SHOW_TEXT)
    for (let text; (text = texts.nextNode());) {
      if (!text.parentElement.closest("code, pre, .katex") && text.nodeValue.includes("$")) {
        problems.add(`unrendered: ${text.nodeValue.trim()}`)
      }
    }
  }
  if (problems.size) {
    failed++
    console.log(path.relative(docDir, file))
    for (const problem of problems) console.log(`  ${problem}`)
  }
}
console.log(`${checked} pages, ${failed} with broken math`)
process.exit(failed ? 1 : 0)
