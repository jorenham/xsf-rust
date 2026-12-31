// Evaluates a call such as hyp2f1(1, 1, 2, 0.5) for the function overview.
const module = WebAssembly.compileStreaming(fetch("xsf_wasm.wasm"))

function parse(text) {
  const match = text.match(/^\s*(\w+(?:::<\d+>)?)\s*\((.*)\)\s*$/)
  if (!match) throw Error("expected name(argument, ...)")
  const [, name, list] = match
  const tight = list.replace(/\bpi\b/g, Math.PI).replace(/\s*([-+])\s*/g, "$1")
  // Rust drops the sign of -0i in 1-0i, but not in 1+-0i.
  const signed = tight.replace(/(?<=[\d.i])-(?=[\d.])/g, "+-")
  const args = signed.split(/,(?![^\[]*\])/) // the commas outside of [...]
  return [name, ...(list.trim() ? args : [])].map(s => s.trim()).join("\n")
}

function format(value) {
  return value.replace(
    /Complex { re: (\S+), im: (\S+) }/g,
    (_, re, im) => re + (im.startsWith("-") ? "" : "+") + im + "i",
  )
}

let instance
let answer

async function run(text) {
  answer = undefined
  try {
    const input = new TextEncoder().encode(parse(text))
    instance ??= await WebAssembly.instantiate(await module, {
      page: {
        reply(text, length, ok) {
          const bytes = new Uint8Array(instance.exports.memory.buffer, text, length)
          const value = new TextDecoder().decode(bytes)
          answer = ok ? {value: format(value)} : {error: value}
        },
      },
    })
    const {allocate, evaluate, memory} = instance.exports
    const address = allocate(input.length)
    new Uint8Array(memory.buffer).set(input, address)
    evaluate(address, input.length)
  } catch (error) {
    instance = undefined // as a panic leaves it unusable
    answer ??= {error: error.message}
  }
  return answer
}

// The arguments to try in an example, by type
const integers = ["3", "4", "2", "1", "0"]
const samples = {
  "f64": ["0.5", "2", "3", "4", "0.25", "1", "1.5", "-0.75"],
  "Complex": ["1+0.5i", "0.5+2i", "2-1i"],
  "&[f64]": ["[0.25, 0.5]", "[0.5, 1.5]", "[1, 0.5, 0.5, 1]"],
  "bool": ["true"],
}

// Pick a sample from each list, `steps` places from their starts in total.
function* pick(lists, steps) {
  if (!lists.length && !steps) yield []
  const [list = [], ...others] = lists
  for (let i = Math.min(steps, list.length - 1); i >= 0; i--) {
    for (const args of pick(others, steps - i)) yield [list[i], ...args]
  }
}

// Call a function with the first samples that give a finite result other than 0 or 1.
async function example(name) {
  const {error} = await run(`${name}(?)`) // nothing accepts a "?"
  const generic = error.match(/^use (\S+)/)
  if (generic) return example(generic[1])
  const types = error.match(/ is fn\((.*?)\) ->/)?.[1].split(", ").filter(Boolean)
  if (!types) return {error}
  const lists = types.map(type => samples[type] ?? integers).map((list, i, all) => {
    // Start with different samples, and the first one for the last argument (often the variable).
    const start = all.slice(i + 1).filter(other => other === list).length
    return [...list.slice(start), ...list.slice(0, start)]
  })
  for (let steps = 0; steps <= 12; steps++) {
    for (const args of pick(lists, steps)) {
      const call = `${name}(${args.join(", ")})`
      const {value} = await run(call)
      if (/[2-9]|-1/.test(value) && !/NaN|inf|None|^[^[]*e-\d\d/.test(value)) return {call, value}
    }
  }
  return {error: `no example for ${name}`}
}

onmessage = async ({data}) => {
  instance = undefined // to free its memory
  postMessage(await (data.includes("(") ? run(data) : example(data.trim())))
}
